"""Run the standalone profile commands with simulated Terra file localization."""

import csv
import gzip
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL


ROOT = Path(__file__).resolve().parents[2]
DESCRIPTOR = ROOT / "workflows/methylation/MethBat_profile_segments.wdl"


class CloudGeneratedFiles(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", str(directory))
        self.paths = {}

    def _virtualize_filename(self, filename):
        # Cromwell writes a trailing newline even when write_lines gets no entries.
        path = Path(filename)
        if path.stat().st_size == 0:
            path.write_text("\n")
        uri = f"gs://execution-outputs/generated/{Path(filename).name}"
        self.paths[uri] = filename
        return uri

    def _devirtualize_filename(self, filename):
        return self.paths.get(filename, filename)


class SegmentProfileTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        document = WDL.load(str(DESCRIPTOR))
        cls.tasks = {task.name: task for task in document.tasks}
        merge = next(imp.doc for imp in document.imports if imp.namespace == "aggregation")
        cls.tasks.update({task.name: task for task in merge.tasks})

    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix="segment profile ")
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.localized = {}
        self.make_tools()

    def cloud(self, path):
        uri = f"gs://workspace/inputs/{len(self.localized)}"
        self.localized[uri] = str(path)
        return uri

    def run_task(self, name, directory, inputs, *, want_error=None):
        directory.mkdir()
        task = self.tasks[name]
        values = WDL.values_from_json(inputs, task.available_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda file: self.localized.get(file.value, file.value))
        stdlib = CloudGeneratedFiles(directory)
        for declaration in (*task.inputs, *task.postinputs):
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr else WDL.Value.Null()
                values = values.bind(declaration.name, value)

        original_eval = WDL.Expr.Apply._eval

        def eval_with_generated_file_mapping(expression, env, library):
            value = original_eval(expression, env, library)
            if (isinstance(expression.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in library.paths):
                return WDL.Value.File(library.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", eval_with_generated_file_mapping):
            command = task.command.eval(values, stdlib).value
        self.assertNotIn("gs://execution-outputs/generated/", command)
        env = os.environ | {"PATH": f"{self.bin}:{os.environ['PATH']}"}
        result = subprocess.run(["bash", "-c", command], cwd=directory, env=env,
                                text=True, capture_output=True, timeout=60)
        if want_error:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(want_error, result.stdout + result.stderr)
        else:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def make_tools(self):
        programs = {
            "tabix": r"""
import os, sys
from pathlib import Path
args = sys.argv[1:]
if args[0] == "-p":
    Path(args[-1] + ".tbi").touch()
else:
    assert args[0] == "-h" and args[1].startswith("gs://pileups/"), args
    assert os.environ["GCS_REQUESTER_PAYS_PROJECT"] == "billing-project"
    assert args[2] == "chr21"
    print("#synthetic CpG pileup")
    if not args[1].startswith("gs://pileups/missing."):
        print("chr21\t11\t12\t50")
""",
            "bgzip": """
import gzip, sys
sys.stdout.buffer.write(gzip.compress(sys.stdin.buffer.read()))
""",
            "gcloud": """
print("synthetic-token")
""",
            "methbat": r"""
import csv, gzip, sys
from pathlib import Path
a = sys.argv[1:]
assert a[0] == "profile"
prefix = a[a.index("--input-prefix") + 1]
for suffix in (".combined.bed.gz", ".hap1.bed.gz", ".hap2.bed.gz"):
    path = Path(prefix + suffix)
    assert Path(str(path) + ".tbi").is_file()
    assert "chr21\t11\t12\t50" in gzip.open(path, "rt").read()
with open(a[a.index("--input-regions") + 1]) as f:
    regions = list(csv.DictReader(f, delimiter="\t"))
assert len(regions) == 3
assert regions[1]["cpg_label"] == "chr21:20-30"
output = a[a.index("--output-region-profile") + 1]
fields = ("chrom start end summary_label mean_combined_methyl mean_hap1_methyl "
          "mean_hap2_methyl mean_meth_delta median_total_coverage num_phased_cpgs "
          "num_partial_cpgs num_unphased_cpgs asm_fishers_pvalue").split()
with open(output, "w") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    for row,value in zip(regions, (0.90, 0.52, 0.10)):
        writer.writerow((row["chrom"], row["start"], row["end"], "Uncategorized",
                         value, 0.8, 0.2, -0.6, 12, 2, 0, 0, 0.03))
""",
        }
        for name, body in programs.items():
            path = self.bin / name
            path.write_text("#!/usr/bin/env python3\n" + body)
            path.chmod(0o700)

    def prepare_inputs(self):
        path = self.root / "merged bedGraph.gz"
        with gzip.open(path, "wt") as out:
            out.write("#chrom\tstart\tend\tscore\n"
                      "chr21\t10\t20\t0.91\nchr21\t20\t30\t0.42\nchr21\t30\t40\t0.10\n")
        manifest = self.root / "sample manifest.tsv"
        manifest.write_text("identifier\tfilename\tlabels\n"
                            '"s1"\tgs://pileups/covered\t\n'
                            "s2\tgs://pileups/missing\t\n")
        prepared = self.root / "prepared"
        self.run_task("PrepareProfileInputs", prepared, {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(path),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
        })
        self.assertEqual((prepared / "chromosomes.list").read_text().splitlines(), ["chr21"])
        region_file, = prepared.glob("regions-*.tsv")
        regions = self.cloud(region_file)
        batches = [self.cloud(path) for path in sorted(prepared.glob("samples-*.tsv"))]
        self.assertEqual(len(batches), 2)
        return regions, batches

    def test_profiles_all_fitted_segments_including_intermediate(self):
        regions, batches = self.prepare_inputs()
        profiles = []
        for i, sample_batch in enumerate(batches):
            loc = self.root / f"batch {i}"
            self.run_task("ProfileSegmentBatch", loc, {
                "regions": regions, "sample_batch": sample_batch, "gcs_billing_project": "billing-project",
                "allow_full_file_fallback": False, "threads": 2, "mem_gb": 16, "disk_gb": 50,
                "preemptible_tries": 0, "docker_image": "unused",
            })
            profiles.append(self.cloud(loc / "profile_batch.tsv.gz"))
        gathered = self.root / "gathered"
        self.run_task("GatherSegmentProfiles", gathered, {
            "regions": regions, "profiles": profiles, "sample_batches": batches,
            "prefix": "all segments", "disk_gb": 50, "preemptible_tries": 0, "docker_image": "unused",
        })

        with gzip.open(gathered / "all segments.profile.bed.gz", "rt") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        self.assertEqual(rows[0], ["#chr", "start", "end", "phenotype_id", '"s1"', "s2"])
        self.assertEqual([row[3] for row in rows[1:]], ["chr21:10-20", "chr21:20-30", "chr21:30-40"])
        self.assertAlmostEqual(float(rows[2][4]), 0.52)
        self.assertEqual(rows[2][5], "NA")
        with gzip.open(gathered / "all segments.asm_profile.bed.gz", "rt") as f:
            asm = list(csv.reader(f, delimiter="\t"))
        self.assertAlmostEqual(float(asm[2][4]), 0.6)
        with gzip.open(gathered / "all segments.region_summary.tsv.gz", "rt") as f:
            summary = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["fitted_methylation_label"] for r in summary], ["Methylated", "Intermediate", "Unmethylated"])
        self.assertAlmostEqual(float(summary[1]["fitted_combined_methyl"]), 0.42)
        self.assertAlmostEqual(float(summary[1]["mean_combined_methyl"]), 0.52)
        self.assertEqual(summary[1]["n_combined_observed"], "1")
        self.assertEqual(summary[1]["n_no_data"], "1")
        with gzip.open(self.localized[profiles[0]], "rt") as f:
            profiled = list(csv.DictReader(f, delimiter="\t"))
        self.assertAlmostEqual(float(profiled[1]["asm_fishers_pvalue"]), 0.03)

        merged = self.root / "merged"
        self.run_task("MergeChromosomeTables", merged, {
            "files": [self.cloud(gathered / "all segments.region_summary.tsv.gz")],
            "output_name": "all chromosomes.region_summary.tsv", "table_type": "summary",
        })
        with gzip.open(merged / "all chromosomes.region_summary.tsv.gz", "rt") as f:
            self.assertEqual(list(csv.DictReader(f, delimiter="\t")), summary)

    def test_requested_chromosome_order_matches_glob_order(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("chr21\t10\t20\t0.42\nchr1\t20\t30\t0.51\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        prepared = self.root / "prepared"
        self.run_task("PrepareProfileInputs", prepared, {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": ["chr1", "chr21"], "samples_per_batch": 1, "docker_image": "unused",
        })
        self.assertEqual((prepared / "chromosomes.list").read_text().splitlines(), ["chr1", "chr21"])
        observed = [path.read_text().splitlines()[1].split("\t")[0]
                    for path in sorted(prepared.glob("regions-*.tsv"))]
        self.assertEqual(observed, ["chr1", "chr21"])

    def test_explicit_blank_chromosome_is_rejected(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("chr21\t10\t20\t0.42\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        self.run_task("PrepareProfileInputs", self.root / "blank chromosome", {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": [""], "samples_per_batch": 1, "docker_image": "unused",
        }, want_error="unique, nonempty chromosome names")

    def test_unlocalized_bedgraph_fails_before_profiling(self):
        path = self.root / "manifest.tsv"
        path.write_text("s1\tgs://pileups/covered\n")
        self.run_task("PrepareProfileInputs", self.root / "unlocalized", {
            "manifest_file": self.cloud(path), "combined_methyl_bedgraph": "gs://unlocalized/segments.bedgraph.gz",
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
        }, want_error="localization error")

    def test_unlocalized_task_outputs_fail_before_use(self):
        regions, batches = self.prepare_inputs()
        self.run_task("ProfileSegmentBatch", self.root / "bad regions", {
            "regions": "gs://unlocalized/regions.tsv", "sample_batch": batches[0],
            "allow_full_file_fallback": False, "threads": 2, "mem_gb": 16, "disk_gb": 50,
            "preemptible_tries": 0, "docker_image": "unused",
        }, want_error="localization error")
        self.run_task("GatherSegmentProfiles", self.root / "bad profiles", {
            "regions": regions, "profiles": ["gs://unlocalized/profile.tsv.gz"],
            "sample_batches": [batches[0]], "prefix": "profile", "disk_gb": 50,
            "preemptible_tries": 0, "docker_image": "unused",
        }, want_error="localization error")


if __name__ == "__main__":
    unittest.main()
