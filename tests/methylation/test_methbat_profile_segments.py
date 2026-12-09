"""Run the standalone profile commands with simulated Terra file localization."""

import csv
import gzip
from math import comb, log
import os
from pathlib import Path
import shutil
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
            "methbat_filter_variability.R": "import sys\nassert sys.argv[1:] == ['--check-fit-status-runtime']\n",
            "tabix": r"""
import os, sys
from pathlib import Path
args = sys.argv[1:]
if args[0] == "-p":
    Path(args[-1] + ".tbi").touch()
elif args[0] == "-l":
    assert args[1].startswith("gs://pileups/missing.")
    print("chr20")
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

    def test_variability_fit_localizes_chromosome_statistics(self):
        runner = self.bin / "Rscript"
        runner.write_text(r"""#!/usr/bin/env python3
from pathlib import Path
import sys

args = sys.argv[1:]
assert args[:2] == ["--vanilla", "/opt/conda/bin/methbat_filter_variability.R"], args
options = dict(zip(args[2::2], args[3::2]))
assert options["--donor-count"] == "3200", options
assert options["--min-donor-call-percent"] in ("95", "90"), options
paths = Path(options["--stats-list"]).read_text().splitlines()
assert [Path(path).read_text().strip() for path in paths] == ["chr21", "chr22"]
call_rate = options["--min-donor-call-percent"]
Path(options["--output"]).write_text(call_rate)
if call_rate == "95":
    Path(options["--fit-status"]).write_text("fitted\n")
    Path(options["--retained-bed"]).write_text("#chr\tstart\tend\tphenotype_id\n")
else:
    Path(options["--fit-status"]).write_text("insufficient_trend_data\n")
""")
        runner.chmod(0o700)
        stats = [self.root / f"chr{n} moments.tsv" for n in (21, 22)]
        for path, chromosome in zip(stats, ("chr21", "chr22")):
            path.write_text(chromosome + "\n")
        inputs = {
            "chromosome_moments": [self.cloud(path) for path in stats],
            "chromosome_count": 2,
            "donor_count": 3200,
            "docker_image": "unused",
            "preemptible_tries": 0,
        }
        output = self.root / "fitted"
        self.run_task("FitMethBatVariability", output, inputs)
        self.assertEqual((output / "variability.tsv.gz").read_text(), "95")
        self.assertEqual((output / "variability-fit-status.txt").read_text().strip(), "fitted")
        self.assertTrue((output / "variable_regions.bed.gz").is_file())
        unfinished = self.root / "unavailable trend"
        self.run_task("FitMethBatVariability", unfinished, {
            **inputs, "min_variability_donor_call_percent": 90,
        })
        self.assertEqual((unfinished / "variability.tsv.gz").read_text(), "90")
        self.assertEqual((unfinished / "variability-fit-status.txt").read_text().strip(), "insufficient_trend_data")
        self.assertFalse((unfinished / "variable_regions.bed.gz").exists())
        output_types = {output.name: str(output.type) for output in self.tasks["FitMethBatVariability"].outputs}
        self.assertEqual(output_types["retained_bed"], "File?")
        self.assertEqual(output_types["fit_status"], "String")
        self.run_task("FitMethBatVariability", self.root / "incomplete",
                      inputs | {"chromosome_count": 3},
                      want_error="expected one variability statistics file per chromosome")

    def prepare_inputs(self, extra_regions="", **options):
        path = self.root / "merged bedGraph.gz"
        with gzip.open(path, "wt") as out:
            out.write("#methbat_version=0.17.0-7c5e249\n#chrom\tstart\tend\tscore\n"
                      "chr21\t10\t20\t0.91\nchr21\t20\t30\t0.42\nchr21\t30\t40\t0.10\n")
            out.write(extra_regions)
        manifest = self.root / "sample manifest.tsv"
        manifest.write_text("identifier\tfilename\tlabels\n"
                            '"s1"\tgs://pileups/covered\t\n'
                            "s2\tgs://pileups/missing\t\n")
        prepared = self.root / "prepared"
        self.run_task("PrepareProfileInputs", prepared, {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(path),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
            **options,
        })
        self.assertEqual((prepared / "chromosomes.list").read_text().splitlines(), ["chr21"])
        self.assertEqual((prepared / "donor-count.txt").read_text().strip(), "2")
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

    def install_profile_kernel(self):
        kernel = self.bin / "methbat_weighted_profile"
        installed = shutil.which(kernel.name)
        if installed:
            kernel.symlink_to(installed)
        else:
            subprocess.run([
                os.environ.get("CXX", "c++"), "-std=c++17", "-O2",
                str(ROOT / "tools/methbat/methbat_weighted_profile.cpp"),
                "-lz", "-o", str(kernel),
            ], check=True)

    def test_weighted_profiling_rejects_version_two_before_staging(self):
        regions = self.root / "regions.tsv"
        regions.write_text("chrom\tstart\tend\tregion_id\tfitted_combined_methyl\nchr21\t10\t20\tchr21:10-20\t0.5\n")
        batch = self.root / "samples.tsv"
        batch.write_text("identifier\tfilename\tdonor\tlabels\ns1\tgs://pileups/covered\t1\t\n")
        kernel = self.bin / "methbat_weighted_profile"
        kernel.write_text('#!/bin/sh\ntest "$1" = --version || exit 1\necho "methbat_weighted_profile 2"\n')
        kernel.chmod(0o700)
        shared = self.root / "shared counts.tsv"
        shared.write_text("region_id\tn_shared_cpgs\n")
        mask = self.root / "shared mask.bed.gz"
        with gzip.open(mask, "wt") as handle:
            handle.write("#chromosome=chr21\n")
        for index, shared_inputs in enumerate(({}, {
            "shared_cpg_counts": self.cloud(shared), "shared_cpg_mask": self.cloud(mask),
        })):
            with self.subTest(shared=bool(shared_inputs)):
                self.run_task("ProfileSegmentBatch", self.root / f"old kernel {index}", {
                    "regions": self.cloud(regions), "sample_batch": self.cloud(batch), "allow_full_file_fallback": False,
                    "threads": 2, "mem_gb": 16, "disk_gb": 50, "preemptible_tries": 0,
                    "docker_image": "unused", "use_weighted_profile": True,
                    "gcs_billing_project": "billing-project", **shared_inputs,
                }, want_error="methbat_weighted_profile version 3 or later")

    def test_weighted_profiles_with_shared_haplotype_sites_and_coverage(self):
        regions, batches = self.prepare_inputs("chr21\t40\t50\t0.50\nchr21\t50\t60\t0.50\n")
        self.install_profile_kernel()
        (self.bin / "tabix").write_text("""#!/usr/bin/env python3
import sys
if sys.argv[1] == "-l":
    print("chr20")
    sys.exit(0)
_, flag, uri, chrom = sys.argv
assert flag == "-h" and uri.startswith("gs://pileups/") and chrom == "chr21"
print("#chrom\\tbegin\\tend\\tmod_score\\ttype\\tcov\\test_mod_count\\test_unmod_count\\tdiscretized_mod_score")
if uri.startswith("gs://pileups/covered."):
    kind = uri.split(".")[-3]
    rows = {
        "combined": [(11, 4, 0), (12, 0, 16), (22, 4, 0), (31, 1, 2),
                     (41, 24, 0), (42, 0, 24), (51, 4, 8), (52, 4, 10)],
        "hap1": [(11, 4, 0), (12, 2, 4), (13, 0, 16), (22, 4, 0),
                 (41, 20, 0), (42, 0, 4), (51, 0, 8), (52, 2, 6)],
        "hap2": [(11, 0, 8), (12, 2, 6), (13, 1, 2), (22, 0, 4),
                 (41, 4, 0), (42, 0, 20), (51, 4, 0), (52, 2, 4)],
    }
    for pos, methylated, unmethylated in rows[kind]:
        print(chrom, pos, pos + 1, 0, kind, methylated + unmethylated,
              methylated, unmethylated, 0, sep="\\t")
""")
        common = {"use_weighted_profile": True, "docker_image": "unused", "preemptible_tries": 0}
        profiles = []
        for i, batch in enumerate(batches):
            run = self.root / f"weighted {i}"
            self.run_task("ProfileSegmentBatch", run, {
                **common, "regions": regions, "sample_batch": batch, "gcs_billing_project": "billing-project",
                "allow_full_file_fallback": False, "threads": 2, "mem_gb": 16, "disk_gb": 50,
                "min_combined_depth": 4, "min_haplotype_depth": 4, "min_profile_cpgs": 2,
            })
            profiles.append(self.cloud(run / "profile_batch.tsv.gz"))

        with gzip.open(self.localized[profiles[0]], "rt") as f:
            first, below_region_cutoff, below_coverage_cutoff, null, reversed_haplotypes = list(
                csv.DictReader(f, delimiter="\t")
            )
        # Haplotype fractions agree at each CpG even though the read-weighted fractions differ.
        self.assertEqual(null["n_asm_cpgs"], "2")
        self.assertAlmostEqual(float(null["hap1_weighted_raw_pp"]), 100 * 20 / 24, places=6)
        self.assertAlmostEqual(float(null["hap2_weighted_raw_pp"]), 100 * 4 / 24, places=6)
        self.assertEqual(float(null["asm_delta_pp"]), 0)
        self.assertEqual(float(null["asm_abs_delta_pp"]), 0)
        self.assertEqual(float(first["combined_weighted_raw_pp"]), 20)
        self.assertNotIn("combined_weighted_pp", first)
        self.assertEqual(float(first["combined_median_depth"]), 10)
        self.assertEqual(first["n_asm_cpgs"], "2")
        self.assertEqual(first["hap1_unmethylated_reads"], "4")
        self.assertEqual(first["hap2_unmethylated_reads"], "14")
        self.assertAlmostEqual(float(first["hap1_weighted_raw_pp"]), 60)
        self.assertAlmostEqual(float(first["hap2_weighted_raw_pp"]), 12.5)
        self.assertEqual(float(first["hap1_mean_depth_at_matched_cpgs"]), 5)
        self.assertEqual(float(first["hap2_mean_depth_at_matched_cpgs"]), 8)
        # The two matched CpGs have raw site differences of -1 and -1/12.
        delta = -100 * 13 / 24
        self.assertAlmostEqual(float(first["asm_delta_pp"]), delta, places=6)
        self.assertAlmostEqual(float(first["asm_abs_delta_pp"]), abs(delta), places=6)
        self.assertAlmostEqual(float(reversed_haplotypes["asm_delta_pp"]), -delta, places=6)
        self.assertAlmostEqual(float(reversed_haplotypes["asm_abs_delta_pp"]), abs(delta), places=6)
        observed_weight = comb(10, 6) * comb(16, 2)
        fisher = sum(w for x in range(9) if (w := comb(10, x) * comb(16, 8 - x)) <= observed_weight)
        self.assertAlmostEqual(float(first["asm_fishers_pvalue"]), fisher / comb(26, 8), places=7)
        self.assertEqual(below_region_cutoff["combined_weighted_raw_pp"], "NA")
        self.assertEqual(below_region_cutoff["combined_methylated_reads"], "4")
        self.assertEqual(below_region_cutoff["n_asm_cpgs"], "1")
        self.assertEqual(below_region_cutoff["asm_delta_pp"], "NA")
        self.assertEqual(below_region_cutoff["asm_abs_delta_pp"], "NA")
        self.assertEqual(below_region_cutoff["asm_fishers_pvalue"], "NA")
        self.assertEqual(below_coverage_cutoff["n_combined_cpgs"], "0")

        gathered = self.root / "weighted gathered"
        self.run_task("GatherSegmentProfiles", gathered, {
            **common, "regions": regions, "profiles": profiles, "sample_batches": batches,
            "prefix": "weighted", "disk_gb": 50,
        })
        for suffix, expected in (("profile.bed.gz", 0.20), ("asm_profile.bed.gz", abs(delta) / 100)):
            with gzip.open(gathered / f"weighted.{suffix}", "rt") as f:
                rows = list(csv.reader(f, delimiter="\t"))
            self.assertAlmostEqual(float(rows[1][-2]), expected)
            self.assertEqual(rows[1][-1], "NA")
            self.assertEqual(rows[2][-2:], ["NA", "NA"])
            if suffix == "asm_profile.bed.gz":
                self.assertEqual(float(rows[4][-2]), 0)
                self.assertAlmostEqual(float(rows[5][-2]), abs(delta) / 100)
        with gzip.open(gathered / "weighted.region_summary.tsv.gz", "rt") as f:
            summary = list(csv.DictReader(f, delimiter="\t"))
        self.assertAlmostEqual(float(summary[0]["mean_combined_methyl"]), 0.20)
        self.assertEqual(summary[0]["n_haplotype_delta"], "1")
        self.assertAlmostEqual(float(summary[0]["mean_abs_haplotype_delta"]), abs(delta) / 100)
        self.assertEqual(float(summary[0]["median_matched_asm_cpgs"]), 2)
        self.assertEqual(float(summary[0]["median_hap1_total_reads_per_donor"]), 10)
        self.assertEqual(float(summary[0]["median_hap2_total_reads_per_donor"]), 16)
        self.assertEqual(float(summary[0]["median_hap1_mean_depth_at_matched_cpgs"]), 5)
        self.assertEqual(float(summary[0]["median_hap2_mean_depth_at_matched_cpgs"]), 8)
        self.assertEqual(summary[1]["n_combined_na"], "2")
        merged = self.root / "weighted merged"
        self.run_task("MergeChromosomeTables", merged, {
            "files": [self.cloud(gathered / "weighted.region_summary.tsv.gz")],
            "output_name": "all regions.tsv", "table_type": "summary",
        })
        with gzip.open(merged / "all regions.tsv.gz", "rt") as f:
            self.assertEqual(list(csv.DictReader(f, delimiter="\t")), summary)
        self.assertFalse((gathered / "weighted.variability_moments.tsv").exists())

        mask = self.root / "prepared chr21.bed.gz"
        with gzip.open(mask, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\nchr21\t11\t12\nchr21\t22\t23\n")
        masked = self.root / "weighted masked"
        self.run_task("ProfileSegmentBatch", masked, {
            **common, "regions": regions, "sample_batch": batches[0], "gcs_billing_project": "billing-project",
            "allow_full_file_fallback": False, "threads": 2, "mem_gb": 16, "disk_gb": 50,
            "min_combined_depth": 4, "min_haplotype_depth": 4, "min_profile_cpgs": 1,
            "cohort_cpg_mask": self.cloud(mask),
        })
        with gzip.open(masked / "profile_batch.tsv.gz", "rt") as f:
            first = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(first["n_combined_cpgs"], "1")
        self.assertEqual(first["n_asm_cpgs"], "1")
        self.assertEqual(float(first["combined_weighted_raw_pp"]), 100)
        self.assertEqual(float(first["hap1_weighted_raw_pp"]), 100)
        self.assertEqual(float(first["hap2_weighted_raw_pp"]), 0)

    def test_segmentation_cpg_mask_applies_to_all_tracks_through_gather(self):
        mask = self.root / "segmentation CpGs.bed"
        mask.write_text("#chromosome=chr21\n#min_sample_percent=90\n#donor_count=2\n#cohort_min_median_depth=5\n"
                        + "".join(f"chr21\t{pos}\t{pos + 1}\n"
                                  for pos in (*range(10, 15), *range(20, 25))))
        regions, batches = self.prepare_inputs(
            segmentation_cpg_masks=[self.cloud(mask)], use_weighted_profile=True,
        )
        prepared = self.root / "prepared"
        counts, = prepared.glob("shared-counts-*.tsv")
        self.assertEqual(counts.read_text().splitlines(), [
            "region_id\tn_shared_cpgs", "chr21:10-20\t5", "chr21:20-30\t5", "chr21:30-40\t0",
        ])
        mask, = prepared.glob("shared-mask-*.bed.gz")
        self.install_profile_kernel()
        (self.bin / "tabix").write_text("""#!/usr/bin/env python3
import sys
if sys.argv[1] == "-l":
    print("chr20")
    sys.exit(0)
_, flag, uri, chrom = sys.argv
assert flag == "-h" and chrom == "chr21"
print("#chrom\\tbegin\\tend\\tmod_score\\ttype\\tcov\\test_mod_count\\test_unmod_count\\tdiscretized_mod_score")
kind = uri.split(".")[-3]
if "covered" in uri:
    rows = {"combined": [(10, 4, 0), (11, 0, 20), (12, 4, 0), (13, 4, 0),
                         (14, 3, 0), (19, 0, 90), (20, 4, 4), (21, 1, 6), (22, 4, 0),
                         (25, 4, 4), (30, 4, 4)],
            "hap1": [(20, 0, 4), (21, 1, 2), (25, 4, 0), (30, 4, 0)],
            "hap2": [(20, 4, 0), (21, 0, 4), (25, 0, 4), (30, 0, 4)]}[kind]
else:
    rows = {"combined": [(10, 4, 0), (11, 0, 20), (12, 4, 0), (13, 0, 20), (14, 0, 20)],
            "hap1": [], "hap2": []}[kind]
for pos, methylated, unmethylated in rows:
    print(chrom, pos, pos + 1, 0, kind, methylated + unmethylated,
          methylated, unmethylated, 0, sep="\\t")
""")
        batch_inputs = {
            "regions": regions, "shared_cpg_mask": self.cloud(mask), "shared_cpg_counts": self.cloud(counts),
            "allow_full_file_fallback": False, "threads": 2, "mem_gb": 16, "disk_gb": 50,
            "preemptible_tries": 0, "docker_image": "unused", "use_weighted_profile": True,
        }
        profiles = []
        for index, batch in enumerate(batches):
            out = self.root / f"shared batch {index}"
            self.run_task("ProfileSegmentBatch", out, {**batch_inputs, "sample_batch": batch})
            profiles.append(self.cloud(out / "profile_batch.tsv.gz"))
        equal_betas = [0.75, 0.40]
        with gzip.open(self.localized[profiles[0]], "rt") as handle:
            first, second, empty = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(first["n_combined_cpgs"], "4")
        self.assertEqual(first["n_shared_cpgs"], "5")
        self.assertAlmostEqual(float(first["combined_equal_raw_pp"]), 75)
        self.assertNotIn("combined_equal_pp", first)
        self.assertEqual(second["n_combined_cpgs"], "3")
        self.assertEqual(second["combined_equal_raw_pp"], "NA")
        self.assertEqual(second["combined_weighted_raw_pp"], "NA")
        # Only site 20 is shared and has enough reads on both haplotypes.
        self.assertEqual(second["n_asm_cpgs"], "1")
        self.assertEqual(float(second["asm_delta_pp"]), 100)
        self.assertEqual(float(second["asm_abs_delta_pp"]), 100)
        self.assertEqual(empty["n_shared_cpgs"], "0")
        self.assertEqual(empty["combined_equal_raw_pp"], "NA")
        self.assertEqual(empty["n_asm_cpgs"], "0")
        self.assertEqual(empty["asm_abs_delta_pp"], "NA")

        cohort = self.root / "broader median-depth CpGs.bed.gz"
        with gzip.open(cohort, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\n")
            for pos in (*range(10, 15), *range(20, 26), 30):
                handle.write(f"chr21\t{pos}\t{pos + 1}\n")
        out = self.root / "shared with cohort"
        self.run_task("ProfileSegmentBatch", out, {
            **batch_inputs, "sample_batch": batches[0], "cohort_cpg_mask": self.cloud(cohort),
        })
        with gzip.open(out / "profile_batch.tsv.gz", "rt") as handle:
            self.assertEqual(list(csv.DictReader(handle, delimiter="\t")), [first, second, empty])

        out = self.root / "shared stricter"
        self.run_task("ProfileSegmentBatch", out, {
            **batch_inputs, "sample_batch": batches[0], "min_shared_cpg_coverage_percent": 81,
        })
        with gzip.open(out / "profile_batch.tsv.gz", "rt") as handle:
            self.assertEqual(next(csv.DictReader(handle, delimiter="\t"))["combined_equal_raw_pp"], "NA")
        self.run_task("ProfileSegmentBatch", self.root / "unlocalized shared counts", {
            **batch_inputs, "sample_batch": batches[0], "shared_cpg_counts": "gs://missing/counts.tsv",
        }, want_error="localization error")
        self.run_task("ProfileSegmentBatch", self.root / "unlocalized shared mask", {
            **batch_inputs, "sample_batch": batches[0], "shared_cpg_mask": "gs://missing/mask.bed.gz",
        }, want_error="localization error")

        out = self.root / "gather shared"
        self.run_task("GatherSegmentProfiles", out, {
            "regions": regions, "sample_batches": batches, "profiles": profiles, "prefix": "shared",
            "disk_gb": 50, "preemptible_tries": 0, "docker_image": "unused", "use_weighted_profile": True,
            "shared_cpg_counts": self.cloud(counts), "filter_variable_regions": True,
        })
        with gzip.open(out / "shared.profile.bed.gz", "rt") as handle:
            _, kept, below, empty = list(csv.reader(handle, delimiter="\t"))
        for actual, expected in zip(kept[4:], equal_betas):
            self.assertAlmostEqual(float(actual), expected)
        self.assertEqual(below[4:], ["NA", "NA"])
        self.assertEqual(empty[4:], ["NA", "NA"])
        with gzip.open(out / "shared.asm_profile.bed.gz", "rt") as handle:
            _, _, asm_below, asm_empty = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(asm_below[4:], ["1.0", "NA"])
        self.assertEqual(asm_empty[4:], ["NA", "NA"])
        with gzip.open(out / "shared.region_summary.tsv.gz", "rt") as handle:
            first, second, _ = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(first["n_shared_cpgs"], "5")
        self.assertEqual(second["n_combined_na"], "2")
        with (out / "shared.variability_moments.tsv").open() as handle:
            first, second, _ = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(first["retained_cpgs"], "5")
        self.assertAlmostEqual(float(first["transformed_mean"]),
                               sum(abs(log(beta / (1 - beta))) for beta in equal_betas) / 2)
        self.assertEqual(second["n_observed"], "0")

    def test_shared_mask_checks_cohort_size_and_depth(self):
        regions = self.root / "fitted.bedgraph"
        regions.write_text("#score_units=fraction\nchr21\t10\t20\t0.5\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("donor\tgs://pileups/covered\n")
        mask = self.root / "chr21.bed"
        mask.write_text("#chromosome=chr21\n#shared_min_depth=6\n#shared_donor_count=2\nchr21\t10\t11\n")
        inputs = {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(regions),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
            "shared_cpg_masks": [self.cloud(mask)],
        }
        self.run_task("PrepareProfileInputs", self.root / "no image", inputs,
                      want_error="requires weighted_profile_image")
        inputs["use_weighted_profile"] = True
        self.run_task("PrepareProfileInputs", self.root / "different depth", inputs,
                      want_error="shared_min_depth is 6, expected 4")
        self.run_task("PrepareProfileInputs", self.root / "different cohort", {
            **inputs, "min_combined_depth": 6,
        }, want_error="shared_donor_count is 2, expected 1")

    def test_shared_mask_rejects_a_localized_segmentation_presence_mask(self):
        regions = self.root / "fitted.bedgraph"
        regions.write_text("#score_units=fraction\nchr21\t10\t20\t0.5\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("donor\tgs://pileups/covered\n")
        inputs = {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(regions),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
            "use_weighted_profile": True,
        }

        custom_mask = self.root / "custom CpGs.bed"
        custom_mask.write_text("chr21\t10\t11\n")
        prepared = self.root / "prepared custom mask"
        self.run_task("PrepareProfileInputs", prepared, {
            **inputs, "shared_cpg_masks": [self.cloud(custom_mask)],
        })
        counts = prepared / "shared-counts-00000.tsv"
        self.assertEqual(counts.read_text(), "region_id\tn_shared_cpgs\nchr21:10-20\t1\n")

        presence_mask = self.root / "segmentation presence.bed.gz"
        with gzip.open(presence_mask, "wt") as handle:
            handle.write("#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n"
                         "#chrom\tstart\tend\nchr21\t10\t11\n")
        self.run_task("PrepareProfileInputs", self.root / "presence mask in shared mode", {
            **inputs, "shared_cpg_masks": [self.cloud(presence_mask)],
        }, want_error="segmentation presence mask supplied as shared_cpg_masks")
        self.run_task("PrepareProfileInputs", self.root / "conflicting mask inputs", {
            **inputs, "shared_cpg_masks": [self.cloud(custom_mask)],
            "segmentation_cpg_masks": [self.cloud(presence_mask)],
        }, want_error="provide segmentation_cpg_masks or shared_cpg_masks")
        self.run_task("PrepareProfileInputs", self.root / "unexpected segmentation mask format", {
            **inputs, "segmentation_cpg_masks": [self.cloud(custom_mask)],
        }, want_error="missing segmentation mask metadata")
        wrong_donors = self.root / "wrong donors.bed"
        wrong_donors.write_text("#chromosome=chr21\n#min_sample_percent=90\n#donor_count=2\nchr21\t10\t11\n")
        self.run_task("PrepareProfileInputs", self.root / "different segmentation donor count", {
            **inputs, "segmentation_cpg_masks": [self.cloud(wrong_donors)],
        }, want_error="donor_count is 2, expected 1")

    def test_requested_chromosome_order_matches_glob_order(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("#score_units=fraction\nchr21\t10\t20\t0.42\nchr1\t20\t30\t0.51\n")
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

    def test_merged_profile_requires_fractional_scores_to_count_cpgs(self):
        manifest = self.root / "cohort.tsv"
        manifest.write_text("donor\tgs://pileups/covered\n")
        bedgraph = self.root / "merged.bedgraph.gz"
        merged_rows = ("#postprocess=adjacent_merge;max_gap_bp=1000;rule=class_aware\n"
                       "#chrom\tstart\tend\tscore\nchr21\t10\t40\t0.405\n")
        with gzip.open(bedgraph, "wt") as out:
            out.write("#score_units=fraction\n" + merged_rows)
        mask = self.root / "merged chr21 mask's sites.bed.gz"
        with gzip.open(mask, "wt") as out:
            out.write("#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n"
                      "#postprocess=adjacent_profile_mask;site_filter=canonical_sites_in_native_fitted_intervals\n"
                      "#chrom\tstart\tend\nchr21\t10\t11\nchr21\t19\t20\nchr21\t30\t31\nchr21\t39\t40\n")
        prepared = self.root / "prepared merged"
        inputs = {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "segmentation_cpg_masks": [self.cloud(mask)], "chromosomes": ["chr21"],
            "samples_per_batch": 1, "docker_image": "unused", "use_weighted_profile": True,
        }
        self.run_task("PrepareProfileInputs", prepared, inputs)
        self.assertEqual((prepared / "shared-counts-00000.tsv").read_text(),
                         "region_id\tn_shared_cpgs\nchr21:10-40\t4\n")

        with gzip.open(bedgraph, "wt") as out:
            out.write("#score_units=percent\n" + merged_rows)
        rejected = self.root / "rejected merged"
        self.run_task("PrepareProfileInputs", rejected, inputs, want_error="expected fractional bedGraph scores")
        self.assertEqual(list(rejected.glob("shared-counts-*.tsv")), [])

    def test_localized_cpg_masks_follow_chromosome_order_and_allow_empty_chromosomes(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("#score_units=fraction\nchr21\t10\t20\t0.42\nchr1\t20\t30\t0.51\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        mask = self.root / "mask space'.bed"
        mask.write_text("chr1\t20\t21\nchr1\t25\t26\n")
        empty = self.root / "chr21.empty.bed.gz"
        with gzip.open(empty, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\n")
        prepared = self.root / "prepared"
        base = {"manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
                "chromosomes": ["chr1", "chr21"], "samples_per_batch": 1, "docker_image": "unused"}
        self.run_task("PrepareProfileInputs", prepared, {
            **base, "cohort_cpg_masks": [self.cloud(empty), self.cloud(mask)],
            "use_weighted_profile": True, "filter_variable_regions": True,
        })
        first, second = sorted(prepared.glob("mask-*.bed.gz"))
        with gzip.open(first, "rt") as handle:
            self.assertEqual(handle.read().splitlines(), ["#chromosome=chr1", "#chrom\tstart\tend",
                                                         "chr1\t20\t21", "chr1\t25\t26"])
        with gzip.open(second, "rt") as handle:
            self.assertEqual(handle.read().splitlines(), ["#chromosome=chr21", "#chrom\tstart\tend"])
        self.run_task("PrepareProfileInputs", self.root / "missing chromosome mask", {
            **base, "cohort_cpg_masks": [self.cloud(empty)],
        }, want_error="missing a mask for chr1")
        self.run_task("PrepareProfileInputs", self.root / "unresolved mask", {
            **base, "cohort_cpg_masks": ["gs://unlocalized/chr21.bed.gz"],
        }, want_error="localization error")
        self.run_task("PrepareProfileInputs", self.root / "missing mask for variability", {
            **base, "use_weighted_profile": True, "filter_variable_regions": True,
        }, want_error="requires cohort_cpg_masks")
        self.run_task("PrepareProfileInputs", self.root / "legacy mode with variability", {
            **base, "cohort_cpg_masks": [self.cloud(empty), self.cloud(mask)], "filter_variable_regions": True,
        }, want_error="requires weighted_profile_image")
        self.run_task("PrepareProfileInputs", self.root / "invalid donor call rate", {
            **base, "cohort_cpg_masks": [self.cloud(empty), self.cloud(mask)],
            "use_weighted_profile": True, "filter_variable_regions": True,
            "min_variability_donor_call_percent": 101,
        }, want_error="min_variability_donor_call_percent must be between 0 and 100")
        (self.bin / "methbat_filter_variability.R").write_text(
            "#!/usr/bin/env python3\nimport sys\nassert sys.argv[1:] == ['--check-runtime']\n")
        self.run_task("PrepareProfileInputs", self.root / "old weighted image", {
            **base, "cohort_cpg_masks": [self.cloud(empty), self.cloud(mask)],
            "use_weighted_profile": True, "filter_variable_regions": True,
        }, want_error="weighted_profile_image must support scrapper variability fitting with fit status")

    def test_mask_filters_staged_tracks_before_index_and_during_full_fallback(self):
        regions, _ = self.prepare_inputs()
        mask = self.root / "chr21.keep.bed.gz"
        with gzip.open(mask, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\nchr21\t11\t12\n")
        local_prefix = self.root / "local pileup"
        for kind in ("combined", "hap1", "hap2"):
            with gzip.open(f"{local_prefix}.{kind}.bed.gz", "wt") as handle:
                handle.write("#synthetic CpG pileup\nchr11\t11\t12\t50\nchr21\t11\t12\t50\nchr21\t12\t13\t90\n")
        manifest = self.root / "mask manifest.tsv"
        manifest.write_text("identifier\tfilename\tlabels\n"
                            "indexed\tgs://pileups/covered\t\n"
                            f"fallback\t{local_prefix}\t\n")
        tabix = self.bin / "tabix"
        tabix.write_text(tabix.read_text().replace('    assert args[0] == "-h"',
            '    if not args[1].startswith("gs://"):\n        sys.exit(4)\n    assert args[0] == "-h"')
            + '        print("chr21\\t12\\t13\\t90")\n')
        methbat = self.bin / "methbat"
        needle = '    assert "chr21\\t11\\t12\\t50" in gzip.open(path, "rt").read()'
        methbat.write_text(methbat.read_text().replace(needle,
            needle + '\n    assert "chr21\\t12\\t13\\t90" not in gzip.open(path, "rt").read()'
            '\n    assert "chr11\\t11\\t12\\t50" not in gzip.open(path, "rt").read()'))
        inputs = {"regions": regions, "sample_batch": self.cloud(manifest), "gcs_billing_project": "billing-project",
                  "allow_full_file_fallback": True, "threads": 2, "mem_gb": 16, "disk_gb": 50,
                  "preemptible_tries": 0, "docker_image": "unused"}
        run = self.root / "masked"
        self.run_task("ProfileSegmentBatch", run, {**inputs, "cohort_cpg_mask": self.cloud(mask)})
        with gzip.open(run / "profile_batch.tsv.gz", "rt") as handle:
            output = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(row["sample_id"], row["mean_combined_methyl"]) for row in output[:2]],
                         [("indexed", "0.9"), ("fallback", "0.9")])
        empty_mask = self.root / "chr21.empty.bed.gz"
        with gzip.open(empty_mask, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\n")
        empty_run = self.root / "empty mask"
        self.run_task("ProfileSegmentBatch", empty_run, {**inputs, "cohort_cpg_mask": self.cloud(empty_mask)})
        with gzip.open(empty_run / "profile_batch.tsv.gz", "rt") as handle:
            self.assertEqual({row["summary_label"] for row in csv.DictReader(handle, delimiter="\t")}, {"NoData"})
        self.run_task("ProfileSegmentBatch", self.root / "unlocalized batch mask", {
            **inputs, "cohort_cpg_mask": "gs://unlocalized/chr21.bed.gz",
        }, want_error="localization error")

    def test_gather_calculates_variability_from_bounded_raw_profiles(self):
        regions, batches = self.prepare_inputs()
        mask = self.root / "chr21.keep.bed.gz"
        with gzip.open(mask, "wt") as handle:
            handle.write("#chromosome=chr21\n#chrom\tstart\tend\nchr21\t10\t11\nchr21\t19\t20\nchr21\t20\t21\n")
        header = ("sample_id region_id combined_weighted_raw_pp n_combined_cpgs "
                  "combined_methylated_reads combined_unmethylated_reads combined_median_depth hap1_weighted_raw_pp "
                  "hap2_weighted_raw_pp asm_delta_pp asm_abs_delta_pp n_asm_cpgs "
                  "hap1_methylated_reads hap1_unmethylated_reads hap2_methylated_reads hap2_unmethylated_reads "
                  "asm_fishers_pvalue hap1_mean_depth_at_matched_cpgs hap2_mean_depth_at_matched_cpgs").split()
        profiles = []
        for i, sample in enumerate(('"s1"', "s2")):
            path = self.root / f"weighted batch {i}.tsv.gz"
            with gzip.open(path, "wt", newline="") as handle:
                rows = csv.writer(handle, delimiter="\t")
                rows.writerow(header)
                values = ((40, 2, 4, 6, 5), (50, 1, 3, 3, 6), (0, 1, 0, 4, 4)) if i == 0 else (
                    (0, 1, 0, 4, 4), ("NA", 0, 0, 0, "NA"), (100, 1, 100, 0, 100))
                for interval, quantities in zip(("10-20", "20-30", "30-40"), values):
                    rows.writerow((sample, f"chr21:{interval}", *quantities, *(["NA"] * 4), *([0] * 5),
                                   "NA", "NA", "NA"))
            profiles.append(self.cloud(path))
        gathered = self.root / "gathered variability"
        base = {"regions": regions, "profiles": profiles, "sample_batches": batches, "prefix": "masked profile",
                "disk_gb": 50, "preemptible_tries": 0, "docker_image": "unused", "use_weighted_profile": True}
        self.run_task("GatherSegmentProfiles", gathered, {
            **base, "cohort_cpg_mask": self.cloud(mask), "filter_variable_regions": True,
        })
        with (gathered / "masked profile.variability_moments.tsv").open() as handle:
            first, second, third = csv.DictReader(handle, delimiter="\t")
        self.assertEqual([row["retained_cpgs"] for row in (first, second, third)], ["2", "1", "0"])
        self.assertEqual([row["n_observed"] for row in (first, second, third)], ["2", "1", "2"])
        a, b = log(0.60 / 0.40), log(0.995 / 0.005)
        self.assertAlmostEqual(float(first["transformed_mean"]), (a + b) / 2)
        self.assertAlmostEqual(float(first["transformed_variance"]), (a - b) ** 2 / 2)
        self.assertEqual(float(second["transformed_mean"]), 0)
        self.assertEqual(second["transformed_variance"], "NA")
        self.assertAlmostEqual(float(third["transformed_mean"]), b)
        self.assertEqual(float(third["transformed_variance"]), 0)
        with gzip.open(gathered / "masked profile.profile.bed.gz", "rt") as handle:
            last = list(csv.reader(handle, delimiter="\t"))[-1]
        self.assertEqual([float(value) for value in last[-2:]], [0, 1])
        self.run_task("GatherSegmentProfiles", self.root / "unlocalized gather mask", {
            **base, "cohort_cpg_mask": "gs://unlocalized/chr21.bed.gz", "filter_variable_regions": True,
        }, want_error="localization error")

    def test_duplicate_bed_prefix_across_profile_batches_is_rejected(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("chr21\t10\t20\t0.42\n")
        manifest = self.root / "sample manifest.tsv"
        manifest.write_bytes(b"identifier\tfilename\tlabels\r\n"
                             b"s1\tgs://pileups/donor\tfirst\r\n"
                             b"s2\tgs://pileups/donor\tsecond\r\n")
        self.run_task("PrepareProfileInputs", self.root / "duplicate prefix", {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
        }, want_error="duplicate BED prefix")

    def test_explicit_blank_chromosome_is_rejected(self):
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("chr21\t10\t20\t0.42\n")
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        self.run_task("PrepareProfileInputs", self.root / "blank chromosome", {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": [""], "samples_per_batch": 1, "docker_image": "unused",
        }, want_error="unique, nonempty chromosome names")

    def test_prepare_rejects_percent_bedgraph_even_when_score_is_below_one(self):
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        bedgraph = self.root / "segments.bedgraph"
        for index, metadata in enumerate(("##methbat_version=1.2.0-7a582da", "#score_units=percent")):
            with self.subTest(metadata=metadata):
                bedgraph.write_text(f"{metadata}\nchr21\t10\t20\t0.8\n")
                self.run_task("PrepareProfileInputs", self.root / f"percent scale {index}", {
                    "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
                    "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
                }, want_error="expected fractional bedGraph scores")

    def test_prepare_requires_units_for_an_unversioned_bedgraph(self):
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        bedgraph = self.root / "segments.bedgraph"
        bedgraph.write_text("chr21\t10\t20\t0.8\n")
        inputs = {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
        }
        self.run_task("PrepareProfileInputs", self.root / "unversioned bedGraph", inputs,
                      want_error="set unversioned_bedgraph_score_units")
        output = self.root / "fraction declared"
        self.run_task("PrepareProfileInputs", output, {
            **inputs, "unversioned_bedgraph_score_units": "fraction",
        })
        self.assertIn("chr21:10-20\t0.8", (output / "regions-00000.tsv").read_text())

    def test_prepare_accepts_late_comments_and_rejects_late_score_metadata(self):
        manifest = self.root / "manifest.tsv"
        manifest.write_text("s1\tgs://pileups/covered\n")
        bedgraph = self.root / "segments.bedgraph"
        inputs = {
            "manifest_file": self.cloud(manifest), "combined_methyl_bedgraph": self.cloud(bedgraph),
            "chromosomes": [], "samples_per_batch": 1, "docker_image": "unused",
        }
        first = "#score_units=fraction\nchr21\t10\t20\t0.8\n"
        second = "chr21\t20\t30\t0.8\n"
        bedgraph.write_text(first + "# comment between intervals\n" + second)
        self.run_task("PrepareProfileInputs", self.root / "ordinary comment", inputs)
        for index, metadata in enumerate(("##methbat_version=1.2.0", "#score_units=percent")):
            with self.subTest(metadata=metadata):
                bedgraph.write_text(first + metadata + "\n" + second)
                self.run_task("PrepareProfileInputs", self.root / f"late units {index}", inputs,
                              want_error="bedGraph score metadata after data rows")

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
