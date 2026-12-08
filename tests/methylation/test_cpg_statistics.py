"""Check the standalone CpG statistics workflow, staging, and reducer."""

import gzip
import json
import os
from pathlib import Path
import shlex
import shutil
from statistics import stdev
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import WDL


ROOT = Path(__file__).resolve().parents[2]
DESCRIPTOR = ROOT / "workflows/methylation/CpgStatistics.wdl"
TOOLS = ROOT / "tools/cpg_statistics"
STAGER = Path(os.environ.get("CPG_STATS_SCRIPT", TOOLS / "stage.py"))
HEADER = (
    "##pb-cpg-tools-version=3.0.0\n"
    "##pileup-mode=model\n"
    "#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count\tdiscretized_mod_score\n"
)
CUTOFFS = [4, 8, 10, 15]
CHROM = "chr21"

# Keep synthetic input completely local and simulate the two indexed reads used by staging.
FAKE_TABIX = r'''
import gzip
import json
import os
from pathlib import Path
import sys

mode, indexed_source, *regions = sys.argv[1:]
source, delimiter, index = indexed_source.partition("##idx##")
if not delimiter or index != source + ".tbi":
    sys.exit("fixture expected the explicit colocated Tabix index")
if "://" in source:
    fixture = json.loads(os.environ.get("TABIX_REMOTE_URIS", "{}")).get(source)
    if fixture is None:
        sys.exit("fixture received an unexpected remote URI")
    if (os.environ.get("GCS_OAUTH_TOKEN") != "fixture-service-token"
            or os.environ.get("GCS_REQUESTER_PAYS_PROJECT") != "fixture-billing"):
        sys.exit("fixture GCS request is missing its credential or billing project")
    path = Path(fixture)
else:
    path = Path(source)
with open(os.environ["TABIX_TRACE"], "a") as trace:
    trace.write(json.dumps([mode, source, *regions]) + "\n")
if not Path(str(path) + ".tbi").is_file():
    sys.exit("fixture index is absent")
with gzip.open(path, "rt") as stream:
    rows = stream.readlines()
if mode == "-l":
    print("\n".join(sorted({row.split("\t")[0] for row in rows if not row.startswith("#")})))
elif mode == "-h" and len(regions) == 1:
    if os.environ.get("TABIX_MISSING_EOF"):
        print(f"[W::bgzf_read_block] No BGZF EOF marker; file '{path}' may be truncated", file=sys.stderr)
    for row in rows:
        if row.startswith("#") or row.split("\t")[0] == regions[0]:
            sys.stdout.write(row)
else:
    sys.exit("fixture expected an indexed chromosome request")
'''


class CloudFileWriter(WDL.StdLib.Base):
    """Simulate localization of files created by command-time WDL writers."""

    def __init__(self, directory):
        super().__init__("1.0", write_dir=str(directory))
        self.paths = {}

    def _virtualize_filename(self, filename):
        uri = "gs://execution-outputs/generated/" + Path(filename).name
        self.paths[uri] = filename
        return uri

    def render(self, task, bindings):
        original = WDL.Expr.Apply._eval

        def map_generated_file(expr, env, library):
            value = original(expr, env, library)
            if (isinstance(expr.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in self.paths):
                return WDL.Value.File(self.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", map_generated_file):
            return task.command.eval(bindings, self).value


class CpgStatisticsContractTest(unittest.TestCase):
    def load_workflow(self):
        self.assertTrue(DESCRIPTOR.is_file(), "The standalone WDL is missing")
        return WDL.load(str(DESCRIPTOR))

    def test_chromosome_scatter_has_typed_manifest_and_file_outputs(self):
        descriptor = self.load_workflow()
        self.assertEqual(descriptor.wdl_version, "1.0")
        self.assertEqual(descriptor.workflow.name, "CpgStatistics")
        self.assertIsInstance(descriptor.workflow.available_inputs["manifest"].type, WDL.Type.File)
        tasks = {task.name: task for task in descriptor.tasks}
        for task_name in ("ValidateCpgStatisticsManifest", "SummarizeCpgChromosome"):
            self.assertIsInstance(tasks[task_name].available_inputs["manifest"].type, WDL.Type.File)
        scatter, = [node for node in descriptor.workflow.body if isinstance(node, WDL.Tree.Scatter)]
        self.assertEqual(str(scatter.expr), "chromosomes")
        self.assertTrue(any(
            isinstance(node, WDL.Tree.Call) and node.callee.name == "SummarizeCpgChromosome"
            for node in scatter.body
        ))
        summaries = tasks["SummarizeCpgChromosome"].outputs
        self.assertGreaterEqual(sum(isinstance(row.type, WDL.Type.File) for row in summaries), 2)
        self.assertTrue(any(isinstance(row.type, WDL.Type.Array)
                            and isinstance(row.type.item_type, WDL.Type.File)
                            for row in descriptor.workflow.outputs))

    def test_localized_manifest_and_generated_chromosome_file_reach_validation(self):
        tasks = {task.name: task for task in self.load_workflow().tasks}
        task = tasks["ValidateCpgStatisticsManifest"]
        uri = "gs://fixture-bucket/sample manifest.tsv"
        with TemporaryDirectory(prefix="test stat paths ") as directory:
            root = Path(directory)
            manifest = root / "cohort's dollar $ and ;.tsv"
            manifest.write_text("identifier\tfilename\nA\tgs://fixture-bucket/A\n", encoding="utf-8")
            inputs = WDL.values_from_json({
                "manifest": uri,
                "chromosomes": [CHROM, "chr22"],
                "read_cutoffs": CUTOFFS,
                "methylation_min_reads": 8,
                "docker_image": "fixture:v1",
            }, task.available_inputs)
            local = WDL.Value.rewrite_env_paths(inputs, lambda file: str(manifest) if file.value == uri else file.value)
            writer = CloudFileWriter(root)
            command = writer.render(task, local)
            self.assertTrue(writer.paths, "The command must use a direct task-local chromosome list writer")
            self.assertNotIn("gs://execution-outputs/generated/", command)
            self.assertNotIn(uri, command)
            combined = "\n".join(Path(path).read_text(encoding="utf-8") for path in writer.paths.values())
            self.assertIn(f"{CHROM}\nchr22\n", combined)
            self.assertIn("/opt/cpg-statistics/stage.py", command)
            script_command = command.replace("/opt/cpg-statistics/stage.py", shlex.quote(str(STAGER)))
            result = subprocess.run(["bash", "-c", script_command], cwd=root, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual((root / "donor_count.txt").read_text().strip(), "1")

            unresolved_command = CloudFileWriter(root).render(task, inputs)
            result = subprocess.run(
                ["bash", "-c", unresolved_command.replace("/opt/cpg-statistics/stage.py", shlex.quote(str(STAGER)))],
                cwd=root, capture_output=True, text=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("localiz", result.stderr.lower())


class CpgStatisticsFixtureTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(prefix="CpG statistics ")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.output = self.root / "out"
        self.fake_bin = self.root / "fake tools"
        self.fake_bin.mkdir()
        tabix = self.fake_bin / "tabix"
        tabix.write_text("#!" + sys.executable + "\n" + FAKE_TABIX, encoding="utf-8")
        tabix.chmod(0o755)
        self.trace = self.root / "tabix trace.jsonl"
        self.env = dict(os.environ, TABIX_TRACE=str(self.trace))
        self.reducer = None

    def compile_reducer(self):
        if self.reducer is not None:
            return self.reducer
        installed = os.environ.get("CPG_STATS_REDUCER")
        if installed:
            executable = shutil.which(installed)
            self.assertIsNotNone(executable, f"Packaged reducer executable {installed} is unavailable")
            path = self.fake_bin / "cpg_statistics_reduce"
            path.symlink_to(Path(executable).resolve())
            self.reducer = path
        else:
            source = TOOLS / "reduce.cpp"
            self.assertTrue(source.is_file(), "The chromosome statistics reducer source is missing")
            self.reducer = self.fake_bin / "cpg_statistics_reduce"
            subprocess.run([
                *shlex.split(os.environ.get("CXX", "c++")), "-std=c++17", "-O2",
                str(source), "-lz", "-o", str(self.reducer),
            ], check=True)
        return self.reducer

    def bed(self, prefix, rows, *, real=False, index=True, legacy=False):
        path = self.root / (prefix + ".combined.bed.gz")
        text = ("" if legacy else HEADER) + "".join(
            f"{chrom}\t{pos}\t{pos+1}\t{score}\tTotal\t{depth}\t0\t{depth}\t0\n"
            for chrom, pos, depth, score in rows
        )
        if real:
            with path.open("wb") as compressed:
                subprocess.run(["bgzip", "-c"], input=text.encode(), stdout=compressed, check=True)
            if index:
                subprocess.run(["tabix", "-p", "bed", str(path)], check=True)
        else:
            with gzip.open(path, "wt", encoding="utf-8") as compressed:
                compressed.write(text)
            if index:
                Path(str(path) + ".tbi").touch()
        return path

    def manifest(self, entries):
        path = self.root / "samples.tsv"
        path.write_text("identifier\tfilename\tlabels\n" + "".join(
            f"{name}\t{bed}\t\n" for name, bed in entries
        ), encoding="utf-8")
        return path

    def run_stager(self, manifest, *, real=False, build=True):
        self.assertTrue(STAGER.is_file(), "The standalone staging script is missing")
        if build:
            self.compile_reducer()
        else:
            reducer = self.fake_bin / "cpg_statistics_reduce"
            reducer.write_text("#!/bin/sh\ntouch unexpected-reducer\nexit 1\n", encoding="utf-8")
            reducer.chmod(0o755)
        paths = [str(self.fake_bin), os.environ["PATH"]]
        if real:
            paths.insert(0, str(Path(shutil.which("tabix")).parent))
        return subprocess.run([
            sys.executable, str(STAGER), "summarize", "--manifest", str(manifest),
            "--chromosome", CHROM, "--read-cutoffs", ",".join(map(str, CUTOFFS)),
            "--methylation-min-reads", "8", "--workers", "2", "--output-dir", str(self.output),
        ], cwd=self.root, env=dict(self.env, PATH=os.pathsep.join(paths)), capture_output=True, text=True)

    def run_reducer(self, paths):
        list_file = self.root / "paths.txt"
        list_file.write_text("".join(str(path) + "\n" for path in paths), encoding="utf-8")
        return subprocess.run([
            str(self.compile_reducer()), "--slices-list", str(list_file), "--chromosome", CHROM,
            "--read-cutoffs", ",".join(map(str, CUTOFFS)), "--methylation-min-reads", "8",
            "--output-dir", str(self.output),
        ], cwd=self.root, capture_output=True, text=True)

    def run_localized_task(self, manifest, *, localize):
        descriptor = WDL.load(str(DESCRIPTOR))
        task = next(task for task in descriptor.tasks if task.name == "SummarizeCpgChromosome")
        uri = "gs://fixture-bucket/analysis/donor manifest.tsv"
        inputs = WDL.values_from_json({
            "manifest": uri,
            "chromosome": CHROM,
            "read_cutoffs": CUTOFFS,
            "methylation_min_reads": 8,
            "workers": 2,
            "mem_gib": 2,
            "disk_gib": 20,
            "billing_project": None,
            "docker_image": "fixture:v1",
        }, task.available_inputs)
        if localize:
            inputs = WDL.Value.rewrite_env_paths(inputs, lambda file: str(manifest) if file.value == uri else file.value)
        writer = CloudFileWriter(self.root)
        command = writer.render(task, inputs)
        self.assertNotIn("gs://execution-outputs/generated/", command)
        command = command.replace("/opt/cpg-statistics/stage.py", shlex.quote(str(STAGER)))
        return subprocess.run(
            ["bash", "-c", command], cwd=self.root, capture_output=True, text=True,
            env=dict(self.env, PATH=os.pathsep.join((str(self.fake_bin), os.environ["PATH"]))),
        )

    def results(self):
        with gzip.open(self.output / f"{CHROM}.cpg_stats.jsonl.gz", "rt", encoding="utf-8") as compressed:
            calls = [json.loads(line) for line in compressed]
        metadata = json.loads((self.output / f"{CHROM}.cpg_stats_metadata.json").read_text(encoding="utf-8"))
        return calls, metadata

    def assert_no_results(self):
        self.assertFalse((self.root / "unexpected-reducer").exists())
        self.assertFalse((self.output / f"{CHROM}.cpg_stats.jsonl.gz").exists())
        self.assertFalse((self.output / f"{CHROM}.cpg_stats_metadata.json").exists())

    def make_four_donors(self):
        bed = self.bed("sample A's $ data", [(CHROM, 10, 4, 90), (CHROM, 20, 4, 30), ("chr22", 10, 99, 99)])
        second = self.bed("sample B", [(CHROM, 10, 8, 20), (CHROM, 30, 6, 50)])
        third = self.bed("sample C", [(CHROM, 10, 12, 80), (CHROM, 20, 14, 10)])
        empty = self.bed("sample D", [])
        return self.manifest([
            ("A", bed.name.removesuffix(".combined.bed.gz")),
            ("B", second),
            ("C", third),
            ("D", empty),
        ])

    def test_indexed_chromosome_statistics_keep_empty_donor_in_denominator(self):
        manifest = self.make_four_donors().rename(self.root / "cohort's dollar $; manifest.tsv")
        self.output = self.root / "output"
        self.compile_reducer()
        unresolved = self.run_localized_task(manifest, localize=False)
        self.assertNotEqual(unresolved.returncode, 0)
        self.assertIn("localiz", unresolved.stderr.lower())
        self.assertFalse(self.trace.exists())
        result = self.run_localized_task(manifest, localize=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        calls, metadata = self.results()
        for key, want in {
            "schema_version": 1, "chromosome": CHROM, "donors": 4, "sites": 3,
            "read_cutoffs": CUTOFFS, "methylation_min_reads": 8,
        }.items():
            self.assertEqual(metadata[key], want, key)
        first, second, third = calls
        self.assertEqual([(row["chrom"], row["begin"], row["end"]) for row in calls],
                         [(CHROM, pos, pos + 1) for pos in (10, 20, 30)])
        self.assertEqual(first["donors_emitted"], 3)
        self.assertEqual(first["donors_by_min_reads"], [3, 2, 1, 0])
        for key, want in {
            "mean_depth_observed": 8, "median_depth_observed": 8,
            "p10_depth_observed": 4.8, "p90_depth_observed": 11.2,
            "mean_depth_all": 6, "median_depth_all": 6, "methylation_donors": 2,
            "mean_methylation_pct": 50, "median_methylation_pct": 50,
            "sd_methylation_pct": stdev((20, 80)), "mad_methylation_pct": 30,
        }.items():
            self.assertAlmostEqual(first[key], want, places=6, msg=key)
        self.assertEqual(second["donors_by_min_reads"], [2, 1, 1, 0])
        self.assertEqual(second["median_depth_all"], 2)
        self.assertEqual(second["methylation_donors"], 1)
        self.assertEqual(second["mean_methylation_pct"], 10)
        self.assertIsNone(second["sd_methylation_pct"])
        self.assertEqual(second["mad_methylation_pct"], 0)
        self.assertEqual(third["median_depth_all"], 0)
        self.assertEqual(third["methylation_donors"], 0)
        for key in ("mean_methylation_pct", "median_methylation_pct", "sd_methylation_pct", "mad_methylation_pct"):
            self.assertIsNone(third[key], key)
        reads = [json.loads(line) for line in self.trace.read_text().splitlines()]
        self.assertEqual(sum(args[0] == "-h" for args in reads), 4)
        self.assertTrue(all(args[2:] == [CHROM] for args in reads if args[0] == "-h"))

    def test_missing_bed_or_index_fails_without_dropping_donor(self):
        good = self.bed("good", [(CHROM, 10, 8, 20)])
        no_index = self.bed("no index", [(CHROM, 10, 9, 50)], index=False)
        for bad in (self.root / "missing.combined.bed.gz", no_index):
            with self.subTest(bed=bad):
                manifest = self.manifest([("A", good), ("B", bad)])
                result = self.run_stager(manifest, build=False)
                self.assertNotEqual(result.returncode, 0)
                self.assert_no_results()

    def test_contig_alias_is_not_silently_accepted_as_a_zero_coverage_donor(self):
        good = self.bed("good", [(CHROM, 10, 8, 20)])
        for alias_name in ("21", "NC_000021.9", "NC_000021"):
            with self.subTest(alias=alias_name):
                alias = self.bed("alias", [(alias_name, 10, 8, 20)])
                result = self.run_stager(self.manifest([("A", good), ("B", alias)]), build=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Contig naming mismatch for chr21", result.stderr)
                self.assert_no_results()

    def test_tabix_rejects_a_missing_bgzf_eof_warning(self):
        bed = self.bed("missing eof", [(CHROM, 10, 8, 20)])
        self.env["TABIX_MISSING_EOF"] = "1"
        result = self.run_stager(self.manifest([("A", bed)]), build=False)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Tabix reports a missing BGZF EOF marker", result.stderr)
        self.assertNotIn(str(bed), result.stderr)
        self.assert_no_results()

    def test_mock_gcs_indexed_reads_use_service_identity_and_billing_project(self):
        reducer = self.compile_reducer()
        curl = self.fake_bin / "curl"
        curl.write_text("#!/bin/sh\n"
                        "case \"$*\" in *metadata.google.internal*'Metadata-Flavor: Google'*|"
                        "*'Metadata-Flavor: Google'*metadata.google.internal*) ;; *) exit 1;; esac\n"
                        "printf '%s' '{\"access_token\":\"fixture-service-token\",\"expires_in\":3600}'\n",
                        encoding="utf-8")
        curl.chmod(0o755)
        gcloud = self.fake_bin / "gcloud"
        gcloud.write_text("#!/bin/sh\ntouch unexpected-gcloud\nexit 1\n", encoding="utf-8")
        gcloud.chmod(0o755)
        prefix = "gs://synthetic-cpg-bucket/project/sample"
        source = prefix + ".combined.bed.gz"
        local = self.bed("remote fixture", [(CHROM, 10, 8, 20)])
        manifest = self.manifest([("A", prefix)])
        result = subprocess.run([
            sys.executable, str(STAGER), "summarize", "--manifest", str(manifest),
            "--chromosome", CHROM, "--read-cutoffs", ",".join(map(str, CUTOFFS)),
            "--methylation-min-reads", "8", "--workers", "2", "--output-dir", str(self.output),
            "--billing-project", "fixture-billing",
        ], cwd=self.root, env=dict(
            self.env, PATH=os.pathsep.join((str(reducer.parent), os.environ["PATH"])),
            TABIX_REMOTE_URIS=json.dumps({source: str(local)}),
        ), capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertFalse((self.root / "unexpected-gcloud").exists())
        self.assertNotIn("fixture-service-token", result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 1)
        self.assertEqual(call["donors_by_min_reads"], [1, 1, 0, 0])
        reads = [json.loads(line) for line in self.trace.read_text().splitlines()]
        self.assertIn(["-h", source, CHROM], reads)
        self.assertTrue(all(args[1] == source for args in reads))

    def test_reducer_rejects_duplicate_or_truncated_donor_beds(self):
        repeated = self.bed("repeated", [(CHROM, 10, 8, 30), (CHROM, 10, 8, 20)])
        truncated = self.bed("truncated", [(CHROM, 10, 8, 30)])
        truncated.write_bytes(truncated.read_bytes()[:-7])
        truncated_empty = self.bed("truncated empty", [], legacy=True)
        truncated_empty.write_bytes(truncated_empty.read_bytes()[:-7])
        zero_bytes = self.root / "zero-bytes.bed.gz"
        zero_bytes.touch()
        for bed in (repeated, truncated, truncated_empty, zero_bytes):
            with self.subTest(bed=bed):
                self.output = self.root / f"out-{bed.name}"
                result = self.run_reducer([bed])
                self.assertNotEqual(result.returncode, 0)
                self.assert_no_results()

    def test_reducer_accepts_legacy_model_rows_and_empty_slices(self):
        legacy = self.bed("legacy", [(CHROM, 10, 8, 20)], legacy=True)
        empty = self.bed("legacy empty", [], legacy=True)
        named = self.bed("named", [(CHROM, 10, 12, 60)])
        result = self.run_reducer([legacy, empty, named])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 3)
        self.assertEqual(call["donors_by_min_reads"], [2, 2, 1, 0])
        self.assertEqual(call["mean_depth_all"], 20 / 3)
        self.assertEqual(call["median_depth_all"], 8)
        self.assertEqual(call["mean_methylation_pct"], 40)

    def test_reducer_rejects_headerless_count_mode_and_invalid_model_rows(self):
        prefix = f"{CHROM}\t10\t11\t20\tTotal\t8\t"
        for name, suffix in (
            ("count mode", "2\t6\t90\t15\n"),
            ("missing column", "2\t6\n"),
            ("counts disagree with coverage", "2\t7\t25\n"),
            ("invalid discretized score", "2\t6\tNaN\n"),
        ):
            with self.subTest(row=name):
                path = self.root / "legacy-invalid.bed.gz"
                with gzip.open(path, "wt", encoding="utf-8") as compressed:
                    compressed.write(prefix + suffix)
                result = self.run_reducer([path])
                self.assertNotEqual(result.returncode, 0)
                self.assert_no_results()

    def test_reducer_merges_more_than_one_batch(self):
        beds = [self.bed(f"donor {index}", [(CHROM, 10, index + 4, 50)])
                for index in range(65)]
        result = self.run_reducer(beds)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 65)
        self.assertEqual(call["donors_by_min_reads"], [65, 61, 59, 54])
        self.assertEqual(call["median_depth_all"], 36)
        self.assertEqual(call["methylation_donors"], 61)
        self.assertEqual(call["mad_methylation_pct"], 0)

    @unittest.skipUnless(shutil.which("tabix") and shutil.which("bgzip"), "real tabix and bgzip required")
    def test_real_tabix_stages_requested_chromosome(self):
        first = self.bed("indexed A", [(CHROM, 10, 8, 20), ("chr22", 10, 100, 90)], real=True)
        second = self.bed("indexed B", [("chr22", 10, 100, 90)], real=True)
        manifest = self.manifest([("A", first), ("B", second)])
        result = self.run_stager(manifest, real=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 2)
        self.assertEqual(call["chrom"], CHROM)
        self.assertEqual(call["donors_by_min_reads"], [1, 1, 0, 0])
        self.assertEqual(call["median_depth_all"], 4)

    @unittest.skipUnless(shutil.which("tabix") and shutil.which("bgzip"), "real tabix and bgzip required")
    def test_real_tabix_rejects_stale_index_with_a_nonempty_partial_slice(self):
        bed = self.bed("stale", [(CHROM, 10, 8, 20)], real=True)
        with bed.open("ab") as compressed:
            subprocess.run(["bgzip", "-c"], input=f"{CHROM}\t20\t21\t30\tTotal\t10\t3\t7\t30\n".encode(),
                           stdout=compressed, check=True)
        old_time = bed.stat().st_mtime - 60
        os.utime(f"{bed}.tbi", (old_time, old_time))

        result = self.run_stager(self.manifest([("A", bed)]), real=True)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Tabix index is older than the combined BED", result.stderr)
        self.assertNotIn(str(bed), result.stderr)
        self.assert_no_results()

    @unittest.skipUnless(shutil.which("tabix") and shutil.which("bgzip"), "real tabix and bgzip required")
    def test_real_tabix_uses_tbi_when_csi_also_exists(self):
        bed = self.bed("both indexes", [("chr22", 10, 8, 20)], real=True, index=False)
        subprocess.run(["tabix", "-C", "-p", "bed", str(bed)], check=True)
        self.bed("both indexes", [(CHROM, 10, 8, 20)], real=True)
        os.utime(f"{bed}.csi", None)

        result = self.run_stager(self.manifest([("A", bed)]), real=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 1)
        self.assertEqual(call["begin"], 10)

    @unittest.skipUnless(shutil.which("tabix") and shutil.which("bgzip"), "real tabix and bgzip required")
    def test_real_tabix_stages_headerless_model_beds(self):
        first = self.bed("legacy A", [(CHROM, 10, 8, 20), ("chr22", 10, 100, 90)], real=True, legacy=True)
        second = self.bed("legacy B", [("chr22", 10, 100, 90)], real=True, legacy=True)
        manifest = self.manifest([("A", first), ("B", second)])
        result = self.run_stager(manifest, real=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        (call,), metadata = self.results()
        self.assertEqual(metadata["donors"], 2)
        self.assertEqual(call["donors_by_min_reads"], [1, 1, 0, 0])
        self.assertEqual(call["median_depth_all"], 4)
        self.assertEqual(call["mean_methylation_pct"], 20)


if __name__ == "__main__":
    unittest.main()
