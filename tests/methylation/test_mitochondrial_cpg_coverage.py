#!/usr/bin/env python3
"""Make and verify deterministic synthetic CpG coverage inputs."""

import argparse
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


MODULE = Path(__file__).resolve().parents[2] / "tools" / "mitochondrial_cpg_coverage"
HEADER = "#chrom\tbegin\tend\tmod_score\ttype\tcov\n"
HEADER_WITH_DISCRETIZED = "#chrom\tbegin\tend\tdiscretized_mod_score\tmod_score\ttype\tcov\n"
BED_ROWS = {
    "one_full": [(10, 99, 40), (20, 2, 40), (30, 2, 40), (40, 2, 40)],
    "two_full": [(10, 99, 40), (20, 3, 40), (30, 3, 40), (40, 3, 40), (50, 3, 40)],
    "one_8_1": [(10, 100, 8), (20, 15, 8), (30, 8, 10)],
    "one_8_2": [(20, 17, 8), (30, 12, 10), (40, 25, 5)],
    "two_8_1": [(20, 3, 8), (30, 13, 9), (40, 1, 10)],
    "one_15_1": [(20, 7, 13), (30, 4, 15), (40, 3, 16)],
    "two_15_1": [(20, 4, 12), (30, 5, 14), (40, 4, 15), (50, 7, 17)],
    "two_30_1": [(20, 3, 25), (30, 4, 26), (40, 3, 27), (50, 3, 28)],
}
RUNS = {
    "one": [
        ("full", "", "", "complete", "one_full"),
        ("depth_8_seed_1", 8, 1, "complete", "one_8_1"),
        ("depth_8_seed_2", 8, 2, "complete", "one_8_2"),
        ("depth_15_seed_1", 15, 1, "complete", "one_15_1"),
        ("depth_30_seed_1", 30, 1, "skipped_insufficient_depth", ""),
    ],
    "two": [
        ("full", "", "", "complete", "two_full"),
        ("depth_8_seed_1", 8, 1, "complete", "two_8_1"),
        ("depth_8_seed_2", 8, 2, "no_eligible_reads", ""),
        ("depth_15_seed_1", 15, 1, "complete", "two_15_1"),
        ("depth_30_seed_1", 30, 1, "complete", "two_30_1"),
    ],
}


def write_fixture(directory):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "numt.bed").write_text("chrM\t11\t12\n", encoding="utf-8")
    for name, rows in BED_ROWS.items():
        with gzip.open(directory / f"{name}.combined.bed.gz", "wt", encoding="utf-8") as bed:
            bed.write("##pb-cpg-tools-version=3.0.0\n##pileup-mode=model\n##modsites-mode=denovo\n")
            bed.write("##min-coverage=4\n##min-mapq=1\n##basemod-source=synthetic\n")
            if name == "one_full":
                bed.write(HEADER_WITH_DISCRETIZED)
                for begin, score, coverage in rows:
                    bed.write(f"chrM\t{begin}\t{begin + 1}\t2.50\t{score}\tTotal\t{coverage}\n")
            else:
                bed.write(HEADER)
                for begin, score, coverage in rows:
                    bed.write(f"chrM\t{begin}\t{begin + 1}\t{score}\tTotal\t{coverage}\n")

    with (directory / "runs.tsv").open("w", newline="", encoding="utf-8") as stream:
        manifest = csv.writer(stream, delimiter="\t", lineterminator="\n")
        manifest.writerow(("donor_id", "run_id", "target_depth", "seed", "status", "bed"))
        for donor, rows in RUNS.items():
            for run_id, target, seed, status, name in rows:
                manifest.writerow((donor, run_id, target, seed, status, f"{name}.combined.bed.gz" if name else ""))
    for donor in RUNS:
        write_workflow_manifest(directory, donor)


def write_workflow_manifest(directory, donor, *depth_fields, himito_cutoffs=None):
    with (directory / f"{donor}_workflow.tsv").open("w", newline="", encoding="utf-8") as stream:
        manifest = csv.writer(stream, delimiter="\t", lineterminator="\n")
        extra_fields = list(depth_fields)
        if himito_cutoffs is not None:
            extra_fields.append("himito_fraction_max_methylation")
        manifest.writerow(("run_id", "target_depth", "seed", "status", "combined_bed", *extra_fields))
        for index, (run_id, target, seed, status, name) in enumerate(RUNS[donor]):
            extra_values = [target or 40] * len(depth_fields)
            if himito_cutoffs is not None:
                extra_values.append(himito_cutoffs[index])
            bed = f"{name}.combined.bed.gz" if name else ""
            manifest.writerow((run_id, target, seed, status, bed, *extra_values))


def run_workflow_analysis(directory, output, *options):
    return subprocess.run([
        sys.executable, str(MODULE / "run.py"), "--workflow-run", "one", str(directory / "one_workflow.tsv"),
        "--workflow-run", "two", str(directory / "two_workflow.tsv"), "--numt-mask", str(directory / "numt.bed"),
        "--output-dir", str(output), "--synthetic", *options,
    ], capture_output=True, text=True)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class CalibrationTest(unittest.TestCase):
    def test_rejects_reused_wrong_contig_or_incompatible_calls(self):
        for failure, expected in (("reuse", "reuses a completed BED"),
                                  ("contig", "unexpected contig"),
                                  ("caller", "caller settings differ"),
                                  ("score", "discretized_mod_score must be between 0 and 100"),
                                  ("mask", "contig length")):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory() as scratch:
                directory = Path(scratch)
                write_fixture(directory)
                manifest = directory / "runs.tsv"
                mask = directory / "numt.bed"
                bed = directory / "two_8_1.combined.bed.gz"
                if failure == "reuse":
                    manifest.write_text(manifest.read_text().replace("two_8_1.combined", "one_8_1.combined"))
                if failure == "contig" or failure == "caller":
                    with gzip.open(bed, "rt", encoding="utf-8") as source:
                        content = source.read()
                    content = content.replace("chrM\t", "chr1\t") if failure == "contig" else content.replace("##min-mapq=1", "##min-mapq=20")
                    with gzip.open(bed, "wt", encoding="utf-8") as target:
                        target.write(content)
                if failure == "score":
                    bed = directory / "one_full.combined.bed.gz"
                    with gzip.open(bed, "rt", encoding="utf-8") as source:
                        content = source.read().replace("\t2.50\t", "\t101\t")
                    with gzip.open(bed, "wt", encoding="utf-8") as target:
                        target.write(content)
                if failure == "mask":
                    mask.write_text("chrM\t17000\t17001\n", encoding="utf-8")
                output = directory / "output"
                result = subprocess.run([
                    sys.executable, str(MODULE / "run.py"), "--manifest", str(manifest),
                    "--numt-mask", str(mask), "--output-dir", str(output), "--synthetic",
                ], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertFalse(output.exists())

    def test_records_a_himito_cutoff_from_workflow_manifests(self):
        with tempfile.TemporaryDirectory() as scratch:
            directory = Path(scratch)
            write_fixture(directory)
            for donor, cutoff in (("one", "1"), ("two", "1.0")):
                write_workflow_manifest(directory, donor, "median_cpg_coverage",
                                        himito_cutoffs=[cutoff] * len(RUNS[donor]))
            output = directory / "output"
            result = run_workflow_analysis(directory, output, "--read-filter", "descriptive-label")
            self.assertEqual(result.returncode, 0, result.stderr)
            settings = {row["setting"]: row["value"] for row in rows(output / "settings.tsv")}
            self.assertEqual(settings["himito_fraction_max_methylation"], "1.0")
            self.assertEqual(settings["upstream_read_filter"], "descriptive-label")

    def test_rejects_workflow_manifests_with_incompatible_himito_cutoffs(self):
        first_cutoffs = ["1"] * len(RUNS["one"])
        second_cutoffs = ["1.0"] * len(RUNS["two"])
        for scenario, first, second, expected in (
            ("mixed", first_cutoffs, ["0.2"] * len(RUNS["two"]), "Mixed WDL run manifest Himito cutoffs"),
            ("unknown", first_cutoffs, None, "Mixed WDL run manifest Himito cutoffs"),
            ("within manifest", [*first_cutoffs[:-1], "0.2"], second_cutoffs, "changes Himito cutoff"),
            ("invalid", [*first_cutoffs[:-1], "NaN"], second_cutoffs, "Himito cutoff must be between 0 and 1"),
        ):
            with self.subTest(scenario=scenario), tempfile.TemporaryDirectory() as scratch:
                directory = Path(scratch)
                write_fixture(directory)
                write_workflow_manifest(directory, "one", "median_cpg_coverage", himito_cutoffs=first)
                write_workflow_manifest(directory, "two", "median_cpg_coverage", himito_cutoffs=second)
                output = directory / "output"
                result = run_workflow_analysis(directory, output)
                self.assertNotEqual(result.returncode, 0, result.stderr)
                self.assertIn(expected, result.stderr)
                self.assertFalse(output.exists())

    def test_known_tail_and_retention_with_the_workflow_manifest_adapter(self):
        with tempfile.TemporaryDirectory() as scratch:
            directory = Path(scratch)
            write_fixture(directory)
            # A de novo draw can emit a CpG outside the full-depth panel.
            with gzip.open(directory / "one_8_1.combined.bed.gz", "at", encoding="utf-8") as bed:
                bed.write("chrM\t60\t61\t99\tTotal\t8\n")
            output = directory / "output"
            result = run_workflow_analysis(directory, output)
            self.assertEqual(result.returncode, 0, result.stderr)
            with gzip.open(output / "cpg_calls.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
                calls = list(csv.DictReader(stream, delimiter="\t"))
            keyed_calls = {(row["donor_id"], row["run_id"], row["begin"]): row for row in calls}
            self.assertEqual(len(calls), 26)
            self.assertEqual(len(keyed_calls), len(calls))
            self.assertTrue({"10", "60"}.isdisjoint(row["begin"] for row in calls))
            self.assertTrue({("one", "depth_30_seed_1"), ("two", "depth_8_seed_2")}.isdisjoint(
                (row["donor_id"], row["run_id"]) for row in calls
            ))
            self.assertEqual(keyed_calls[("one", "depth_8_seed_1", "30")], {
                "donor_id": "one", "run_id": "depth_8_seed_1", "target_depth": "8", "seed": "1",
                "chrom": "chrM", "begin": "30", "end": "31", "coverage": "10", "mod_score": "8.0",
                "discretized_mod_score": "",
            })
            full = keyed_calls[("one", "full", "30")]
            self.assertEqual((full["target_depth"], full["seed"], full["coverage"]), ("", "", "40"))
            self.assertEqual((full["mod_score"], full["discretized_mod_score"]), ("2.0", "2.50"))
            (summary,) = [row for row in rows(output / "tail.tsv") if int(row["coverage"]) == 8]
            self.assertEqual(float(summary["p95"]), 17)
            self.assertEqual(float(summary["p99"]), 17)
            self.assertEqual(int(summary["observations"]), 3)
            (exceedance,) = [row for row in rows(output / "exceedance.tsv")
                             if int(row["coverage"]) == 8 and float(row["score_threshold"]) == 10]
            self.assertAlmostEqual(float(exceedance["rate"]), 0.5)
            (retention,) = [row for row in rows(output / "retention.tsv")
                            if row["target_depth"] == "8" and int(row["cutoff"]) == 10]
            self.assertEqual(int(retention["eligible_sites"]), 14)
            self.assertAlmostEqual(float(retention["retention"]), 11 / 48)
            (skipped_arm,) = [row for row in rows(output / "retention.tsv")
                              if row["target_depth"] == "30" and int(row["cutoff"]) == 10]
            self.assertEqual(int(skipped_arm["donors"]), 1)
            self.assertAlmostEqual(float(skipped_arm["retention"]), 1)
            self.assertTrue((output / "coverage_calibration.pdf").stat().st_size > 0)

    def test_accepts_workflow_manifests_with_the_same_marked_depth_basis(self):
        for depth_field in ("mean_aligned_depth", "median_cpg_coverage"):
            with self.subTest(depth_field=depth_field), tempfile.TemporaryDirectory() as scratch:
                directory = Path(scratch)
                write_fixture(directory)
                for donor in RUNS:
                    write_workflow_manifest(directory, donor, depth_field)
                output = directory / "output"
                result = run_workflow_analysis(directory, output)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue((output / "retention.tsv").is_file())

    def test_rejects_workflow_manifests_with_incompatible_depth_bases(self):
        mean_depth = ("mean_aligned_depth",)
        median_depth = ("median_cpg_coverage",)
        for first, second, expected in (
            (mean_depth, median_depth, "Mixed WDL run manifest depth bases"),
            (mean_depth, (), "Mixed WDL run manifest depth bases"),
            ((), median_depth, "Mixed WDL run manifest depth bases"),
            (mean_depth + median_depth, mean_depth, "contains both depth basis columns"),
        ):
            with self.subTest(first=first, second=second), tempfile.TemporaryDirectory() as scratch:
                directory = Path(scratch)
                write_fixture(directory)
                write_workflow_manifest(directory, "one", *first)
                write_workflow_manifest(directory, "two", *second)
                output = directory / "output"
                result = run_workflow_analysis(directory, output)
                self.assertNotEqual(result.returncode, 0, result.stderr)
                self.assertIn(expected, result.stderr)
                self.assertFalse(output.exists())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-dir", type=Path)
    args = parser.parse_args()
    if args.fixture_dir:
        write_fixture(args.fixture_dir)
    else:
        unittest.main(argv=[sys.argv[0]])
