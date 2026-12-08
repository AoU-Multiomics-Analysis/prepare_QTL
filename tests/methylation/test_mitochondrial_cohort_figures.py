#!/usr/bin/env python3
"""Exercise the cohort figure summaries with known synthetic calls and manifests."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[2] / "tools" / "mitochondrial_cpg_coverage" / "analyze_cohort.py"
CALL_HEADER = ("donor_id", "run_id", "target_depth", "seed", "chrom", "begin", "end", "coverage", "mod_score")
MANIFEST_HEADER = (
    "run_id", "target_depth", "seed", "status", "combined_bed", "median_cpg_coverage",
    "himito_fraction_max_methylation",
)
CALLS = {
    "one": {
        (None, None): [(10, 40, 20), (30, 50, 40), (60, 80, 95)],
        (10, 1): [(10, 4, 41.7), (30, 8, 42)],
        (12, 1): [(10, 12, 25), (30, 17, 65)],
    },
    "two": {
        (None, None): [(10, 42, 60), (30, 46, 41), (100, 50, 20)],
        (10, 1): [(10, 8, 50), (30, 10, 35)],
        (12, 1): [(10, 11, 80), (30, 15, 15)],
    },
}
MISSING = {
    "one": {(10, 2): "complete", (12, 2): "no_eligible_reads"},
    "two": {(10, 2): "skipped_insufficient_depth", (12, 2): "skipped_insufficient_depth"},
}


def write_tsv(path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fieldnames)
        writer.writerows(rows)


def run_id(target, seed):
    return "full" if target is None else f"depth_{target}_seed_{seed}"


def write_fixture(fixtures):
    fixtures.mkdir(parents=True, exist_ok=True)
    calls = []
    manifests = []
    for donor, draws in CALLS.items():
        rows = []
        for (target, seed), sites in draws.items():
            run = run_id(target, seed)
            calls.extend((donor, run, target, seed, "chrM", begin, begin + 1, depth, score)
                         for begin, depth, score in sites)
            # The analysis consumes the manifest as metadata. It never opens its embedded BED paths.
            rows.append((run, target, seed, "complete", f"gs://test/{run}.bed.gz", target or 45, 0.2))
        for (target, seed), status in MISSING[donor].items():
            rows.append((run_id(target, seed), target, seed, status, "", "", 0.2))
        manifest = fixtures / f"{donor} run manifest.tsv"
        write_tsv(manifest, MANIFEST_HEADER, rows)
        manifests.append(str(manifest))
    write_tsv(fixtures / "calls.tsv", CALL_HEADER, calls)
    (fixtures / "sample_ids.txt").write_text("\n".join(CALLS) + "\n", encoding="utf-8")
    (fixtures / "run_manifests.txt").write_text("\n".join(manifests) + "\n", encoding="utf-8")


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class CohortFiguresTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory(prefix="cohort cpg figure ")
        self.addCleanup(scratch.cleanup)
        self.directory = Path(scratch.name)
        write_fixture(self.directory)

    def run_summary(self, use_manifests=True):
        command = [
            sys.executable, str(SCRIPT), "--calls", str(self.directory / "calls.tsv"),
            "--output-dir", str(self.directory / "results"), "--bootstrap", "40", "--min-donors", "2",
        ]
        if use_manifests:
            command.extend(("--sample-ids-file", str(self.directory / "sample_ids.txt"),
                            "--run-manifests-file", str(self.directory / "run_manifests.txt")))
        return subprocess.run(command, check=False, capture_output=True, text=True)

    def test_panel_tables_use_pooled_counts_and_strict_threshold(self):
        result = self.run_summary()
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        row = next(row for row in read_rows(output / "panel_a.tsv") if row["coverage"] == "4")
        self.assertEqual(int(row["donors"]), 2)
        self.assertEqual(float(row["retained_sites"]), 3)
        self.assertEqual(float(row["high_sites"]), 1.5)
        self.assertEqual(float(row["retention"]), 0.5)
        self.assertEqual(float(row["exceedance"]), 0.5)
        self.assertEqual(float(row["mean_high_per_donor"]), 0.75)
        self.assertEqual(int(row["raw_retained_calls"]), 4)
        self.assertGreater(float(row["retention_se"]), 0)
        exact = next(row for row in read_rows(output / "panel_b.tsv")
                     if (row["depth_kind"], row["coverage"], row["score_cutoff_pct"]) == ("Exact", "4", "41.7"))
        self.assertEqual(float(exact["sites"]), 0.5)
        self.assertEqual(float(exact["specificity"]), 1)
        circos = {int(row["begin"]): row for row in read_rows(output / "full_depth_sites.tsv")}
        self.assertEqual(float(circos[10]["mean_score_pct"]), 40)
        self.assertEqual(int(circos[10]["donors"]), 2)
        self.assertEqual(float(circos[60]["mean_score_pct"]), 95)
        self.assertEqual(int(circos[60]["donors"]), 1)

    def test_run_manifests_distinguish_unavailable_draws(self):
        result = self.run_summary()
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        rows = {(row["target_depth"], row["status"]): row for row in read_rows(output / "run_status.tsv")}
        self.assertEqual(rows["10", "complete_empty"]["draws"], "1")
        self.assertEqual(rows["10", "skipped_insufficient_depth"]["draws"], "1")
        self.assertEqual(rows["12", "no_eligible_reads"]["draws"], "1")
        coverage = {(row["cohort"], row["target_depth"]): row for row in read_rows(output / "arm_coverage.tsv")}
        self.assertEqual(coverage["available", "12"]["scored_draws"], "2")
        self.assertEqual(float(coverage["available", "12"]["median_depth_center"]), 13.75)
        self.assertEqual(float(coverage["available", "12"]["retention"]), 0.5)

    def test_calls_only_does_not_infer_zero_call_or_skipped_draws(self):
        result = self.run_summary(use_manifests=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        statuses = {row["status"] for row in read_rows(output / "run_status.tsv")}
        self.assertEqual(statuses, {"observed_calls_only"})
        first = read_rows(output / "panel_a.tsv")[0]
        self.assertEqual(float(first["retention"]), 4 / 6)
        settings = {row["setting"]: row["value"] for row in read_rows(output / "settings.tsv")}
        self.assertEqual(settings["run_status_source"], "observed_calls_only")

    def test_rejects_mixed_manifests_and_localization_failures(self):
        path = self.directory / "two run manifest.tsv"
        original = path.read_text(encoding="utf-8")
        path.write_text(original.replace("\t0.2", "\t0.3"), encoding="utf-8")
        result = self.run_summary()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mix depth bases or Himito cutoffs", result.stderr)
        self.assertFalse((self.directory / "results").exists())
        manifest_list = self.directory / "run_manifests.txt"
        manifest_list.write_text(
            manifest_list.read_text(encoding="utf-8").replace(str(path), "gs://test/unlocalized.tsv"),
            encoding="utf-8",
        )
        result = self.run_summary()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("File localization error", result.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture-dir", type=Path)
    args, unittest_args = parser.parse_known_args()
    if args.fixture_dir:
        write_fixture(args.fixture_dir.resolve())
    else:
        unittest.main(argv=[sys.argv[0], *unittest_args])
