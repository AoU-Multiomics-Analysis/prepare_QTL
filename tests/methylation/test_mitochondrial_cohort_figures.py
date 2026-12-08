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
DISCRETIZED_CALL_HEADER = (*CALL_HEADER, "discretized_mod_score")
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
DISCRETIZED_FULL_SCORES = {"one": {10: 0, 30: 25, 60: 50}, "two": {10: 10, 30: 0, 100: 30}}


def write_tsv(path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fieldnames)
        writer.writerows(rows)


def run_id(target, seed):
    return "full" if target is None else f"depth_{target}_seed_{seed}"


def write_fixture(fixtures, *, discretized=False):
    fixtures.mkdir(parents=True, exist_ok=True)
    calls = []
    manifests = []
    for donor, draws in CALLS.items():
        rows = []
        for (target, seed), sites in draws.items():
            run = run_id(target, seed)
            for begin, depth, score in sites:
                call = (donor, run, target, seed, "chrM", begin + 1000, begin + 1001, depth, score)
                if discretized:
                    discrete_score = DISCRETIZED_FULL_SCORES[donor][begin] if target is None else None
                    call += (discrete_score,)
                calls.append(call)
            # The analysis consumes the manifest as metadata. It never opens its embedded BED paths.
            rows.append((run, target, seed, "complete", f"gs://test/{run}.bed.gz", target or 45, 0.2))
        for (target, seed), status in MISSING[donor].items():
            rows.append((run_id(target, seed), target, seed, status, "", "", 0.2))
        manifest = fixtures / f"{donor} run manifest.tsv"
        write_tsv(manifest, MANIFEST_HEADER, rows)
        manifests.append(str(manifest))
    write_tsv(fixtures / "calls.tsv", DISCRETIZED_CALL_HEADER if discretized else CALL_HEADER, calls)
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

    def run_summary(self, *options, use_manifests=True, output="results"):
        command = [
            sys.executable, str(SCRIPT), "--calls", str(self.directory / "calls.tsv"),
            "--output-dir", str(self.directory / output), "--bootstrap", "40", "--min-donors", "2", *options,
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
        self.assertEqual(float(circos[1010]["mean_score_pct"]), 40)
        self.assertEqual(int(circos[1010]["donors"]), 2)
        self.assertEqual(float(circos[1010]["mean_observed_coverage"]), 41)
        self.assertEqual(float(circos[1060]["mean_score_pct"]), 95)
        self.assertEqual(int(circos[1060]["donors"]), 1)
        self.assertEqual(float(circos[1060]["mean_observed_coverage"]), 80)

    def test_full_depth_donor_means_use_inclusive_locus_support(self):
        calls = []
        for donor in range(19):
            calls.extend((
                (donor, "full", None, None, "chrM", 20, 21, 45, donor + 5),
                (donor, "full", None, None, "chrM", 1010, 1011, 45, donor + 3),
            ))
            if donor < 18:
                calls.append((donor, "full", None, None, "chrM", 1020, 1021, 45, 100))
        calls.extend((
            (19, "full", None, None, "chrM", 1030, 1031, 45, 100),
            (0, "depth_10_seed_1", 10, 1, "chrM", 1010, 1011, 8, 100),
        ))
        write_tsv(self.directory / "calls.tsv", CALL_HEADER, reversed(calls))
        result = self.run_summary(use_manifests=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        donor_means = read_rows(output / "full_depth_donor_means.tsv")
        self.assertEqual(tuple(donor_means[0]), (
            "site_set", "scored_cpgs", "mean_score_pct", "metafora_scored_cpgs", "metafora_error_pct",
        ))
        self.assertTrue(all(row["metafora_scored_cpgs"] == "0" and row["metafora_error_pct"] == ""
                            for row in donor_means))
        scores = {site_set: [(int(row["scored_cpgs"]), float(row["mean_score_pct"])) for row in donor_means
                             if row["site_set"] == site_set] for site_set in ("all", "supported")}
        self.assertEqual(scores["all"], [(2, 22)] + [(3, (108 + 2 * donor) / 3) for donor in range(18)] + [(1, 100)])
        self.assertEqual(scores["supported"], [(2, donor + 4) for donor in range(19)])
        settings = {row["setting"]: row["value"] for row in read_rows(output / "settings.tsv")}
        self.assertEqual(settings["full_depth_donor_min_support_pct"], "95")
        self.assertEqual(settings["full_depth_donor_mean_eligible_sites"], "2")

    def test_full_depth_donor_means_allow_no_eligible_sites(self):
        write_tsv(self.directory / "calls.tsv", CALL_HEADER, (
            ("one", "full", None, None, "chrM", 1010, 1011, 40, 20),
            ("two", "full", None, None, "chrM", 1020, 1021, 42, 60),
            ("one", "depth_10_seed_1", 10, 1, "chrM", 1010, 1011, 8, 30),
        ))
        result = self.run_summary(use_manifests=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        means = self.directory / "results" / "full_depth_donor_means.tsv"
        self.assertEqual(read_rows(means), [
            {"site_set": "all", "scored_cpgs": "1", "mean_score_pct": "20.0",
             "metafora_scored_cpgs": "0", "metafora_error_pct": ""},
            {"site_set": "all", "scored_cpgs": "1", "mean_score_pct": "60.0",
             "metafora_scored_cpgs": "0", "metafora_error_pct": ""},
        ])

    def test_metafora_error_uses_full_depth_discretized_scores_in_both_site_sets(self):
        write_tsv(self.directory / "calls.tsv", DISCRETIZED_CALL_HEADER, (
            ("one", "full", None, None, "chrM", 20, 21, 2, 20, 40),
            ("one", "full", None, None, "chrM", 1010, 1011, 6, 10, None),
            ("one", "full", None, None, "chrM", 1020, 1021, 4, 60, 0),
            ("one", "full", None, None, "chrM", 1030, 1031, 8, 70, 75),
            ("two", "full", None, None, "chrM", 20, 21, 4, 80, None),
            ("two", "full", None, None, "chrM", 1010, 1011, 6, 80, None),
            ("one", "depth_10_seed_1", 10, 1, "chrM", 1010, 1011, 5, 100, 99),
        ))
        result = self.run_summary(use_manifests=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        means = read_rows(output / "full_depth_donor_means.tsv")
        self.assertEqual([row["site_set"] for row in means], ["all", "all", "supported", "supported"])
        self.assertEqual([int(row["scored_cpgs"]) for row in means], [4, 2, 2, 2])
        self.assertEqual([float(row["mean_score_pct"]) for row in means], [40, 80, 15, 80])
        self.assertEqual([int(row["metafora_scored_cpgs"]) for row in means], [3, 0, 1, 0])
        self.assertAlmostEqual(float(means[0]["metafora_error_pct"]), (20 + 0 + 60) / 3)
        self.assertAlmostEqual(float(means[2]["metafora_error_pct"]), 20)
        self.assertEqual(means[1]["metafora_error_pct"], "")
        self.assertEqual(means[3]["metafora_error_pct"], "")

    def test_rejects_invalid_discretized_scores_in_downsample_calls(self):
        for invalid in ("text", "nan", "inf", -1, 101):
            with self.subTest(score=invalid):
                write_tsv(self.directory / "calls.tsv", DISCRETIZED_CALL_HEADER, (
                    ("one", "full", None, None, "chrM", 1010, 1011, 40, 20, None),
                    ("one", "depth_10_seed_1", 10, 1, "chrM", 1010, 1011, 8, 30, invalid),
                ))
                result = self.run_summary(use_manifests=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("discretized modification score must be a percent between 0 and 100", result.stderr)

    def test_pooled_specificity_averages_available_seeds_and_counts_unique_donors(self):
        result = self.run_summary("--max-coverage", "8")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {(row["depth_kind"], int(row["coverage"]), float(row["score_cutoff_pct"])): row
                for row in read_rows(self.directory / "results" / "pooled_specificity.tsv")}

        minimum = rows["Minimum", 8, 40]
        self.assertEqual(int(minimum["exceedance_donors"]), 2)
        self.assertEqual(float(minimum["sites"]), 5.5)
        self.assertEqual(float(minimum["high_sites"]), 3)
        self.assertEqual(int(minimum["raw_calls"]), 7)
        self.assertEqual(int(minimum["raw_high_calls"]), 4)
        self.assertAlmostEqual(float(minimum["specificity"]), 1 - 3 / 5.5)
        self.assertAlmostEqual(float(minimum["specificity_donor_weighted"]), 5 / 12)

        exact = rows["Exact", 8, 50]
        self.assertEqual(int(exact["raw_calls"]), 2)
        self.assertEqual(float(exact["sites"]), 1.5)
        self.assertEqual(float(exact["specificity"]), 1)
        self.assertEqual(max(coverage for _, coverage, _ in rows), 17)
        self.assertEqual(float(rows["Exact", 17, 40]["sites"]), 0.5)

    def test_donor_histograms_weight_scored_draws_and_include_full_depth(self):
        with (self.directory / "calls.tsv").open("a", encoding="utf-8") as stream:
            stream.write("one\tdepth_10_seed_3\t10\t3\tchrM\t1010\t1011\t8\t40\n")
        with (self.directory / "one run manifest.tsv").open("a", encoding="utf-8") as stream:
            stream.write("depth_10_seed_3\t10\t3\tcomplete\tgs://test/draw.bed.gz\t8\t0.2\n")
        result = self.run_summary()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = [row for row in read_rows(self.directory / "results" / "donor_score_histogram.tsv")
                if float(row["score_cutoff_pct"]) == 40]
        counts = {(row["target_depth"], int(row["bin"])): float(row["donors"]) for row in rows}
        self.assertEqual({key: value for key, value in counts.items() if key[0] == "10"},
                         {("10", 0): 0.5, ("10", 201): 1, ("10", 401): 0.5})
        self.assertEqual({key: value for key, value in counts.items() if key[0] == ""},
                         {("", 134): 1, ("", 267): 1})
        self.assertTrue(all(int(row["scored_donors"]) == 2 for row in rows))
        self.assertEqual({float(row["median_scored_cpgs"]) for row in rows if row["target_depth"] == "10"},
                         {1.75})

    def test_donor_histograms_keep_exact_quarter_percent_edges_and_uncapped_tail(self):
        calls = []
        for size, highs in ((400, 1), (401, 1), (100, 3)):
            for target, seed in ((None, None), (10, 1)):
                calls.extend((str(size), run_id(target, seed), target, seed, "chrM", 1000 + i, 1001 + i, 8,
                              41 if i < highs else 40) for i in range(size))
        write_tsv(self.directory / "calls.tsv", CALL_HEADER, calls)
        result = self.run_summary(use_manifests=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {(float(row["lower_pct"]), float(row["upper_pct"])): float(row["donors"])
                for row in read_rows(self.directory / "results" / "donor_score_histogram.tsv")
                if row["target_depth"] == "10" and float(row["score_cutoff_pct"]) == 40}
        self.assertEqual(rows, {(0, 0.25): 1, (0.25, 0.5): 1, (3, 3.25): 1})
        settings = {row["setting"]: row["value"] for row in read_rows(self.directory / "results" / "settings.tsv")}
        self.assertEqual(float(settings["histogram_bin_width_pct"]), 0.25)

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

    def test_boundary_exclusion_applies_to_the_whole_cpg_and_preserves_scores(self):
        # At a width of 500 the retained interior is [500, 16069).
        edge_sites = (499, 500, 16067, 16068)
        with (self.directory / "calls.tsv").open("a", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            for run, target, seed, depth in (("full", None, None, 50), ("depth_10_seed_1", 10, 1, 8)):
                writer.writerows(("one", run, target, seed, "chrM", begin, begin + 1, depth, 80)
                                 for begin in edge_sites)
                writer.writerow(("edge", run, target, seed, "chrM", 499, 500, depth + 10, 80))
        edge_manifest = self.directory / "edge run manifest.tsv"
        write_tsv(edge_manifest, MANIFEST_HEADER, (
            ("full", "", "", "complete", "gs://test/full.bed.gz", 50, 0.2),
            ("depth_10_seed_1", 10, 1, "complete", "gs://test/draw.bed.gz", 8, 0.2),
        ))
        for name, entry in (("sample_ids.txt", "edge"), ("run_manifests.txt", str(edge_manifest))):
            with (self.directory / name).open("a", encoding="utf-8") as stream:
                stream.write(entry + "\n")

        result = self.run_summary()
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.directory / "results"
        circos = {int(row["begin"]): row for row in read_rows(output / "full_depth_sites.tsv")}
        self.assertEqual([circos[begin]["excluded_boundary"] for begin in edge_sites],
                         ["true", "false", "false", "true"])
        self.assertEqual(float(circos[499]["mean_score_pct"]), 80)
        self.assertEqual(int(circos[499]["donors"]), 2)
        self.assertEqual(float(circos[499]["mean_observed_coverage"]), 55)
        tradeoff = read_rows(output / "panel_a.tsv")[0]
        self.assertEqual(int(tradeoff["donors"]), 2)
        self.assertEqual(float(tradeoff["full_depth_sites"]), 8)
        self.assertEqual(float(tradeoff["retained_sites"]), 4)
        self.assertEqual(float(tradeoff["high_sites"]), 2.5)
        specificity = next(row for row in read_rows(output / "panel_b.tsv")
                           if (row["depth_kind"], row["coverage"], row["score_cutoff_pct"])
                           == ("Minimum", "4", "41.7"))
        self.assertEqual(float(specificity["sites"]), 4)
        self.assertEqual(float(specificity["specificity"]), 1 - 2.5 / 4)
        pooled = next(row for row in read_rows(output / "pooled_specificity.tsv")
                      if (row["depth_kind"], row["coverage"], row["score_cutoff_pct"]) == ("Exact", "8", "40.0"))
        self.assertEqual(int(pooled["raw_calls"]), 4)
        self.assertEqual(float(pooled["sites"]), 2.5)
        histogram = read_rows(output / "donor_score_histogram.tsv")
        self.assertTrue(all(int(row["scored_donors"]) == 2 for row in histogram))
        achieved = next(row for row in read_rows(output / "arm_coverage.tsv")
                        if (row["cohort"], row["target_depth"]) == ("available", "10"))
        self.assertEqual(float(achieved["retained_sites"]), 4)
        self.assertEqual(int(achieved["reference_donors"]), 3)
        status = next(row for row in read_rows(output / "run_status.tsv")
                      if (row["target_depth"], row["status"]) == ("10", "complete"))
        self.assertEqual(int(status["draws"]), 3)
        self.assertEqual(int(status["calls"]), 9)
        self.assertEqual(int(status["calls_after_boundary_exclusion"]), 6)
        settings = {row["setting"]: row["value"] for row in read_rows(output / "settings.tsv")}
        self.assertEqual(settings["boundary_exclude_bp"], "500")
        self.assertEqual(settings["boundary_excluded_sites"], "2")
        self.assertEqual(settings["boundary_excluded_full_depth_calls"], "3")
        self.assertEqual(settings["boundary_excluded_downsample_calls"], "3")
        self.assertEqual(settings["boundary_excluded_donors"], "1")

        unmasked = self.run_summary("--boundary-exclude-bp", "0", output="unmasked")
        self.assertEqual(unmasked.returncode, 0, unmasked.stderr)
        row = read_rows(self.directory / "unmasked" / "panel_a.tsv")[0]
        self.assertEqual(int(row["donors"]), 3)
        self.assertEqual(float(row["full_depth_sites"]), 11)
        self.assertEqual(float(row["retained_sites"]), 6)
        self.assertEqual(float(row["high_sites"]), 4.5)

    def test_rejects_invalid_boundary_windows_and_all_empty_panels(self):
        for width, expected_error in ((-1, "leave an interior"), (8285, "leave an interior"),
                                      (1200, "removes every full-depth CpG")):
            with self.subTest(width=width):
                result = self.run_summary("--boundary-exclude-bp", str(width))
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected_error, result.stderr)
                self.assertFalse((self.directory / "results").exists())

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
    parser.add_argument("--with-discretized-scores", action="store_true")
    args, unittest_args = parser.parse_known_args()
    if args.fixture_dir:
        write_fixture(args.fixture_dir.resolve(), discretized=args.with_discretized_scores)
    else:
        unittest.main(argv=[sys.argv[0], *unittest_args])
