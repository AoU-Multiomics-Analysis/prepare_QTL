"""Test the native shared-CpG methylation estimates and coverage gate."""

import csv
import gzip
import io
import os
from pathlib import Path
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[2]
BED_HEADER = "#chrom\tbegin\tend\tcov\test_mod_count\test_unmod_count\n"


class SharedCpgProfileTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.profiler = shutil.which("methbat_weighted_profile")
        if cls.profiler:
            return
        scratch = TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.profiler = str(Path(scratch.name) / "methbat_weighted_profile")
        compiler = shlex.split(os.environ.get("CXX", "c++"))
        subprocess.run([
            *compiler, "-std=c++17", "-O2",
            str(ROOT / "tools/methbat/methbat_weighted_profile.cpp"), "-lz", "-o", cls.profiler,
        ], check=True)

    def setUp(self):
        scratch = TemporaryDirectory(prefix="methbat shared CpG profile ")
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name)
        self.regions = self.scratch / "fitted regions.tsv"
        self.regions.write_text(
            "chrom\tstart\tend\tregion_id\n"
            "chr21\t10\t20\tfirst\nchr21\t20\t30\tsecond\nchr21\t30\t40\tthird\n"
            "chr21\t40\t50\tfourth\n", encoding="utf-8",
        )
        self.counts = self.scratch / "shared CpG counts.tsv.gz"
        self.write_counts("first\t5\nsecond\t3\nthird\t0\nfourth\t2\n")
        self.combined = self.bed("combined", [
            (10, 4, 0), (12, 0, 20), (14, 2, 2), (16, 2, 6), (19, 3, 0),
            (20, 3, 1), (22, 12, 0), (40, 2, 1),
        ])
        self.hap1 = self.bed("hap1", [(11, 4, 0), (21, 3, 1), (41, 1, 3)])
        self.hap2 = self.bed("hap2", [(11, 0, 4), (21, 1, 3), (41, 3, 1)])

    def write_counts(self, rows):
        with gzip.open(self.counts, "wt", encoding="utf-8") as output:
            output.write("region_id\tn_shared_cpgs\n" + rows)

    def bed(self, track, sites):
        path = self.scratch / f"{track}.bed.gz"
        with gzip.open(path, "wt", encoding="utf-8") as output:
            output.write(BED_HEADER)
            for position, methylated, unmethylated in sites:
                output.write(
                    f"chr21\t{position}\t{position + 1}\t{methylated + unmethylated}\t"
                    f"{methylated}\t{unmethylated}\n"
                )
        return path

    def profile(self, *options, shared=True):
        if shared:
            options = ("--shared-cpg-counts", self.counts, *options)
        return subprocess.run([
            self.profiler, "--regions", self.regions, "--combined", self.combined,
            "--hap1", self.hap1, "--hap2", self.hap2, "--min-combined-depth", "4",
            "--min-haplotype-depth", "4", "--min-cpgs", "1", *options,
        ], check=False, text=True, capture_output=True)

    def rows(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        return {row["region_id"]: row for row in csv.DictReader(io.StringIO(result.stdout), delimiter="\t")}

    def test_four_of_five_shared_cpgs_use_raw_equal_weights(self):
        first = self.rows(self.profile())["first"]
        self.assertEqual(first["n_combined_cpgs"], "4")
        self.assertEqual(first["n_shared_cpgs"], "5")
        self.assertEqual(first["combined_methylated_reads"], "8")
        self.assertEqual(first["combined_unmethylated_reads"], "28")
        self.assertEqual(first["combined_median_depth"], "6")
        self.assertAlmostEqual(float(first["combined_weighted_raw_pp"]), 22.22222222222222)
        self.assertAlmostEqual(float(first["combined_equal_raw_pp"]), 43.75)
        self.assertNotIn("combined_equal_pp", first)

    def test_shared_null_is_invariant_to_depth(self):
        for depth in (4, 100):
            with self.subTest(depth=depth):
                self.combined = self.bed("combined", [(pos, 0, depth) for pos in range(10, 15)])
                row = self.rows(self.profile())["first"]
                self.assertEqual(float(row["combined_equal_raw_pp"]), 0)
                self.assertEqual(float(row["combined_weighted_raw_pp"]), 0)
                self.assertNotIn("combined_weighted_pp", row)

    def test_below_threshold_or_no_shared_cpgs_yields_missing_combined_methylation(self):
        rows = self.rows(self.profile())
        for region, n_shared, n_observed in (("second", "3", "2"), ("third", "0", "0"), ("fourth", "2", "0")):
            with self.subTest(region=region):
                row = rows[region]
                self.assertEqual(row["n_combined_cpgs"], n_observed)
                self.assertEqual(row["n_shared_cpgs"], n_shared)
                self.assertEqual(row["combined_equal_raw_pp"], "NA")
                self.assertEqual(row["combined_weighted_raw_pp"], "NA")

    def test_configured_threshold_changes_which_regions_are_quantified(self):
        lower = self.rows(self.profile("--min-covered-cpg-percent", "66"))
        self.assertAlmostEqual(float(lower["second"]["combined_equal_raw_pp"]), 87.5)
        stricter = self.rows(self.profile("--min-covered-cpg-percent", "100"))
        self.assertEqual(stricter["first"]["combined_equal_raw_pp"], "NA")
        invalid = self.profile("--min-covered-cpg-percent", "101")
        self.assertNotEqual(invalid.returncode, 0)
        self.assertIn("between 1 and 100", invalid.stderr)

    def test_asm_does_not_depend_on_combined_shared_cpg_support(self):
        default = self.rows(self.profile())["second"]
        legacy = self.rows(self.profile(shared=False))["second"]
        self.assertEqual(default["combined_equal_raw_pp"], "NA")
        self.assertNotIn("combined_equal_raw_pp", legacy)
        self.assertEqual(default["n_asm_cpgs"], "1")
        self.assertEqual(float(default["asm_delta_pp"]), -50)
        for field, value in legacy.items():
            if "asm" in field or field.startswith("hap"):
                self.assertEqual(value, default[field])

    def test_shared_profile_asm_matches_haplotype_fractions_at_unequal_depths(self):
        self.hap1 = self.bed("hap1", [(11, 20, 0), (13, 0, 4)])
        self.hap2 = self.bed("hap2", [(11, 4, 0), (13, 0, 20)])
        first = self.rows(self.profile())["first"]
        self.assertEqual(first["n_asm_cpgs"], "2")
        self.assertEqual(float(first["asm_delta_pp"]), 0)
        self.assertEqual(float(first["asm_abs_delta_pp"]), 0)

    def test_malformed_count_inputs_fail_instead_of_using_a_wrong_denominator(self):
        for rows, message in (
            ("second\t5\n", "expected region first"),
            ("first\t5\n", "missing a count for region second"),
            ("first\t3\n", "qualifying CpG count exceeds the shared CpG count"),
            ("first\t11\n", "shared CpG count exceeds the region length"),
            ("first\t5\nsecond\t3\nthird\t0\nfourth\t2\nextra\t0\n", "extra rows"),
        ):
            with self.subTest(rows=rows):
                self.write_counts(rows)
                result = self.profile()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)


if __name__ == "__main__":
    unittest.main()
