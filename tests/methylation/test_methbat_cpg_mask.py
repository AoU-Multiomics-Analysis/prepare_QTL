"""Numeric checks for the MethBat cohort CpG masks."""

import gzip
import os
from pathlib import Path
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[2]
CHROMOSOME = "chr21"
HEADER = (
    "##pileup-mode=model\n"
    "#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count"
    "\tdiscretized_mod_score\n"
)


class CohortCpgMaskTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        installed = shutil.which("methbat_cpg_mask")
        if installed:
            cls.helper = installed
            return
        scratch = TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.helper = str(Path(scratch.name) / "methbat_cpg_mask")
        compiler = shlex.split(os.environ.get("CXX", "c++"))
        subprocess.run([
            *compiler, "-std=c++17", "-O2", "-pthread",
            str(ROOT / "tools/methbat/methbat_cpg_mask.cpp"), "-lz", "-o", cls.helper,
        ], check=True)

    def setUp(self):
        scratch = TemporaryDirectory(prefix="methbat mask ")
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name)
        self.mask = self.scratch / "cohort mask.bed"

    def bed(self, name, sites, *, track="Total", compressed=False):
        path = self.scratch / (name + (".bed.gz" if compressed else ".bed"))
        entries = []
        for position, depth in sites:
            modified = depth // 3
            entries.append(
                f"{CHROMOSOME}\t{position}\t{position + 1}\t31.7\t{track}\t"
                f"{depth}\t{modified}\t{depth - modified}\t33.3\n"
            )
        if compressed:
            with gzip.open(path, "wt", encoding="utf-8") as handle:
                handle.write(HEADER + "".join(entries))
        else:
            path.write_text(HEADER + "".join(entries), encoding="utf-8")
        return path, entries

    def select(self, donors, threshold=None, *, check=True, threads=None, bitmap=None,
               shared=None, shared_depth=None, shared_percent=None, presence=None):
        listing = self.scratch / "combined inputs.txt"
        listing.write_text("".join(f"{path}\n" for path in donors), encoding="utf-8")
        command = [
            self.helper, "select", "--chromosome", CHROMOSOME,
            "--combined-list", str(listing),
        ]
        if threshold is not None:
            command.extend(["--min-median-depth", str(threshold), "--output", str(self.mask)])
        if threads is not None:
            command.extend(["--threads", str(threads)])
        if bitmap is not None:
            command.extend(["--bitmap-output", str(bitmap)])
        if shared is not None:
            command.extend(["--shared-output", str(shared)])
        if shared_depth is not None:
            command.extend(["--shared-min-depth", str(shared_depth)])
        if shared_percent is not None:
            command.extend(["--shared-min-donor-percent", str(shared_percent)])
        if presence is not None:
            command.extend(["--segmentation-presence-output", str(presence)])
        return subprocess.run(command, check=check, text=True, capture_output=True)

    def filter(self, path, *, check=True, bitmap=None, text=True):
        mask_arg = ["--mask", str(self.mask)] if bitmap is None else ["--bitmap-mask", str(bitmap)]
        return subprocess.run([
            self.helper, "filter", "--chromosome", CHROMOSOME,
            *mask_arg, "--bed", str(path),
        ], check=check, text=text, capture_output=True)

    def assert_sites(self, expected):
        lines = self.mask.read_text(encoding="utf-8").splitlines()
        self.assertEqual(lines[:2], [f"#chromosome={CHROMOSOME}", "#chrom\tstart\tend"])
        actual = [
            tuple(line.split("\t")) for line in lines[2:]
        ]
        self.assertEqual(actual, [(CHROMOSOME, str(pos), str(pos + 1)) for pos in expected])

    def test_even_cohort_uses_both_middle_depths_and_absent_donors(self):
        first, _ = self.bed("donor A", [(20, 2), (30, 3), (40, 0)])
        second, _ = self.bed(
            "donor B", [(10, 8), (20, 8), (30, 8), (40, 12)], compressed=True,
        )
        # The four cohort medians are 4, 5, 5.5 and 6. A missing donor counts as 0.
        self.select([second, first], 5)
        self.assert_sites([20, 30, 40])
        self.select([first, second], 6)
        self.assert_sites([40])

    def test_odd_cohort_includes_candidates_from_every_donor(self):
        first, _ = self.bed("donor A", [(30, 90), (40, 5)])
        second, _ = self.bed("donor B", [(10, 5), (30, 4), (40, 5)])
        third, _ = self.bed("donor C", [(10, 9), (20, 99)], compressed=True)
        # The cohort medians are 5, 0, 4 and 5.
        self.select([first, second, third], 5)
        self.assert_sites([10, 40])
        self.select([first, second, third], 6)
        self.assert_sites([])
        self.assertEqual(self.filter(first).stdout, HEADER)

    def test_header_only_donor_still_counts_in_the_cohort(self):
        calls, _ = self.bed("observed", [(10, 9), (20, 10)])
        empty, _ = self.bed("header only", [], compressed=True)
        self.select([calls, empty], 5)
        self.assert_sites([20])
        self.assertEqual(self.filter(empty).stdout, HEADER)

    def test_shared_counts_round_up_and_respect_optional_median_depth(self):
        donors = []
        shared = self.scratch / "shared mask.bed"
        for donor in range(21):
            sites = [(10, 8)] if donor < 20 else []
            if donor < 19:
                sites.append((20, 7))
            sites.append((30, 4))
            path, _ = self.bed(f"donor {donor}", sites, compressed=donor % 2 == 0)
            donors.append(path)
        metadata = [
            f"#chromosome={CHROMOSOME}",
            "#shared_min_depth=4",
            "#shared_min_donor_percent=95",
            "#shared_donor_count=21",
        ]
        header = "#chrom\tstart\tend"
        def site(pos):
            return f"{CHROMOSOME}\t{pos}\t{pos + 1}"

        self.select(donors, shared=shared, threads=3)
        self.assertFalse(self.mask.exists())
        self.assertEqual(shared.read_text().splitlines(), [*metadata, header, site(10), site(30)])

        self.select(donors, 5, shared=shared, threads=2)
        self.assert_sites([10, 20])
        self.assertEqual(shared.read_text().splitlines(), [
            *metadata, "#cohort_min_median_depth=5", header, site(10),
        ])

        self.select(donors, shared=shared, shared_depth=5, shared_percent=90)
        self.assertEqual(
            [line for line in shared.read_text().splitlines() if not line.startswith("#")],
            [site(10), site(20)],
        )
        self.assertNotEqual(self.select(donors, shared=shared, shared_percent=101, check=False).returncode, 0)

    def test_segmentation_presence_uses_cohort_size_and_optional_median_mask(self):
        presence = self.scratch / "segmentation presence.bed"
        shared = self.scratch / "shared mask.bed"
        donors = []
        for donor in range(11):
            sites = []
            if donor < 10:
                sites.append((10, 5))
            if donor < 9:
                sites.append((20, 8))
            sites.extend([(30, 1), (40, 8), (50, 8 if donor < 9 else 0)])
            path, _ = self.bed(f"donor {donor}", sites, compressed=donor % 2 == 0)
            donors.append(path)
        metadata = [
            f"#chromosome={CHROMOSOME}", "#min_sample_percent=90", "#donor_count=11",
        ]
        header = "#chrom\tstart\tend"
        def site(pos):
            return f"{CHROMOSOME}\t{pos}\t{pos + 1}"

        self.select(donors, presence=presence, threads=3)
        self.assertEqual(presence.read_text().splitlines(), [
            *metadata, header, site(10), site(30), site(40),
        ])
        self.assertFalse(self.mask.exists())
        self.assertFalse(shared.exists())

        self.select(donors, 5, presence=presence, shared=shared, threads=2)
        self.assert_sites([10, 20, 40, 50])
        self.assertEqual(presence.read_text().splitlines(), [
            *metadata, "#cohort_min_median_depth=5", header, site(10), site(40),
        ])
        self.assertEqual(
            [line for line in shared.read_text().splitlines() if not line.startswith("#")],
            [site(40)],
        )
        self.assertNotEqual(
            self.select(donors, shared=presence, presence=presence, check=False).returncode,
            0,
        )

        empty, _ = self.bed("header only", [], compressed=True)
        self.select([*donors, empty], presence=presence)
        self.assertEqual(presence.read_text().splitlines(), [
            *metadata[:2], "#donor_count=12", header, site(30), site(40),
        ])

    def test_one_coordinate_mask_filters_combined_and_both_haplotypes(self):
        donor_a, _ = self.bed("mask donor A", [(10, 9), (20, 2), (30, 10)])
        donor_b, _ = self.bed("mask donor B", [(10, 2), (20, 3), (30, 10)])
        self.select([donor_a, donor_b], 5)
        self.assert_sites([10, 30])
        for track, sites, keep in (
            ("Total", [(10, 7), (20, 8), (30, 9)], (0, 2)),
            ("hap1", [(10, 2), (20, 3), (40, 9)], (0,)),
            ("hap2", [(20, 9), (30, 2)], (1,)),
        ):
            with self.subTest(track=track):
                path, entries = self.bed(track, sites, track=track, compressed=True)
                self.assertEqual(self.filter(path).stdout, HEADER + "".join(entries[i] for i in keep))

    def test_threaded_bitmap_matches_text_for_even_and_odd_cohorts(self):
        first, _ = self.bed("donor A", [(10, 2), (20, 2), (30, 8)])
        second, _ = self.bed("donor B", [(10, 8), (20, 3), (40, 11)], compressed=True)
        third, _ = self.bed("donor C", [(10, 4), (20, 9), (30, 6)])
        haplotype, entries = self.bed(
            "haplotype", [(10, 50), (20, 40), (30, 2), (40, 1)], track="hap1", compressed=True,
        )
        bitmap = self.scratch / "cohort mask.bitmap"
        for donors, expected_sites, expected_rows in (
            ([first, second], [10, 40], [entries[0], entries[3]]),
            ([first, second, third], [30], [entries[2]]),
        ):
            with self.subTest(donor_count=len(donors)):
                self.select(donors, 5)
                serial_mask = self.mask.read_bytes()
                self.select(donors, 5, threads=2, bitmap=bitmap)
                self.assert_sites(expected_sites)
                self.assertEqual(self.mask.read_bytes(), serial_mask)
                text_rows = self.filter(haplotype, text=False).stdout
                bitmap_rows = self.filter(haplotype, bitmap=bitmap, text=False).stdout
                self.assertEqual(bitmap_rows, text_rows)
                self.assertEqual(bitmap_rows, (HEADER + "".join(expected_rows)).encode("utf-8"))

    def test_invalid_donor_and_mask_coordinates_fail(self):
        duplicate, _ = self.bed("duplicate donor sites", [(10, 5), (10, 7)])
        self.assertNotEqual(self.select([duplicate], 5, check=False).returncode, 0)

        valid, _ = self.bed("valid donor sites", [(10, 5), (20, 7)])
        self.mask.write_text(f"{CHROMOSOME}\t10\t11\n{CHROMOSOME}\t10\t11\n", encoding="utf-8")
        self.assertNotEqual(self.filter(valid, check=False).returncode, 0)


if __name__ == "__main__":
    unittest.main()
