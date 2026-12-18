"""Exercise the Step 3 archive adapter without R or a container."""
import contextlib
import gzip
import io
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[2] / "tools/torino"
sys.path.insert(0, str(SCRIPTS))
import factorize

INDEX = ("gene_id\tgene_name\tchromosome\tstrand\tgene_start0\tgene_end0\t"
         "window_start0\twindow_end0\tn_positions\tn_samples\tmatrix\n")
STATS = ("gene_id\tstatus\texon_basis\tmasked_bases\treference_bases\t"
         "overlap_bases\tn_eligible\ttotal_counts\tfiltered_counts\n")
GENES = ("G1.2", "G2", "Z-Y")
ROWS = b"Sample_ID,chr1:10,chr1:13\n001.2,1,4\n"
TAIL = b"NA,5,0\nS3,0,2\n"
MATRIX = gzip.compress(ROWS) + gzip.compress(TAIL)


class FactorizeTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve() / "pilot's $(echo unsafe)"
        self.root.mkdir()
        self.archive = self.root / "chr1.filtered_matrices.tar"
        self.index = self.root / "chr1.filtered.genes.tsv"
        self.stats = self.root / "chr1.filter_stats.tsv"
        self.samples = self.root / "samples.txt"
        self.out = self.root / "fits"
        self.index.write_text(INDEX + "".join(
            f'{g}\t"gene\t1\t+\t10\t14\t10\t14\t2\t3\t{g}.csv.gz\n' for g in GENES))
        self.stats.write_text(STATS + "L\tnot_protein_coding" + "\tNA"*7 + "\n" + "".join(
            f"{g}\tkept\tappris_principal\t2\t2\t0\t2\t17\t12\n" for g in GENES))
        self.samples.write_text("001.2\nNA\nS3\n")
        self.members = [g + ".csv.gz" for g in GENES]
        self.make_tar(self.members)
        self.args = ["--matrix-archive", str(self.archive), "--gene-index", str(self.index),
                     "--filter-stats", str(self.stats), "--sample-order", str(self.samples),
                     "--min-counts", "5", "--k", "2", "--seed", "0", "--out-dir", str(self.out)]
        runner = patch.object(subprocess, "run", side_effect=self.fake_r)
        self.runner = runner.start()
        self.addCleanup(runner.stop)

    def make_tar(self, names, link=None):
        with tarfile.open(self.archive, "w") as archive:
            for name in names:
                member = tarfile.TarInfo(name)
                if name == link:
                    member.type = tarfile.SYMTYPE
                    member.linkname = "../outside"
                    archive.addfile(member)
                else:
                    member.size = len(MATRIX)
                    archive.addfile(member, io.BytesIO(MATRIX))

    def fake_r(self, command, *, check):
        self.assertTrue(check)
        self.assertEqual(list(map(str, command[:3])), ["Rscript", "--vanilla", str(SCRIPTS / "fit_gene.R")])
        args = dict(zip(command[3::2], map(str, command[4::2])))
        matrix = Path(args.pop("--matrix"))
        out = Path(args.pop("--out-dir"))
        gene = args.pop("--gene-id")
        self.assertEqual(args, {"--sample-order": str(self.samples), "--chromosome": "1",
                                "--window-start": "10", "--window-end": "14",
                                "--n-positions": "2", "--n-samples": "3", "--n-eligible": "2",
                                "--filtered-counts": "12", "--min-counts": "5", "--k": "2", "--seed": "0"})
        self.assertFalse(self.out.exists())
        self.assertEqual(matrix.read_bytes(), MATRIX)
        self.assertEqual(gzip.decompress(matrix.read_bytes()), ROWS + TAIL)
        self.assertEqual(list(matrix.parent.glob("*.csv.gz")), [matrix])
        (out / (gene + ".rds")).write_bytes(b"fit")
        (out / (gene + ".usage.tsv")).write_text("usage")

    def reject(self, *extra):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            factorize.main(self.args + list(extra))
        self.assertNotEqual(error.exception.code, 0)
        self.assertFalse(self.out.exists())

    def test_one_stream_reads_only_selected_matrices_and_keeps_both_gzip_members(self):
        opened = []
        original = tarfile.TarFile.extractfile

        def extract(archive, member):
            opened.append(member.name)
            return original(archive, member)

        with patch.object(tarfile.TarFile, "extractfile", extract), patch.object(
                tarfile, "open", wraps=tarfile.open) as reader:
            factorize.main(self.args + ["--gene-id", "Z-Y", "--gene-id", "G1.2"])
        reader.assert_called_once()
        self.assertIn("r|", str(reader.call_args))
        self.assertEqual(opened, ["G1.2.csv.gz", "Z-Y.csv.gz"])
        self.assertEqual(self.runner.call_count, 2)
        self.assertEqual(sorted(p.name for p in self.out.iterdir()),
                         ["G1.2.rds", "G1.2.usage.tsv", "Z-Y.rds", "Z-Y.usage.tsv"])

    def test_all_genes_uses_the_complete_index(self):
        factorize.main(self.args + ["--all-genes"])
        self.assertEqual(sorted(p.stem for p in self.out.glob("*.rds")), list(GENES))

    def test_gene_list_localization_preserves_exact_versioned_ids(self):
        path = self.root / "selected genes"
        path.write_text("G1.2\nZ-Y\n")
        factorize.main(self.args + ["--gene-list", str(path), "--gene-count", "2"])
        self.assertEqual(sorted(p.stem for p in self.out.glob("*.rds")), ["G1.2", "Z-Y"])

    def test_missing_results_after_a_successful_exit_are_rejected(self):
        self.runner.side_effect = None
        self.reject("--gene-id", "G1.2")

    def test_invalid_selection_thresholds_and_localization(self):
        self.reject()
        for gene in ("../escape", "G2/..", "L", "absent", "G1.2"):
            self.reject("--gene-id", "G1.2", "--gene-id", gene)
        for flag, value in [("--min-counts", "0"), ("--k", "-1"), ("--seed", "-1"),
                            ("--matrix-archive", "gs://bucket/input.tar"),
                            ("--gene-index", str(self.root / "missing.tsv"))]:
            self.reject("--gene-id", "G1.2", flag, value)
        self.runner.assert_not_called()

    def test_mismatched_or_malformed_step_three_inputs(self):
        for path, before, after in [
                (self.index, "gene_name", "gene_id"), (self.index, "G1.2.csv.gz", "../G1.2.csv.gz"),
                (self.index, "G2", "G1.2"), (self.index, "G2", "../G2"),
                (self.index, "\t2\t3\t", "\t0\t3\t"), (self.index, "\t2\t3\t", "\t2\t4\t"),
                (self.stats, "principal\t2", "principal\t1"),
                (self.stats, "kept", "too_few_samples"), (self.stats, "G2", "G1.2"),
                (self.stats, "G2", "unknown"), (self.stats, "\t2\t17\t12", "\t4\t17\t12"),
                (self.stats, "\t17\t12", "\t17\t9"), (self.stats, "\t17\t12", "\t11\t12"),
                (self.samples, "NA", "S3")]:
            with self.subTest(path=path.name, before=before, after=after):
                text = path.read_text()
                path.write_text(text.replace(before, after, 1))
                self.reject("--gene-id", "G1.2")
                path.write_text(text)
        self.runner.assert_not_called()

    def test_unsafe_duplicate_unexpected_or_missing_members_publish_nothing(self):
        for names, link in [(self.members, self.members[-1]), (self.members[:-1], None),
                            (self.members + ["../outside"], None), (self.members + ["X.csv.gz"], None),
                            (self.members + self.members[:1], None)]:
            with self.subTest(names=names, link=link):
                self.make_tar(names, link)
                self.reject("--gene-id", "G1.2", "--gene-id", "Z-Y")
        self.assertFalse((self.root / "outside").exists())
        self.archive.write_bytes(b"invalid tar")
        self.reject("--gene-id", "G1.2")

    def test_failure_in_second_fit_cleans_up_and_existing_directory_is_protected(self):
        before = set(self.root.iterdir())

        def fail_second(command, *, check):
            self.fake_r(command, check=check)
            if self.runner.call_count == 2:
                raise subprocess.CalledProcessError(1, command)

        self.runner.side_effect = fail_second
        self.reject("--gene-id", "G1.2", "--gene-id", "Z-Y")
        self.assertEqual(self.runner.call_count, 2)
        self.assertEqual(before, set(self.root.iterdir()))
        self.out.mkdir()
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            factorize.main(self.args + ["--gene-id", "G1.2"])
        self.assertEqual(self.runner.call_count, 2)
        self.assertEqual(list(self.out.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
