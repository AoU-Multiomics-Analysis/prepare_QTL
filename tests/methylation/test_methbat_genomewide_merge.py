#!/usr/bin/env python3
"""Exercise genome-wide MethBat merge commands with simulated Terra localization."""

import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import WDL


ROOT = Path(__file__).resolve().parents[2]
MERGE = ROOT / "workflows/methylation/MethBat_jointseg_merge.wdl"
DESCRIPTOR = MERGE.with_name("MethBat_jointseg_merge_files.wdl")
BEDGRAPH_HEADER = "#chrom\tstart\tend\tscore\n"
PROFILE_HEADER = "#chr\tstart\tend\tphenotype_id\tsample_a\tsample_b\n"
LONG_PROFILE_HEADER = "sample_id\tregion_id\tsummary_label\tmean_combined_methyl\tasm_fishers_pvalue\n"
REGION_SUMMARY_HEADER = "region_id\tchrom\tstart\tend\tn_combined_na\tcv_combined_methyl\n"


class LocalFiles(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename


class MethBatMergeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tasks = {task.name: task for task in WDL.load(str(DESCRIPTOR)).tasks}

    def run_merge(self, shards, *, profile=False, index=False, table_type=None, localize=True):
        temporary = TemporaryDirectory(prefix="methbat merge ")
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        paths = {}
        for name, content in shards:
            path = root / name
            if name.endswith(".gz"):
                with gzip.open(path, "wt") as out:
                    out.write(content)
            else:
                path.write_text(content)
            paths[f"gs://synthetic-bucket/{name}"] = str(path)

        if table_type is None:
            task = self.tasks["MergeChromosomeFiles"]
            output = "result $chr's track.bed"
            options = {
                "regions_tsv_name": None,
                "is_profile_bed": profile,
                "bgzip_and_index": index,
            }
        else:
            task = self.tasks["MergeChromosomeTables"]
            output = "result $chr's table.tsv"
            options = {"table_type": table_type}
        values = WDL.values_from_json(
            {"files": list(paths), "output_name": output, **options},
            task.available_inputs,
        )
        if localize:
            values = WDL.Value.rewrite_env_paths(values, lambda value: paths[value.value])
        command = task.command.eval(values, LocalFiles("1.0", str(root))).value
        result = subprocess.run(
            ["bash", "-c", command], cwd=root, capture_output=True, text=True,
        )
        return result, root / output

    def compressed_output(self, result, output, index=False):
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(output.exists())
        compressed = output.with_suffix(output.suffix + ".gz")
        self.assertTrue(compressed.is_file())
        self.assertEqual(Path(str(compressed) + ".tbi").is_file(), index)
        return compressed

    def test_compressed_only_track_with_empty_shard(self):
        earlier = "chr1\t0\t1\t0.25\n"
        later = "chr1\t3\t4\t0.50\n"
        result, output = self.run_merge([
            ("chrY.bedgraph", ""),
            ("chr1.bedgraph", BEDGRAPH_HEADER + later + earlier),
        ])
        compressed = self.compressed_output(result, output)
        with gzip.open(compressed, "rt") as source:
            self.assertEqual(source.read(), BEDGRAPH_HEADER + earlier + later)

    def test_indexed_profile_merge_preserves_sample_values(self):
        chr1 = "chr1\t0\t1\tchr1:0-1\tNA\t0.25\n"
        chr2 = "chr2\t1\t2\tchr2:1-2\t0.11\t0.22\n"
        result, output = self.run_merge(
            [
                ("chr2.profile.bed.gz", PROFILE_HEADER + chr2),
                ("chr1.profile.bed.gz", PROFILE_HEADER + chr1),
                ("chrY.profile.bed.gz", PROFILE_HEADER),
            ],
            profile=True,
            index=True,
        )
        compressed = self.compressed_output(result, output, index=True)
        with gzip.open(compressed, "rt") as source:
            self.assertEqual(source.read(), PROFILE_HEADER + chr1 + chr2)
        query = subprocess.check_output(["tabix", str(compressed), "chr2:2-2"], text=True)
        self.assertEqual(query, chr2)

    def test_profile_merge_rejects_different_sample_order(self):
        result, _ = self.run_merge(
            [
                ("chr1.profile.bed.gz", PROFILE_HEADER),
                ("chr2.profile.bed.gz", PROFILE_HEADER.replace("sample_a\tsample_b", "sample_b\tsample_a")),
            ],
            profile=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("column header", result.stderr)

    def test_unlocalized_input_reports_the_uri(self):
        result, _ = self.run_merge([("chr1.bedgraph", BEDGRAPH_HEADER)], localize=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("localization error: unresolved cloud URI gs://synthetic-bucket/chr1.bedgraph", result.stderr)

    def test_merge_region_summary_preserves_missing_values(self):
        chr2 = "chr2:3-4\tchr2\t3\t4\t0\t0.4\n"
        chr10 = "chr10:1-2\tchr10\t1\t2\t1\tNA\n"
        result, output = self.run_merge(
            [
                ("chr10.region_summary.tsv.gz", REGION_SUMMARY_HEADER + chr10),
                ("chr2.region_summary.tsv.gz", REGION_SUMMARY_HEADER + chr2),
            ],
            table_type="summary",
        )
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), REGION_SUMMARY_HEADER + chr2 + chr10)

    def test_merge_long_profile_in_chromosome_order(self):
        chr1 = "sample_a\tchr1:1-2\tNoData\tNA\tNA"
        chr2 = "sample_b\tchr2:3-4\tMethylated\t0.25\t1e-5\n"
        result, output = self.run_merge(
            [
                ("chr2.sample_profiles.tsv.gz", LONG_PROFILE_HEADER + chr2),
                ("chrY.sample_profiles.tsv.gz", LONG_PROFILE_HEADER),
                ("chr1 sample profiles.tsv.gz", LONG_PROFILE_HEADER + chr1),
            ],
            table_type="profile",
        )
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), LONG_PROFILE_HEADER + chr1 + "\n" + chr2)

    def test_merge_tables_rejects_incompatible_headers(self):
        result, _ = self.run_merge(
            [
                ("first.tsv.gz", LONG_PROFILE_HEADER),
                ("second.tsv.gz", LONG_PROFILE_HEADER.rstrip() + "\textra\n"),
            ],
            table_type="profile",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("column header", result.stderr)

    def test_merge_table_reports_unlocalized_uri(self):
        result, _ = self.run_merge(
            [("chr2.tsv.gz", REGION_SUMMARY_HEADER)], table_type="summary", localize=False
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("localization error: unresolved cloud URI gs://synthetic-bucket/chr2.tsv.gz", result.stderr)


class MethBatManifestTest(unittest.TestCase):
    def render_manifest(self, root, localize=True):
        document = WDL.load(str(MERGE))
        self.assertIn("manifest_file", document.workflow.required_inputs)
        self.assertNotIn("meth_regions_beds", document.workflow.available_inputs)
        task = next(task for task in document.tasks if task.name == "ReadAggregationManifest")
        values = WDL.values_from_json(
            {"manifest_file": "gs://synthetic-bucket/aggregation.tsv"}, task.available_inputs
        )
        if localize:
            values = WDL.Value.rewrite_env_paths(values, lambda _: str(root / "localized manifest.tsv"))
        command = task.command.eval(values, LocalFiles("1.0", str(root))).value
        return subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True)

    def test_localized_terra_export_preserves_file_paths_and_sparse_tracks(self):
        with TemporaryDirectory(prefix="methbat manifest ") as temporary:
            root = Path(temporary)
            (root / "localized manifest.tsv").write_text(
                "entity:methbat_chromosome_id\tchromosome\tprefix\tmeth_regions_bed\tasm_bedgraph\n"
                "chrX\tchrX\tignored\tgs://synthetic-bucket/chrX.bed\t\n"
                "chr2\tchr2\tignored\tgs://synthetic-bucket/chr2.bed\tgs://synthetic-bucket/chr2.asm.bedgraph\n"
            )
            result = self.render_manifest(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                (root / "meth_regions_bed.list").read_text().splitlines(),
                ["gs://synthetic-bucket/chrX.bed", "gs://synthetic-bucket/chr2.bed"],
            )
            self.assertEqual(
                (root / "asm_bedgraph.list").read_text().splitlines(),
                ["gs://synthetic-bucket/chr2.asm.bedgraph"],
            )
            self.assertEqual((root / "profile_table.list").read_text(), "")

    def test_manifest_rejects_pending_chromosome(self):
        with TemporaryDirectory(prefix="methbat manifest ") as temporary:
            root = Path(temporary)
            (root / "localized manifest.tsv").write_text("chromosome\tmeth_regions_bed\nchr2\t\n")
            result = self.render_manifest(root)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing meth_regions_bed", result.stderr)

    def test_manifest_reports_unlocalized_uri(self):
        with TemporaryDirectory(prefix="methbat manifest ") as temporary:
            result = self.render_manifest(Path(temporary), localize=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("localization error", result.stderr)


if __name__ == "__main__":
    unittest.main()
