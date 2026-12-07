#!/usr/bin/env python3
"""Exercise genome-wide MethBat merge commands with simulated Terra localization."""

import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import WDL


ROOT = Path(__file__).resolve().parents[2]
MERGE = ROOT / "workflows/methylation/MethBat_jointseg_merge.wdl"
DESCRIPTOR = MERGE.with_name("MethBat_jointseg_merge_files.wdl")
BEDGRAPH_HEADER = "#chrom\tstart\tend\tscore\n"
PROFILE_HEADER = "#chr\tstart\tend\tphenotype_id\tsample_a\tsample_b\n"
LONG_PROFILE_HEADER = "sample_id\tregion_id\tsummary_label\tmean_combined_methyl\tasm_fishers_pvalue\n"
REGION_SUMMARY_HEADER = "region_id\tchrom\tstart\tend\tn_combined_na\tcv_combined_methyl\n"


class CloudGeneratedFiles(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", str(directory))
        self.directory = directory
        self.paths = {}

    def _virtualize_filename(self, filename):
        uri = f"gs://execution-outputs/generated/{Path(filename).name}"
        self.paths[uri] = filename
        return uri

    def _devirtualize_filename(self, filename):
        return self.paths.get(filename, str(self.directory / filename))

    def render(self, task, values):
        original_eval = WDL.Expr.Apply._eval

        def map_generated_file(expression, env, library):
            value = original_eval(expression, env, library)
            if (isinstance(expression.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in self.paths):
                return WDL.Value.File(self.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", map_generated_file):
            return task.command.eval(values, self).value


class MethBatMergeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tasks = {task.name: task for task in WDL.load(str(DESCRIPTOR)).tasks}

    def run_merge(self, shards, *, profile=False, bedgraph=False, index=False, table_type=None,
                  localize=True, unversioned_units=None, expected_chromosomes=None):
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
            output = "result $chr's track.bedgraph" if bedgraph else "result $chr's track.bed"
            options = {
                "regions_tsv_name": None,
                "is_profile_bed": profile,
                "bgzip_and_index": index,
                "unversioned_bedgraph_score_units": unversioned_units,
            }
        else:
            task = self.tasks["MergeChromosomeTables"]
            output = "result $chr's table.tsv"
            options = {"table_type": table_type}
        if "expected_chromosomes" in task.available_inputs:
            options["expected_chromosomes"] = expected_chromosomes or []
        values = WDL.values_from_json(
            {"files": list(paths), "output_name": output, **options},
            task.available_inputs,
        )
        if localize:
            values = WDL.Value.rewrite_env_paths(values, lambda value: paths[value.value])
        command = CloudGeneratedFiles(root).render(task, values)
        self.assertNotIn("gs://execution-outputs/generated/", command)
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

    def test_bed_merge_rejects_wrong_first_chromosome(self):
        result, _ = self.run_merge([
            ("manifested.bed", "#chrom\tstart\tend\nchr2\t0\t1\n"),
        ], expected_chromosomes=["chr21"])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected chromosome 'chr21', found 'chr2'", result.stderr)

    def test_bed_merge_rejects_wrong_later_chromosome_without_manifest(self):
        result, _ = self.run_merge([
            ("unlabeled.bed", "chr21\t0\t1\nchrY\t2\t3\n"),
        ])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected chromosome 'chr21', found 'chrY'", result.stderr)

    def test_bed_merge_rejects_a_row_that_disagrees_with_header_width(self):
        result, _ = self.run_merge([
            ("regions.bed", "#chrom\tstart\tend\tsummary_label\nchr21\t0\t1\n"),
        ])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected 4 columns from the BED header", result.stderr)

    def test_bed_merge_validates_expected_chromosome_list(self):
        shards = [("chr21.bed", "chr21\t0\t1\n")]
        for labels, error in (
            (["chr21", "chr22"], "expected one chromosome label per input file"),
            ([""], "expected chromosome names must be nonempty"),
        ):
            with self.subTest(labels=labels):
                result, _ = self.run_merge(shards, expected_chromosomes=labels)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)

    def test_bed_merge_accepts_headerless_and_empty_shards_with_labels(self):
        row = "chr21\t0\t1\tMethylated\n"
        result, output = self.run_merge([
            ("chrY.bed", ""),
            ("chr21.bed", row),
        ], expected_chromosomes=["chrY", "chr21"])
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), row)

    def test_bedgraph_merge_rejects_mixed_methbat_score_units(self):
        result, _ = self.run_merge([
            ("chr1.bedgraph", "#methbat_version=0.17.0-7c5e249\n" + BEDGRAPH_HEADER + "chr1\t0\t1\t0.2\n"),
            ("chr2.bedgraph.gz", "##methbat_version=1.2.0-7a582da\n" + BEDGRAPH_HEADER + "chr2\t0\t1\t0.8\n"),
        ], bedgraph=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mixed bedGraph score units", result.stderr)

    def test_bedgraph_merge_ignores_unversioned_empty_and_labels_fraction(self):
        earlier = "chr1\t0\t1\t0.25\n"
        later = "chr1\t3\t4\t0.50\n"
        result, output = self.run_merge([
            ("chrY.bedgraph", BEDGRAPH_HEADER),
            ("chr1.bedgraph", "#methbat_version=0.17.0\n" + BEDGRAPH_HEADER + later + earlier),
        ], bedgraph=True)
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), "#score_units=fraction\n#methbat_version=0.17.0\n"
                             + BEDGRAPH_HEADER + earlier + later)

    def test_bedgraph_merge_requires_units_for_each_unversioned_nonempty_shard(self):
        result, _ = self.run_merge([
            ("chr1.bedgraph", "#methbat_version=0.17.0\n" + BEDGRAPH_HEADER + "chr1\t0\t1\t0.2\n"),
            ("chr2.bedgraph", BEDGRAPH_HEADER + "chr2\t0\t1\t0.8\n"),
        ], bedgraph=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("set unversioned_bedgraph_score_units", result.stderr)

    def test_bedgraph_merge_validates_every_score(self):
        result, _ = self.run_merge([
            ("chr1.bedgraph", "#score_units=fraction\n" + BEDGRAPH_HEADER
             + "chr1\t0\t1\t0.2\nchr1\t3\t4\t80\n"),
        ], bedgraph=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("score must be between 0 and 1", result.stderr)

    def test_bedgraph_merge_keeps_explicit_percent_units(self):
        first = "chr1\t0\t1\t0.8\n"
        second = "chr2\t0\t1\t80\n"
        result, output = self.run_merge([
            ("chr1.bedgraph", "##methbat_version=1.2.0-7a582da\n" + BEDGRAPH_HEADER + first),
            ("chr2.bedgraph", BEDGRAPH_HEADER + second),
        ], bedgraph=True, unversioned_units="percent")
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), "#score_units=percent\n##methbat_version=1.2.0-7a582da\n"
                             + BEDGRAPH_HEADER + first + second)

    def test_bedgraph_merge_accepts_all_empty_shards_without_units(self):
        result, output = self.run_merge([
            ("chr1.bedgraph", BEDGRAPH_HEADER),
            ("chr2.bedgraph", ""),
        ], bedgraph=True)
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), BEDGRAPH_HEADER)

    def test_bedgraph_merge_rejects_a_second_scale_after_data(self):
        result, _ = self.run_merge([
            ("chr1.bedgraph", "#score_units=fraction\n" + BEDGRAPH_HEADER + "chr1\t0\t1\t0.2\n"
             "##methbat_version=1.2.0\nchr1\t3\t4\t0.8\n"),
        ], bedgraph=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("header line after data rows", result.stderr)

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
            expected_chromosomes=["chr2", "chr1", "chrY"],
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

    def test_profile_bed_merge_rejects_a_short_later_row_without_publishing(self):
        sample_count = 12_000
        header = "#chr\tstart\tend\tphenotype_id" + "".join(
            f"\tdonor_{index}" for index in range(sample_count)
        )
        first = "chr1\t0\t1\tchr1:0-1" + "\t0.25" * sample_count
        short = "chr1\t2\t3\tchr1:2-3" + "\t0.50" * (sample_count - 1)
        rows = "\n".join((header, first, short, ""))
        result, output = self.run_merge([("chr1.profile.bed.gz", rows)], profile=True, index=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected 12004 columns from the BED header", result.stderr)
        self.assertFalse(Path(str(output) + ".gz").exists())
        self.assertFalse(Path(str(output) + ".gz.tbi").exists())
        self.assertEqual(list(output.parent.glob(f"{output.name}.gz.*")), [])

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

    def test_merge_table_rejects_first_row_chromosome_that_differs_from_manifest(self):
        result, output = self.run_merge(
            [("summary.tsv.gz", REGION_SUMMARY_HEADER + "chr21:1-2\tchr21\t1\t2\t0\tNA\n")],
            table_type="summary", expected_chromosomes=["Chr21"],
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("summary.tsv.gz:2", result.stderr)
        self.assertIn("expected chromosome Chr21", result.stderr)
        self.assertIn("chr21", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_later_row_on_another_chromosome(self):
        for expected in (None, ["chr21"]):
            with self.subTest(expected=expected):
                result, output = self.run_merge(
                    [("profile.tsv.gz", LONG_PROFILE_HEADER + "donor_a\tchr21:1-2\tNoData\tNA\tNA\n"
                      "donor_b\tchr22:1-2\tNoData\tNA\tNA\n")],
                    table_type="profile", expected_chromosomes=expected,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("profile.tsv.gz:3", result.stderr)
                self.assertIn("expected chromosome chr21", result.stderr)
                self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_malformed_later_profile_row(self):
        cases = (
            ("donor_b\tchr21:1-3\tNoData\tNA\n", "columns"),
            ("donor_b\tchr21:3-1\tNoData\tNA\tNA\n", "invalid region ID"),
            ("\tchr21:1-3\tNoData\tNA\tNA\n", "sample_id is empty"),
        )
        for row, message in cases:
            with self.subTest(row=row):
                result, output = self.run_merge(
                    [("profile.tsv.gz", LONG_PROFILE_HEADER + "donor_a\tchr21:1-2\tNoData\tNA\tNA\n" + row)],
                    table_type="profile",
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("profile.tsv.gz:3", result.stderr)
                self.assertIn(message, result.stderr)
                self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_nonadjacent_duplicate_profile_key(self):
        first = "donor_a\tchr21:1-2\tNoData\tNA\tNA\n"
        result, output = self.run_merge(
            [("profile.tsv.gz", LONG_PROFILE_HEADER + first + "donor_b\tchr21:1-2\tNoData\tNA\tNA\n" + first)],
            table_type="profile",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("profile.tsv.gz:4", result.stderr)
        self.assertIn("duplicate sample_id and region_id", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_duplicate_summary_region(self):
        first = "chr21:1-2\tchr21\t1\t2\t0\t0.4\n"
        result, output = self.run_merge(
            [("summary.tsv.gz", REGION_SUMMARY_HEADER + first + "chr21:8-9\tchr21\t8\t9\t0\tNA\n" + first)],
            table_type="summary",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("summary.tsv.gz:4", result.stderr)
        self.assertIn("duplicate region_id", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_summary_coordinates_that_disagree_with_region_id(self):
        result, output = self.run_merge(
            [("summary.tsv.gz", REGION_SUMMARY_HEADER + "chr21:1-2\tchr21\t1\t2\t0\t0.4\n"
              "chr21:8-9\tchr21\t8\t10\t0\tNA\n")],
            table_type="summary",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("summary.tsv.gz:3", result.stderr)
        self.assertIn("coordinates do not match region_id", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_preserves_unordered_rows_and_normalizes_shard_boundaries(self):
        rows = ("donor_b\tchr21:8-9\tNoData\tNA\tNA\r\n"
                "donor_a\tchr21:1-2\tNoData\tNA\tNA\n"
                "donor_b\tchr21:1-2\tMethylated\t0.25\t1e-5\n"
                "donor_a\tchr21:8-9\tNoData\tNA\tNA")
        result, output = self.run_merge(
            [("chr21.tsv.gz", LONG_PROFILE_HEADER.replace("\n", "\r\n") + rows),
             ("chrM.tsv.gz", LONG_PROFILE_HEADER)],
            table_type="profile", expected_chromosomes=["chr21", "chrM"],
        )
        with gzip.open(self.compressed_output(result, output), "rb") as source:
            self.assertEqual(source.read(), (LONG_PROFILE_HEADER + rows + "\n").encode())

    def test_merge_table_rejects_expected_chromosome_count_mismatch(self):
        result, output = self.run_merge(
            [("summary.tsv.gz", REGION_SUMMARY_HEADER)], table_type="summary",
            expected_chromosomes=["chr21", "chr22"],
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected_chromosomes must have one entry per input file", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

    def test_merge_table_rejects_a_newline_as_an_extra_chromosome_entry(self):
        result, output = self.run_merge(
            [("first.tsv.gz", REGION_SUMMARY_HEADER), ("second.tsv.gz", REGION_SUMMARY_HEADER)],
            table_type="summary", expected_chromosomes=["chr21\nchr22"],
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("expected_chromosomes must have one entry per input file", result.stderr)
        self.assertFalse(output.with_suffix(".tsv.gz").exists())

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
        command = CloudGeneratedFiles(root).render(task, values)
        self.assertNotIn("gs://execution-outputs/generated/", command)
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
            self.assertEqual((root / "meth_regions_bed.chromosomes").read_text().splitlines(), ["chrX", "chr2"])
            self.assertEqual((root / "asm_bedgraph.chromosomes").read_text().splitlines(), ["chr2"])
            self.assertEqual((root / "profile_table.chromosomes").read_text(), "")

            document = WDL.load(str(MERGE))
            library = CloudGeneratedFiles(root)
            manifest_task = next(task for task in document.tasks if task.name == "ReadAggregationManifest")
            manifest_outputs = WDL.Env.Bindings()
            for declaration in manifest_task.outputs:
                value = declaration.expr.eval(WDL.Env.Bindings(), library).coerce(declaration.type)
                manifest_outputs = manifest_outputs.bind(f"ReadAggregationManifest.{declaration.name}", value)
            files_decl = next(node for node in document.workflow.body
                              if isinstance(node, WDL.Tree.Decl) and node.name == "asm_bedgraphs")
            call = next(node for node in document.workflow.body
                        if isinstance(node, WDL.Tree.Call) and node.name == "merge_chromosomes")
            values = manifest_outputs.bind("asm_bedgraphs",
                                           files_decl.expr.eval(manifest_outputs, library).coerce(files_decl.type))
            workflow_inputs = WDL.Env.Bindings()
            for name in ("asm_bedgraphs", "chromosome_labels"):
                workflow_inputs = workflow_inputs.bind(name, call.inputs[name].eval(values, library))
            asm_merge = next(nested for node in call.callee.body if isinstance(node, WDL.Tree.Conditional)
                             for nested in node.body if nested.name == "merge_asm")
            files = asm_merge.inputs["files"].eval(workflow_inputs, library)
            labels = asm_merge.inputs["expected_chromosomes"].eval(workflow_inputs, library)
            self.assertEqual(labels.json, ["chr2"])
            self.assertIsInstance(files.value[0], WDL.Value.File)
            self.assertEqual(files.json, ["gs://synthetic-bucket/chr2.asm.bedgraph"])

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
