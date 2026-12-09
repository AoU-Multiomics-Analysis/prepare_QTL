#!/usr/bin/env python3
"""Exercise genome-wide MethBat merge commands with simulated Terra localization."""

from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import WDL


ROOT = Path(__file__).resolve().parents[2]
MERGE = ROOT / "workflows/methylation/MethBat_jointseg_merge.wdl"
DESCRIPTOR = MERGE.with_name("MethBat_jointseg_merge_files.wdl")
BEDGRAPH_HEADER = "#chrom\tstart\tend\tscore\n"
MASK_HEADER = "#chrom\tstart\tend\n"
NATIVE_REGIONS_HEADER = "#chrom\tstart\tend\tsummary_label\n"
PROFILE_HEADER = "#chr\tstart\tend\tphenotype_id\tsample_a\tsample_b\n"
LONG_PROFILE_HEADER = "sample_id\tregion_id\tsummary_label\tmean_combined_methyl\tasm_fishers_pvalue\n"
REGION_SUMMARY_HEADER = "region_id\tchrom\tstart\tend\tn_combined_na\tcv_combined_methyl\n"


def segmentation_mask(chromosome, positions):
    return (
        f"#chromosome={chromosome}\n#min_sample_percent=90\n"
        "#donor_count=12\n#cohort_min_median_depth=5\n" + MASK_HEADER
        + "".join(f"{chromosome}\t{position}\t{position + 1}\n" for position in positions)
    )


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
                  localize=True, unversioned_units=None, expected_chromosomes=None,
                  merge_adjacent_segments=False, adjacent_merge_max_gap_bp=1000,
                  merge_methylation_classes=False, mask_shards=(),
                  adjacent_merge_mode=None, native_regions_shard=None):
        temporary = TemporaryDirectory(prefix="methbat merge ")
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        paths = {}
        labels = (native_regions_shard,) if native_regions_shard is not None else ()
        for name, content in (*shards, *mask_shards, *labels):
            if content is None:
                continue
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
            if merge_adjacent_segments or "merge_adjacent_segments" in task.available_inputs:
                options["merge_adjacent_segments"] = merge_adjacent_segments
                options["adjacent_merge_max_gap_bp"] = adjacent_merge_max_gap_bp
            if merge_methylation_classes or "merge_methylation_classes" in task.available_inputs:
                options["merge_methylation_classes"] = merge_methylation_classes
            if mask_shards or "segmentation_cpg_masks" in task.available_inputs:
                options["segmentation_cpg_masks"] = [
                    f"gs://synthetic-bucket/{name}" for name, _ in mask_shards
                ]
            if adjacent_merge_mode is not None:
                self.assertIn("adjacent_merge_mode", task.available_inputs)
            if "adjacent_merge_mode" in task.available_inputs:
                options["adjacent_merge_mode"] = adjacent_merge_mode or "one_pass"
            if native_regions_shard is not None:
                options["native_regions_bed"] = f"gs://synthetic-bucket/{native_regions_shard[0]}"
            elif "native_regions_bed" in task.available_inputs:
                options["native_regions_bed"] = None
        else:
            task = self.tasks["MergeChromosomeTables"]
            output = "result $chr's table.tsv"
            options = {"table_type": table_type}
        if "expected_chromosomes" in task.available_inputs:
            options["expected_chromosomes"] = expected_chromosomes or []
        values = WDL.values_from_json(
            {"files": [f"gs://synthetic-bucket/{name}" for name, _ in shards],
             "output_name": output, **options},
            task.available_inputs,
        )
        if localize:
            values = WDL.Value.rewrite_env_paths(values, lambda value: paths.get(value.value, value.value))
        library = CloudGeneratedFiles(root)
        if table_type is None:
            rule = next(decl for decl in task.postinputs if decl.name == "adjacent_rule")
            values = values.bind(rule.name, rule.expr.eval(values, library))
        command = library.render(task, values)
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

    def adjacent_outputs(self, output, gap=1000, *, by_class=False):
        class_label = "class_" if by_class else ""
        stem = output.with_suffix(f".{class_label}5pp_{gap}bp")
        return (
            Path(f"{stem}.bedgraph.gz"),
            Path(f"{stem}.bedgraph.gz.tbi"),
            Path(f"{stem}.summary.tsv"),
        )

    def test_bedgraph_adjacent_merge_respects_exact_score_and_gap_boundaries(self):
        header = "#score_units=fraction\n" + BEDGRAPH_HEADER
        chr1_rows = (
            "chr1\t0\t100\t0.25\n"
            "chr1\t1100\t1300\t0.30\n"
            "chr1\t1350\t1650\t0.33\n"
            "chr1\t2651\t2701\t0.34\n"
            "chr1\t2702\t2752\t0.3901\n"
        )
        chr2_row = "chr2\t0\t20\t0.39\n"
        shards = [("chr2.bedgraph", header + chr2_row),
                  ("chr1's scores.bedgraph.gz", header + chr1_rows)]
        result, output = self.run_merge(shards, bedgraph=True, index=True, merge_adjacent_segments=True)
        native = self.compressed_output(result, output, index=True)
        with gzip.open(native, "rt") as source:
            self.assertEqual(source.read(), header + chr1_rows + chr2_row)

        adjacent, index, summary = self.adjacent_outputs(output)
        self.assertTrue(index.is_file())
        with gzip.open(adjacent, "rt") as source:
            lines = source.read().splitlines()
        self.assertIn("#score_units=fraction", lines)
        postprocess, = (line for line in lines if line.startswith("#postprocess="))
        self.assertIn(";score_difference_inclusive=true;", postprocess)
        records = [line.split("\t") for line in lines if not line.startswith("#")]
        self.assertEqual([row[:3] for row in records], [
            ["chr1", "0", "1650"], ["chr1", "2651", "2701"], ["chr1", "2702", "2752"],
            ["chr2", "0", "20"],
        ])
        self.assertAlmostEqual(float(records[0][3]), (100 * .25 + 200 * .30 + 300 * .33) / 600)
        self.assertEqual([float(row[3]) for row in records[1:]], [.34, .3901, .39])
        query = subprocess.check_output(["tabix", str(adjacent), "chr1:800-800"], text=True)
        self.assertEqual(query.split("\t")[:3], ["chr1", "0", "1650"])
        self.assertEqual(summary.read_text().splitlines(), [
            "chrom\tnative_segments\tmerged_segments\tjoined_groups\tnative_span_bp\tmerged_span_bp\tbridged_bp",
            "chr1\t5\t3\t1\t700\t1750\t1050",
            "chr2\t1\t1\t0\t20\t20\t0",
        ])

        disabled, disabled_output = self.run_merge(shards, bedgraph=True, index=True)
        with gzip.open(self.compressed_output(disabled, disabled_output, index=True), "rt") as source:
            self.assertEqual(source.read(), header + chr1_rows + chr2_row)
        self.assertTrue(all(not path.exists() for path in self.adjacent_outputs(disabled_output)))

    def test_bedgraph_adjacent_merge_preserves_percent_and_accepts_custom_gap(self):
        rows = ("chr1\t0\t20\t10\nchr1\t30\t60\t14.5\n"
                "chr1\t71\t90\t14.5\nchr1\t92\t95\t19.5\n")
        result, output = self.run_merge(
            [("chr1.bedgraph.gz", "#methbat_version=1.2.0\n" + BEDGRAPH_HEADER + rows)],
            bedgraph=True, merge_adjacent_segments=True, adjacent_merge_max_gap_bp=10,
        )
        self.compressed_output(result, output)
        adjacent, index, summary = self.adjacent_outputs(output, gap=10)
        self.assertFalse(index.exists())
        self.assertTrue(summary.is_file())
        with gzip.open(adjacent, "rt") as source:
            lines = source.read().splitlines()
        self.assertIn("#score_units=percent", lines)
        records = [line.split("\t") for line in lines if not line.startswith("#")]
        self.assertEqual([row[:3] for row in records], [
            ["chr1", "0", "60"], ["chr1", "71", "95"],
        ])
        self.assertEqual([float(row[3]) for row in records], [12.7, (19 * 14.5 + 3 * 19.5) / 22])

    def test_combined_adjacent_merge_respects_classes_in_both_score_units(self):
        coordinates = [(0, 100), (1100, 1300), (1310, 1410), (1420, 1620),
                       (1630, 1930), (1950, 2050), (2100, 2200), (2201, 2401)]
        for units, scores, scale in (
            ("fraction", ["0.02", "0.20", "0.21", "0.26", "0.30", "0.79", "0.80", "0.99"], 1),
            ("percent", ["2", "20", "21", "26", "30", "79", "80", "99"], 100),
        ):
            with self.subTest(units=units):
                header = f"#score_units={units}\n" + BEDGRAPH_HEADER
                rows = "".join(f"chr1\t{start}\t{end}\t{score}\n"
                               for (start, end), score in zip(coordinates, scores))
                result, output = self.run_merge(
                    [("chr1.bedgraph.gz", header + rows)],
                    bedgraph=True, merge_adjacent_segments=True, merge_methylation_classes=True,
                )
                with gzip.open(self.compressed_output(result, output), "rt") as source:
                    self.assertEqual(source.read(), header + rows)
                adjacent, index, summary = self.adjacent_outputs(output, by_class=True)
                self.assertFalse(index.exists())
                with gzip.open(adjacent, "rt") as source:
                    lines = source.read().splitlines()
                self.assertIn(f"#score_units={units}", lines)
                records = [line.split("\t") for line in lines if not line.startswith("#")]
                self.assertEqual([row[:3] for row in records], [
                    ["chr1", "0", "1300"], ["chr1", "1310", "1930"],
                    ["chr1", "1950", "2050"], ["chr1", "2100", "2401"],
                ])
                expected = [
                    (100 * .02 + 200 * .20) / 300,
                    (100 * .21 + 200 * .26 + 300 * .30) / 600, .79,
                    (100 * .80 + 200 * .99) / 300,
                ]
                for record, score in zip(records, expected):
                    self.assertAlmostEqual(float(record[3]), score * scale)
                self.assertEqual(summary.read_text().splitlines()[1:], ["chr1\t8\t4\t3\t1300\t2321\t1021"])

    def test_combined_adjacent_merge_preserves_exact_class_scores_after_weighting(self):
        rows = ("chr1\t0\t1\t0.20\nchr1\t1\t3\t0.20\n"
                "chr1\t4\t5\t0.80\nchr1\t5\t10\t0.80\n"
                "chr1\t1011\t1012\t0.200\n")
        result, output = self.run_merge(
            [("chr1.bedgraph.gz", "#score_units=fraction\n" + BEDGRAPH_HEADER + rows)],
            bedgraph=True, merge_adjacent_segments=True, merge_methylation_classes=True,
        )
        self.compressed_output(result, output)
        adjacent, _, _ = self.adjacent_outputs(output, by_class=True)
        with gzip.open(adjacent, "rt") as source:
            records = [line.strip().split("\t") for line in source if not line.startswith("#")]
        self.assertEqual([row[:3] for row in records], [
            ["chr1", "0", "3"], ["chr1", "4", "10"], ["chr1", "1011", "1012"],
        ])
        self.assertEqual([Decimal(row[3]) for row in records], [Decimal("0.20"), Decimal("0.80"), Decimal("0.20")])
        self.assertEqual(records[2][3], "0.200")

    def test_bedgraph_adjacent_merge_accepts_empty_tracks(self):
        result, output = self.run_merge(
            [("chr1.bedgraph", BEDGRAPH_HEADER), ("chrY.bedgraph", "")],
            bedgraph=True, merge_adjacent_segments=True,
        )
        with gzip.open(self.compressed_output(result, output), "rt") as source:
            self.assertEqual(source.read(), BEDGRAPH_HEADER)
        adjacent, index, summary = self.adjacent_outputs(output)
        self.assertFalse(index.exists())
        with gzip.open(adjacent, "rt") as source:
            self.assertFalse(any(line.strip() and not line.startswith("#") for line in source))
        self.assertEqual(summary.read_text().splitlines(), [
            "chrom\tnative_segments\tmerged_segments\tjoined_groups\tnative_span_bp\tmerged_span_bp\tbridged_bp",
        ])

    def test_two_pass_merges_across_classes_at_the_inclusive_score_and_gap_limits(self):
        for units, scale in (("fraction", Decimal("0.01")), ("percent", Decimal("1"))):
            with self.subTest(units=units):
                rows = "".join(
                    f"chr21\t{start}\t{end}\t{Decimal(score) * scale}\n"
                    for start, end, score in (
                        (0, 10, "80"), (110, 130, "81.5"), (1130, 1160, "76"),
                        (2161, 2171, "77"), (2171, 2181, "82.01"),
                    )
                )
                header = f"#score_units={units}\n" + BEDGRAPH_HEADER
                regions = NATIVE_REGIONS_HEADER + (
                    "chr21\t0\t130\tMethylated\n"
                    "chr21\t1\t1133\tAlleleSpecificMethylation\n"
                    "chr21\t2171\t2181\tMethylated\n"
                )
                positions = (0, 9, 10, 109, 110, 129, 130, 1129, 1130, 1159, 1160, 2161, 2171)
                result, output = self.run_merge(
                    [("chr21.bedgraph", header + rows)],
                    bedgraph=True, index=True, merge_adjacent_segments=True,
                    merge_methylation_classes=True, adjacent_merge_mode="two_pass",
                    native_regions_shard=("native regions' labels.bed.gz", regions),
                    mask_shards=[("chr21.mask.bed.gz", segmentation_mask("chr21", positions))],
                )
                with gzip.open(self.compressed_output(result, output, index=True), "rt") as source:
                    self.assertEqual(source.read(), header + rows)
                stem = output.with_suffix(".native_then_5pp_1000bp")
                with gzip.open(f"{stem}.bedgraph.gz", "rt") as source:
                    lines = source.read().splitlines()
                self.assertIn(f"#score_units={units}", lines)
                intervals = [row.split("\t") for row in lines if not row.startswith("#")]
                self.assertEqual([row[:3] for row in intervals], [
                    ["chr21", "0", "1160"],
                    ["chr21", "2161", "2171"],
                    ["chr21", "2171", "2181"],
                ])
                self.assertEqual([Decimal(row[3]) for row in intervals], [
                    Decimal("78.5") * scale, Decimal("77") * scale, Decimal("82.01") * scale,
                ])
                self.assertTrue(Path(f"{stem}.bedgraph.gz.tbi").is_file())
                self.assertEqual(Path(f"{stem}.summary.tsv").read_text().splitlines(), [
                    "chrom\tnative_segments\tnative_class_segments\tmerged_segments\tjoined_groups"
                    "\tnative_span_bp\tmerged_span_bp\tbridged_bp",
                    "chr21\t5\t4\t3\t1\t80\t1180\t1100",
                ])
                with gzip.open(f"{stem}.cpg_counts.tsv.gz", "rt") as source:
                    self.assertEqual(
                        source.read(),
                        "region_id\tn_shared_cpgs\nchr21:0-1160\t6\n"
                        "chr21:2161-2171\t1\nchr21:2171-2181\t1\n",
                    )
                mask, = (output.parent / "adjacent-cpg-masks").glob("*.bed.gz")
                with gzip.open(mask, "rt") as source:
                    self.assertEqual([int(row.split("\t")[1]) for row in source if not row.startswith("#")],
                                     [0, 9, 110, 129, 1130, 1159, 2161, 2171])

    def test_two_pass_respects_native_asm_labels_with_a_zero_second_pass_gap(self):
        rows = (
            "chr21\t0\t10\t0.55\n"
            "chr21\t60\t80\t0.71\n"
            "chr21\t81\t100\t0.64\n"
        )
        regions = NATIVE_REGIONS_HEADER + (
            "chr21\t0\t80\tAlleleSpecificMethylation\n"
            "chr21\t2\t100\tMethylated\n"
            "chr21\t81\t100\tAlleleSpecificMethylation\n"
        )
        result, output = self.run_merge(
            [("chr21.asm.bedgraph", "#score_units=fraction\n" + BEDGRAPH_HEADER + rows)],
            bedgraph=True, merge_adjacent_segments=True, adjacent_merge_mode="two_pass",
            adjacent_merge_max_gap_bp=0,
            native_regions_shard=("native regions.bed.gz", regions),
        )
        self.compressed_output(result, output)
        stem = output.with_suffix(".native_then_5pp_0bp")
        with gzip.open(f"{stem}.bedgraph.gz", "rt") as source:
            intervals = [row.rstrip().split("\t") for row in source if not row.startswith("#")]
        self.assertEqual([row[:3] for row in intervals], [
            ["chr21", "0", "80"], ["chr21", "81", "100"],
        ])
        self.assertAlmostEqual(float(intervals[0][3]), 0.6566666666666667)
        self.assertEqual(Decimal(intervals[1][3]), Decimal("0.64"))
        self.assertFalse(Path(f"{stem}.cpg_counts.tsv.gz").exists())

    def test_two_pass_rejects_misaligned_or_unlocalized_native_labels(self):
        rows = (
            "#score_units=fraction\n" + BEDGRAPH_HEADER
            + "chr21\t10\t20\t0.9\nchr21\t30\t40\t0.8\n"
        )
        for labels, messages in (
            (("wrong labels.bed", NATIVE_REGIONS_HEADER + "chr21\t10\t35\tMethylated\n"),
             ("chr21",)),
            (("unlocalized labels.bed", None),
             ("localization error", "gs://synthetic-bucket/unlocalized labels.bed")),
        ):
            with self.subTest(labels=labels[0]):
                result, output = self.run_merge(
                    [("chr21.bedgraph", rows)], bedgraph=True, merge_adjacent_segments=True,
                    merge_methylation_classes=True, adjacent_merge_mode="two_pass",
                    native_regions_shard=labels,
                )
                self.assertNotEqual(result.returncode, 0)
                for message in messages:
                    self.assertIn(message, result.stderr)
                self.assertFalse(Path(f"{output}.gz").exists())
                self.assertEqual(list(output.parent.glob("*.native_then_5pp_*")), [])

    def test_bedgraph_adjacent_merge_does_not_publish_unlocalized_input(self):
        result, output = self.run_merge(
            [("chr1.bedgraph", BEDGRAPH_HEADER)],
            bedgraph=True, merge_adjacent_segments=True, index=True, localize=False,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("localization error: unresolved cloud URI gs://synthetic-bucket/chr1.bedgraph",
                      result.stderr)
        self.assertFalse(Path(f"{output}.gz").exists())
        self.assertTrue(all(not path.exists() for path in self.adjacent_outputs(output)))

    def test_local_two_pass_cli_publishes_paired_tracks_and_manifest(self):
        with TemporaryDirectory(prefix="methbat local merge ") as temporary:
            root = Path(temporary)
            output = root / "result's archive"
            mask_dir = root / "source masks"
            mask_dir.mkdir()
            mask = mask_dir / "chr1.segmentation_cpg_mask.bed"
            mask.write_text(segmentation_mask("chr1", (10, 20, 30, 32)))
            tracks = {"combined_methyl": ("0.81", "0.76"), "asm": ("0.51", "0.46")}
            for track, (seed, neighbor) in tracks.items():
                with gzip.open(root / f"{track}.bedgraph.gz", "wt") as stream:
                    stream.write("#score_units=fraction\n" + BEDGRAPH_HEADER
                                 + f"chr1\t10\t20\t{seed}\nchr1\t20\t30\t{seed}\n"
                                 + f"chr1\t32\t42\t{neighbor}\n")
            labels = root / "native labels.bed"
            labels.write_text(NATIVE_REGIONS_HEADER + "chr1\t10\t30\tMethylated\n"
                              "chr1\t10\t30\tAlleleSpecificMethylation\n")
            result = subprocess.run([
                sys.executable, str(ROOT / "tools/methbat/run_two_pass_merge.py"),
                "--combined-bedgraph", str(root / "combined_methyl.bedgraph.gz"),
                "--asm-bedgraph", str(root / "asm.bedgraph.gz"),
                "--native-regions-bed", str(labels), "--mask-dir", str(mask_dir),
                "--output-dir", str(output), "--index",
            ], capture_output=True, text=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stderr)
            manifest = json.loads((output / "run_manifest.json").read_text())
            self.assertEqual(manifest["algorithm"]["wdl"]["sha256"],
                             hashlib.sha256(DESCRIPTOR.read_bytes()).hexdigest())
            artifacts = {entry["path"]: entry for entry in manifest["outputs"]}
            for track in tracks:
                prefix = f"{track}/{track}.native_then_5pp_1000bp"
                bedgraph = f"{prefix}.bedgraph.gz"
                with gzip.open(output / bedgraph, "rt") as stream:
                    rows = [line.strip().split("\t")[:3] for line in stream if not line.startswith("#")]
                self.assertEqual(rows, [["chr1", "10", "42"]])
                self.assertTrue((output / f"{bedgraph}.tbi").is_file())
                counts = f"{prefix}.cpg_counts.tsv.gz"
                with gzip.open(output / counts, "rt") as stream:
                    self.assertEqual(stream.read(), "region_id\tn_shared_cpgs\nchr1:10-42\t3\n")
                self.assertEqual(artifacts[counts]["sha256"],
                                 hashlib.sha256((output / counts).read_bytes()).hexdigest())


    def test_adjacent_masks_keep_native_sites_exclude_bridged_gaps_and_keep_empty_chromosomes(self):
        header = "#score_units=fraction\n" + BEDGRAPH_HEADER
        result, output = self.run_merge(
            [
                ("chr22.empty.bedgraph", BEDGRAPH_HEADER),
                ("chr21.bedgraph", header + "chr21\t10\t20\t0.4\nchr21\t30\t40\t0.41\n"),
                ("chr1.bedgraph", header + "chr1\t0\t3\t0.8\n"),
            ],
            bedgraph=True, merge_adjacent_segments=True,
            expected_chromosomes=["chr22", "chr21", "chr1"],
            mask_shards=[
                ("chr21 mask's sites.bed.gz", segmentation_mask("chr21", (9, 10, 19, 20, 25, 29, 30, 39, 40))),
                ("chrY.spare.mask.bed", segmentation_mask("chrY", (5,))),
                ("chr1.mask.bed", segmentation_mask("chr1", (0, 2, 3))),
                ("chr22.mask.bed.gz", segmentation_mask("chr22", (5,))),
            ],
        )
        self.compressed_output(result, output)
        adjacent, _, _ = self.adjacent_outputs(output)
        with gzip.open(adjacent, "rt") as source:
            intervals = [row.rstrip().split("\t")[:3] for row in source if not row.startswith("#")]
        self.assertEqual(intervals, [["chr1", "0", "3"], ["chr21", "10", "40"]])
        masks = list((output.parent / "adjacent-cpg-masks").glob("*.bed.gz"))
        self.assertEqual(len(masks), 3)
        by_chromosome = {}
        for mask in masks:
            with gzip.open(mask, "rt") as source:
                postprocess = "#postprocess=adjacent_profile_mask;site_filter=canonical_sites_in_native_fitted_intervals\n"
                payload = source.read()
                self.assertEqual(payload.count(postprocess), 1)
                lines = payload.replace(postprocess, "")
            chromosome_marker = [line for line in lines.splitlines() if line.startswith("#chromosome=")]
            marker, = chromosome_marker
            by_chromosome[marker.partition("=")[2]] = lines
        self.assertEqual(by_chromosome, {
            "chr1": segmentation_mask("chr1", (0, 2)),
            "chr21": segmentation_mask("chr21", (10, 19, 30, 39)),
            "chr22": segmentation_mask("chr22", ()),
        })
        with gzip.open(output.parent / "chr21 mask's sites.bed.gz", "rt") as source:
            self.assertEqual(source.read(), segmentation_mask("chr21", (9, 10, 19, 20, 25, 29, 30, 39, 40)))

    def test_adjacent_masks_fail_on_missing_duplicates_or_unlocalized_files(self):
        bed = "#score_units=fraction\n" + BEDGRAPH_HEADER + "chr21\t10\t20\t0.4\n"
        chr21_mask = ("chr21.mask.bed", segmentation_mask("chr21", (10,)))
        cases = (
            ("missing nonempty chromosome", [("chr22.mask.bed", segmentation_mask("chr22", ()))],
             "chr21"),
            ("missing header-only chromosome", [chr21_mask],
             "chr22"),
            ("duplicate chromosome", [chr21_mask, ("another.mask.bed", segmentation_mask("chr21", (11,)))],
             "chr21"),
            ("unlocalized mask", [("not localized.bed", None)],
             "localization error"),
        )
        for case, masks, message in cases:
            with self.subTest(case=case):
                data_shards = [("chr21.bedgraph", bed)]
                expected_chromosomes = ["chr21"]
                if case == "missing header-only chromosome":
                    data_shards.append(("chr22.empty.bedgraph", BEDGRAPH_HEADER))
                    expected_chromosomes.append("chr22")
                result, output = self.run_merge(
                    data_shards, bedgraph=True, merge_adjacent_segments=True,
                    expected_chromosomes=expected_chromosomes, mask_shards=masks,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse(Path(f"{output}.gz").exists())
                self.assertTrue(all(not path.exists() for path in self.adjacent_outputs(output)))
                self.assertEqual(list((output.parent / "adjacent-cpg-masks").glob("*.bed.gz")), [])

    def test_adjacent_masks_remain_optional_and_are_skipped_when_merge_is_disabled(self):
        bed = "#score_units=fraction\n" + BEDGRAPH_HEADER + "chr21\t10\t20\t0.4\n"
        masks = [("chr21.mask.bed", segmentation_mask("chr21", (10,)))]
        for enabled, inputs in ((True, []), (False, masks)):
            with self.subTest(enabled=enabled):
                result, output = self.run_merge(
                    [("chr21.bedgraph", bed)], bedgraph=True,
                    merge_adjacent_segments=enabled, mask_shards=inputs,
                )
                native = self.compressed_output(result, output)
                with gzip.open(native, "rt") as source:
                    self.assertEqual(source.read(), bed)
                self.assertEqual(list((output.parent / "adjacent-cpg-masks").glob("*.bed.gz")), [])
                adjacent, _, _ = self.adjacent_outputs(output)
                self.assertEqual(adjacent.is_file(), enabled)

    def test_adjacent_merge_inputs_and_outputs_are_wired_through_both_entry_points(self):
        settings = {
            "merge_adjacent_segments": "true",
            "adjacent_merge_max_gap_bp": "1000",
            "adjacent_merge_mode": '"two_pass"',
        }
        outputs = {
            "adjacent_bedgraph_gz", "adjacent_bedgraph_tbi", "adjacent_merge_summary_tsv",
            "adjacent_cpg_counts_tsv_gz",
        }
        mask_output = "adjacent_segmentation_cpg_masks"
        task = self.tasks["MergeChromosomeFiles"]
        task_inputs = {decl.name: str(decl.expr) for decl in task.inputs}
        self.assertEqual(task_inputs.get("merge_adjacent_segments"), "false")
        self.assertEqual(task_inputs.get("adjacent_merge_max_gap_bp"), "1000")
        self.assertEqual(task_inputs.get("adjacent_merge_mode"), '"one_pass"')
        self.assertEqual(task_inputs.get("merge_methylation_classes"), "false")
        self.assertIsInstance(task.available_inputs["native_regions_bed"].type, WDL.Type.File)
        self.assertTrue(task.available_inputs["native_regions_bed"].type.optional)
        task_outputs = {decl.name: decl.type for decl in task.outputs}
        for output in outputs:
            self.assertIsInstance(task_outputs[output], WDL.Type.File)
            self.assertTrue(task_outputs[output].optional)
        self.assertIsInstance(task.available_inputs["segmentation_cpg_masks"].type, WDL.Type.Array)
        self.assertIsInstance(task.available_inputs["segmentation_cpg_masks"].type.item_type, WDL.Type.File)
        self.assertIsInstance(task_outputs[mask_output], WDL.Type.Array)
        self.assertIsInstance(task_outputs[mask_output].item_type, WDL.Type.File)

        def calls(nodes):
            for node in nodes:
                if isinstance(node, WDL.Tree.Call):
                    yield node
                elif isinstance(node, (WDL.Tree.Conditional, WDL.Tree.Scatter)):
                    yield from calls(node.body)

        shared = WDL.load(str(DESCRIPTOR)).workflow
        defaults = {decl.name: str(decl.expr) for decl in shared.inputs}
        self.assertEqual({key: defaults[key] for key in settings}, settings)
        shared_calls = {call.name: call for call in calls(shared.body)}
        for track in ("combined_methyl", "asm"):
            self.assertEqual({key: str(shared_calls[f"merge_{track}"].inputs[key]) for key in settings},
                             {key: key for key in settings})
            self.assertEqual(str(shared_calls[f"merge_{track}"].inputs["segmentation_cpg_masks"]),
                             "if merge_adjacent_segments then segmentation_cpg_masks else []")
            self.assertIn("native_regions_bed", shared_calls[f"merge_{track}"].inputs)
        self.assertEqual(str(shared_calls["merge_combined_methyl"].inputs["merge_methylation_classes"]), "true")
        for name in ("merge_meth_regions", "merge_profiles", "merge_asm_profiles"):
            self.assertTrue(settings.keys().isdisjoint(shared_calls[name].inputs))
            self.assertNotIn("segmentation_cpg_masks", shared_calls[name].inputs)
        for name in ("merge_asm", "merge_meth_regions", "merge_profiles", "merge_asm_profiles"):
            self.assertNotIn("merge_methylation_classes", shared_calls[name].inputs)

        for path in (MERGE, MERGE.with_name("MethBat_jointseg_genomewide.wdl")):
            with self.subTest(workflow=path.stem):
                workflow = WDL.load(str(path)).workflow
                defaults = {decl.name: str(decl.expr) for decl in workflow.inputs}
                self.assertEqual({key: defaults[key] for key in settings}, settings)
                merge_call = next(call for call in calls(workflow.body) if call.name == "merge_chromosomes")
                self.assertEqual({key: str(merge_call.inputs[key]) for key in settings},
                                 {key: key for key in settings})
                expected_masks = (
                    "segmentation_cpg_masks" if path == MERGE else "segment_chromosome.segmentation_cpg_mask"
                )
                self.assertEqual(str(merge_call.inputs["segmentation_cpg_masks"]), expected_masks)
                declarations = {decl.name: decl for decl in workflow.outputs}
                for track in ("combined_methyl", "asm"):
                    for output in outputs:
                        name = f"{track}_{output}"
                        self.assertIsInstance(declarations[name].type, WDL.Type.File)
                        self.assertTrue(declarations[name].type.optional)
                        self.assertEqual(str(declarations[name].expr), f"merge_chromosomes.{name}")
                    name = f"{track}_{mask_output}"
                    self.assertIsInstance(declarations[name].type, WDL.Type.Array)
                    self.assertIsInstance(declarations[name].type.item_type, WDL.Type.File)
                    self.assertEqual(str(declarations[name].expr), f"merge_chromosomes.{name}")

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

    def test_localized_manifest_routes_segmentation_masks_as_files(self):
        for column in ("segmentation_cpg_mask", "cpg_mask"):
            with self.subTest(column=column), TemporaryDirectory(prefix="methbat manifest masks ") as temp:
                root = Path(temp)
                (root / "localized manifest.tsv").write_text(
                    f"chromosome\tmeth_regions_bed\tcombined_methyl_bedgraph\t{column}\n"
                    "chr21\tgs://synthetic-bucket/chr21.bed\tgs://synthetic-bucket/chr21.bedgraph\t"
                    "gs://synthetic-bucket/chr21.mask.bed.gz\n"
                    "chr1\tgs://synthetic-bucket/chr1.bed\tgs://synthetic-bucket/chr1.bedgraph\t"
                    "gs://synthetic-bucket/chr1.mask.bed.gz\n"
                )
                result = self.render_manifest(root)
                self.assertEqual(result.returncode, 0, result.stderr)

                document = WDL.load(str(MERGE))
                library = CloudGeneratedFiles(root)
                manifest_task = next(task for task in document.tasks if task.name == "ReadAggregationManifest")
                mask_output = next(decl for decl in manifest_task.outputs if decl.name == "segmentation_cpg_masks")
                files = mask_output.expr.eval(WDL.Env.Bindings(), library).coerce(mask_output.type)
                env = WDL.Env.Bindings().bind("ReadAggregationManifest.segmentation_cpg_masks", files)
                mask_input = next(node for node in document.workflow.body if isinstance(node, WDL.Tree.Decl)
                                  and node.name == "segmentation_cpg_masks")
                typed_files = mask_input.expr.eval(env, library).coerce(mask_input.type)
                self.assertTrue(all(isinstance(value, WDL.Value.File) for value in typed_files.value))
                self.assertEqual(typed_files.json, [
                    "gs://synthetic-bucket/chr21.mask.bed.gz", "gs://synthetic-bucket/chr1.mask.bed.gz",
                ])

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
