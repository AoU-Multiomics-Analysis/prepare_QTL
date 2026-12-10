"""Check the split MethBat-to-mQTL handoff with simulated Terra localization."""

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
from pathlib import Path
import statistics
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL

from test_methbat_profile_segments import CloudGeneratedFiles


ROOT = Path(__file__).resolve().parents[2]
WDLS = ROOT / "workflows/methylation"
PROFILE = WDLS / "MethBat_profile_chromosome.wdl"
AGGREGATE = WDLS / "MethBat_aggregate_profiles.wdl"
MQTL = WDLS / "prepare_mQTL.wdl"


class SplitWorkflowContractTest(unittest.TestCase):
    def test_single_chromosome_profiler_exports_the_mqtl_components(self):
        self.assertTrue(PROFILE.is_file(), "Missing chromosome profiler")
        workflow = WDL.load(str(PROFILE)).workflow
        for name in ("manifest_file", "combined_methyl_bedgraph", "segmentation_cpg_mask"):
            self.assertIsInstance(workflow.available_inputs[name].type, WDL.Type.File)
        for name in ("profile_bed", "region_summary", "variability_moments", "profile_metadata"):
            self.assertIsInstance(workflow.effective_outputs[name], WDL.Type.File)
        for name in ("fitted_regions", "profile_tables"):
            self.assertNotIn(name, workflow.effective_outputs)
        retired_inputs = {
            "cohort_cpg_masks", "shared_cpg_masks", "min_profile_cpgs",
            "min_variability_donor_call_percent", "filter_variable_regions",
        }
        self.assertTrue(retired_inputs.isdisjoint(binding.name for binding in workflow.available_inputs))
        self.assertFalse((WDLS / "MethBat_profile_segments.wdl").exists())
        profile_tasks = {task.name for task in WDL.load(str(PROFILE)).tasks}
        self.assertEqual(profile_tasks, {
            "PrepareProfileInputs", "ProfileSegmentBatch", "GatherSegmentProfiles", "WriteProfileMetadata",
        })
        aggregate_tasks = {task.name for task in WDL.load(str(AGGREGATE)).tasks}
        self.assertIn("FitMethBatVariability", aggregate_tasks)

    def test_mqtl_inputs_accept_legacy_or_methbat_file_mode(self):
        workflow = WDL.load(str(MQTL)).workflow
        for name in ("MethylationBed", "SampleList", "MethBatProfileManifest"):
            value_type = workflow.available_inputs[name].type
            self.assertIsInstance(value_type, WDL.Type.File)
            self.assertTrue(value_type.optional, name)
        for name in ("MethBatProfileBeds", "MethBatRegionSummaries", "MethBatVariabilityMoments",
                     "MethBatProfileMetadata"):
            value_type = workflow.available_inputs[name].type
            self.assertIsInstance(value_type, WDL.Type.Array)
            self.assertIsInstance(value_type.item_type, WDL.Type.File)
        shared_inputs = {
            "OutputPrefix": "test",
            "memory": 8,
            "disk_space": 20,
            "num_threads": 2,
        }
        modes = (
            {"MethylationBed": "gs://workspace/legacy.bed.gz"},
            {
                "MethBatProfileBeds": ["gs://workspace/profile.bed.gz"],
                "MethBatRegionSummaries": ["gs://workspace/summary.tsv.gz"],
                "MethBatVariabilityMoments": ["gs://workspace/moments.tsv.gz"],
                "MethBatProfileMetadata": ["gs://workspace/metadata.tsv"],
                "MethBatChromosomes": ["chr1"],
            },
            {"MethBatProfileManifest": "gs://workspace/profiles.tsv"},
        )
        prepare = next(node for node in workflow.body if isinstance(node, WDL.Call)
                       and node.name == "PrepareMethylationData")
        stdlib = WDL.StdLib.Base("1.0")
        for mode in modes:
            for sample_list in ({}, {"SampleList": "gs://workspace/samples.tsv"}):
                values = shared_inputs | mode | sample_list
                bindings = WDL.values_from_json(values, workflow.available_inputs, required=workflow.required_inputs)
                legacy_bed = mode.get("MethylationBed")
                filtered = "gs://workspace/filtered-profile.bed.gz"
                if legacy_bed:
                    bindings = bindings.bind("AggregateMethBat.combined_bed", WDL.Value.Null())
                else:
                    bindings = bindings.bind("MethylationBed", WDL.Value.Null())
                    bindings = bindings.bind("AggregateMethBat.combined_bed", WDL.Value.File(filtered))
                if not sample_list:
                    bindings = bindings.bind("SampleList", WDL.Value.Null())
                selected = prepare.inputs["MethylationBed"].eval(bindings, stdlib)
                self.assertIsInstance(selected, WDL.Value.File)
                self.assertEqual(selected.value, legacy_bed or filtered)
                selected_list = prepare.inputs["SampleList"].eval(bindings, stdlib)
                self.assertEqual(selected_list.json, sample_list.get("SampleList"))

    def test_profile_manifest_references_reach_mqtl_as_typed_files(self):
        workflow = WDL.load(str(MQTL)).workflow
        calls = [node for node in workflow.body if isinstance(node, WDL.Conditional)]
        aggregate = next(
            node for conditional in calls for node in conditional.body
            if isinstance(node, WDL.Call) and node.name == "AggregateMethBat"
        )
        reader = next(
            node for conditional in calls for node in conditional.body
            if isinstance(node, WDL.Call) and node.name == "ReadMethBatProfileManifest"
        )
        self.assertIsInstance(reader.inputs["manifest_file"].type, WDL.Type.File)
        for name in ("profile_beds", "region_summaries", "variability_moments", "profile_metadata"):
            with self.subTest(name=name):
                value_type = aggregate.inputs[name].type
                self.assertIsInstance(value_type, WDL.Type.Array)
                self.assertIsInstance(value_type.item_type, WDL.Type.File)


BED_COLUMNS = ("#chr", "start", "end", "phenotype_id")
MOMENT_COLUMNS = (
    "region_id", "chrom", "start", "end", "retained_cpgs", "n_observed",
    "signed_m_mean", "signed_m_variance",
)
LEGACY_MOMENT_COLUMNS = MOMENT_COLUMNS[:6] + ("transformed_mean", "transformed_variance")


class SplitWorkflowLocalizationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tasks = {
            task.name: task
            for wdl in (PROFILE, AGGREGATE, MQTL)
            for task in WDL.load(str(wdl)).tasks
        }

    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix="split methbat test ")
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.localized = {}

    def cloud(self, path):
        uri = f"gs://workspace/inputs/{len(self.localized)}"
        self.localized[uri] = str(path)
        return uri

    def write_rows(self, name, header, rows):
        path = self.root / name
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "wt", newline="") as output:
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        return path

    def run_task(self, name, label, inputs, *, error=None, env=None):
        directory = self.root / label
        directory.mkdir()
        task = self.tasks[name]
        values = WDL.values_from_json(inputs, task.available_inputs, required=task.required_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda file: self.localized.get(file.value, file.value))
        stdlib = CloudGeneratedFiles(directory)
        for declaration in (*task.inputs, *task.postinputs):
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr else WDL.Value.Null()
                values = values.bind(declaration.name, value)

        original_eval = WDL.Expr.Apply._eval

        def map_generated_file(expression, env, library):
            value = original_eval(expression, env, library)
            if (
                isinstance(expression.parent, WDL.Expr.Placeholder)
                and isinstance(value, WDL.Value.File)
                and value.value in library.paths
            ):
                return WDL.Value.File(library.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", map_generated_file):
            command = task.command.eval(values, stdlib).value
        self.assertNotIn("gs://execution-outputs/generated/", command)
        result = subprocess.run(
            ["bash", "-c", command], cwd=directory, env=env, text=True, capture_output=True, timeout=60,
        )
        log = result.stdout + result.stderr
        if error:
            self.assertNotEqual(result.returncode, 0, log)
            self.assertIn(error, log.lower())
        else:
            self.assertEqual(result.returncode, 0, log)
        return directory

    def test_read_profile_manifest_from_localized_file(self):
        fields = ("chromosome", "profile_bed", "region_summary", "variability_moments", "profile_metadata")
        chromosomes = ("chr2", "chr1")
        rows = [
            (chrom, *(f"gs://workspace/{chrom}/{name}.tsv.gz" for name in fields[1:]))
            for chrom in chromosomes
        ]
        manifest = self.write_rows(
            "profiles table's export.tsv", ("entity:chromosome_id", *fields),
            [(f"row-{index}", *row) for index, row in enumerate(rows)],
        )
        inputs = {"manifest_file": self.cloud(manifest), "docker_image": "test-driver-image"}
        output = self.run_task("ReadMethBatProfileManifest", "profile manifest", inputs)
        for column, values in zip(fields, zip(*rows)):
            self.assertEqual((output / f"{column}.list").read_text().splitlines(), list(values))

        missing_column = self.write_rows("missing column.tsv", fields[:-1], [row[:-1] for row in rows])
        self.run_task("ReadMethBatProfileManifest", "missing column", inputs | {
            "manifest_file": self.cloud(missing_column),
        }, error="profile_metadata")
        invalid_path = self.write_rows(
            "invalid uri.tsv", fields, [(rows[0][0], "relative.bed.gz", *rows[0][2:])],
        )
        self.run_task("ReadMethBatProfileManifest", "invalid URI", inputs | {
            "manifest_file": self.cloud(invalid_path),
        }, error="profile_bed")
        self.run_task("ReadMethBatProfileManifest", "unlocalized profile input", inputs | {
            "manifest_file": "gs://workspace/unlocalized.tsv",
        }, error="localiz")
        self.run_task("ReadMethBatProfileManifest", "both profile inputs", inputs | {
            "conflicting_inputs": True,
        }, error="cannot be combined")

    @unittest.skipUnless(shutil.which("Rscript"), "requires R for reading BED headers")
    def test_prepare_uses_supplied_samples_or_all_bed_donors(self):
        rscript_path = shutil.which("Rscript")
        probe = subprocess.run(
            [rscript_path, "--vanilla", "-e", "quit(status = !requireNamespace('data.table', quietly = TRUE))"],
            capture_output=True, timeout=15,
        )
        if probe.returncode:
            self.skipTest("requires data.table for reading BED headers")
        bed = self.write_rows("profile's donor betas.bed.gz", BED_COLUMNS + ("sample_id", "donor2", 'donor"3'), [
            ("chr2", 10, 20, "chr2:10-20", 0.3, 0.5, 0.2),
        ])
        samples = self.write_rows("analysis donor's list.tsv", ("sample_id",), [("donor2",)])
        bin_dir = self.root / "bin"
        bin_dir.mkdir()
        rscript = bin_dir / "Rscript"
        rscript.write_text(f"""#!/usr/bin/env python3
import os
import sys
from pathlib import Path

args = sys.argv[1:]
if "/tmp/PrepareMethylation.R" not in args:
    rscript = {shutil.which("Rscript")!r}
    os.execv(rscript, [rscript, *args])
sample_list = Path(args[args.index("--SampleList") + 1])
Path("passed-samples.tsv").write_bytes(sample_list.read_bytes())
""")
        rscript.chmod(0o755)
        env = os.environ | {"PATH": str(bin_dir) + os.pathsep + os.environ["PATH"]}
        inputs = {
            "MethylationBed": self.cloud(bed),
            "OutputPrefix": "prepared",
            "memory": 8,
            "disk_space": 20,
            "num_threads": 2,
        }
        supplied = self.run_task("PrepareMethylationData", "provided samples", inputs | {
            "SampleList": self.cloud(samples),
        }, env=env)
        self.assertEqual((supplied / "passed-samples.tsv").read_text(), samples.read_text())

        inferred = self.run_task("PrepareMethylationData", "inferred samples", inputs, env=env)
        # Compare how the preparation script reads the inferred IDs and the original BED header.
        plain_bed = self.root / "original.bed"
        with gzip.open(bed, "rb") as handle:
            plain_bed.write_bytes(handle.read())
        subprocess.run(
            [rscript_path, "--vanilla", "-", str(plain_bed), str(inferred / "passed-samples.tsv")],
            input=(
                "args <- commandArgs(trailingOnly = TRUE)\n"
                "expected <- names(data.table::fread(args[[1L]], header = TRUE))[-seq_len(4L)]\n"
                "actual <- data.table::fread(args[[2L]], header = FALSE, colClasses = 'character')[[1L]][-1L]\n"
                "stopifnot(identical(actual, expected))\n"
            ),
            text=True, check=True, timeout=15,
        )
        self.run_task("PrepareMethylationData", "unlocalized profile BED", inputs | {
            "MethylationBed": "gs://workspace/unlocalized.bed.gz",
        }, env=env, error="localiz")
        self.run_task("PrepareMethylationData", "unlocalized sample list", inputs | {
            "SampleList": "gs://workspace/unlocalized.samples.tsv",
        }, env=env, error="localiz")

    def metadata(self, chromosome, label, manifest, donor_count=4, **updates):
        inputs = {
            "manifest_file": manifest,
            "chromosome": chromosome,
            "donor_count": donor_count,
            "min_combined_depth": 4,
            "min_haplotype_depth": 4,
            "min_profile_cpgs": 1,
            "min_shared_cpg_coverage_percent": 80,
            "weighted_profile_image": "test-methbat-image",
            "docker_image": "test-driver-image",
        }
        return self.run_task("WriteProfileMetadata", label, inputs | updates) / "profile_metadata.tsv"

    def test_validate_real_chromosome_metadata_from_localized_files(self):
        chromosomes = ["chr2", "chr10"]
        manifest = self.write_rows(
            "donors manifest's.tsv", ("identifier", "filename"),
            [(f"d{index}", f"gs://pileups/d{index}") for index in range(4)],
        )
        donor_manifest = self.cloud(manifest)
        metadata = [
            self.metadata(chromosome, f"metadata {chromosome}", donor_manifest)
            for chromosome in chromosomes
        ]
        for file in metadata:
            with file.open(newline="") as source:
                [profile] = csv.DictReader(source, delimiter="\t")
            self.assertEqual(profile["manifest_sha256"], hashlib.sha256(manifest.read_bytes()).hexdigest())
            self.assertEqual(profile["moments_scale"], "signed_log2_odds")

        validation = {
            "profile_metadata": [self.cloud(file) for file in metadata],
            "chromosomes": chromosomes,
            "profile_bed_count": 2,
            "region_summary_count": 2,
            "variability_moment_count": 2,
            "docker_image": "test-driver-image",
        }
        output = self.run_task("ValidateMethBatProfileMetadata", "validation", validation)
        self.assertEqual((output / "donor-count.txt").read_text().strip(), "4")
        self.assertEqual(json.loads((output / "legacy-moments.json").read_text()), [False, False])

        with metadata[0].open(newline="") as source:
            header, row = csv.reader(source, delimiter="\t")
        legacy = self.write_rows("old profile metadata.tsv", header[:-1], [row[:-1]])
        mixed = self.run_task("ValidateMethBatProfileMetadata", "mixed scales", validation | {
            "profile_metadata": [self.cloud(legacy), validation["profile_metadata"][1]],
        })
        self.assertEqual(json.loads((mixed / "legacy-moments.json").read_text()), [True, False])
        unknown = self.write_rows("unknown profile metadata.tsv", header, [row[:-1] + ["other_scale"]])
        self.run_task("ValidateMethBatProfileMetadata", "unknown scale", validation | {
            "profile_metadata": [self.cloud(unknown), validation["profile_metadata"][1]],
        }, error="moments_scale")

        self.run_task("ValidateMethBatProfileMetadata", "both modes", validation | {
            "legacy_bed_supplied": True,
        }, error="choose either")

        replacement = self.write_rows(
            "different donors.tsv", ("identifier", "filename"),
            [(f"other{index}", f"gs://pileups/other{index}") for index in range(4)],
        )
        changed_metadata = self.metadata("chr10", "different metadata", self.cloud(replacement))
        self.run_task("ValidateMethBatProfileMetadata", "mismatched roster", validation | {
            "profile_metadata": [validation["profile_metadata"][0], self.cloud(changed_metadata)],
        }, error="manifest")
        self.run_task("ValidateMethBatProfileMetadata", "unlocalized metadata", validation | {
            "profile_metadata": [validation["profile_metadata"][0], "gs://workspace/unlocalized.tsv"],
        }, error="localiz")
        self.run_task("WriteProfileMetadata", "unlocalized manifest", {
            "manifest_file": "gs://workspace/unlocalized.tsv",
            "chromosome": chromosomes[0],
            "donor_count": 4,
            "min_combined_depth": 4,
            "min_haplotype_depth": 4,
            "min_profile_cpgs": 1,
            "min_shared_cpg_coverage_percent": 80,
            "weighted_profile_image": "test-methbat-image",
            "docker_image": "test-driver-image",
        }, error="localiz")

    def test_legacy_moments_are_recomputed_from_localized_betas(self):
        bed = self.write_rows("legacy donor's profile.bed.gz", BED_COLUMNS + ("d1", "d2"), [
            ("chr2", 10, 20, "chr2:10-20", 0.2, 0.8),
            ("chr2", 30, 40, "chr2:30-40", 0, "NA"),
        ])
        legacy_rows = [
            ("chr2:10-20", "chr2", 10, 20, 6, 2, math.log(4), 0),
            ("chr2:30-40", "chr2", 30, 40, 5, 1, math.log(199), "NA"),
        ]
        legacy = self.write_rows("legacy moments.tsv.gz", LEGACY_MOMENT_COLUMNS, legacy_rows)
        inputs = {
            "profile_bed": self.cloud(bed),
            "legacy_moments": self.cloud(legacy),
            "chromosome": "chr2",
            "donor_count": 2,
            "docker_image": "test-driver-image",
        }
        output = self.run_task("RecomputeSignedMethBatMoments", "recomputed", inputs)
        with gzip.open(output / "signed-variability-moments.tsv.gz", "rt") as source:
            moments = csv.DictReader(source, delimiter="\t")
            self.assertEqual(tuple(moments.fieldnames), MOMENT_COLUMNS)
            first, second = moments
        self.assertEqual(first["retained_cpgs"], "6")
        self.assertEqual(first["n_observed"], "2")
        self.assertAlmostEqual(float(first["signed_m_mean"]), 0)
        self.assertAlmostEqual(float(first["signed_m_variance"]), 8)
        self.assertEqual(second["retained_cpgs"], "5")
        self.assertEqual(second["n_observed"], "1")
        self.assertAlmostEqual(float(second["signed_m_mean"]), -math.log2(199))
        self.assertEqual(second["signed_m_variance"], "NA")
        self.run_task("RecomputeSignedMethBatMoments", "unlocalized legacy input", inputs | {
            "legacy_moments": "gs://workspace/unlocalized.tsv",
        }, error="localiz")
        incorrect = self.write_rows("incorrect legacy moments.tsv", LEGACY_MOMENT_COLUMNS, [
            (*legacy_rows[0][:5], 1, *legacy_rows[0][6:]),
            legacy_rows[1],
        ])
        self.run_task("RecomputeSignedMethBatMoments", "old count mismatch", inputs | {
            "legacy_moments": self.cloud(incorrect),
        }, error="observed")

    def profile_shards(self, chromosomes, donors, rows_by_chromosome):
        beds, moments = [], []
        for chromosome, rows in zip(chromosomes, rows_by_chromosome):
            bed_rows, moment_rows = [], []
            for start, stop, samples in rows:
                region = f"{chromosome}:{start}-{stop}"
                observed = [float(sample) for sample in samples if sample != "NA"]
                clipped = [min(0.995, max(0.005, beta)) for beta in observed]
                transformed = [math.log2(beta / (1 - beta)) for beta in clipped]
                bed_rows.append((chromosome, start, stop, region, *samples))
                moment_rows.append((
                    region, chromosome, start, stop, 6, len(transformed),
                    statistics.mean(transformed), statistics.variance(transformed),
                ))
            beds.append(self.write_rows(f"{chromosome} profile's.bed.gz", BED_COLUMNS + donors, bed_rows))
            moments.append(self.write_rows(f"{chromosome} moments.tsv.gz", MOMENT_COLUMNS, moment_rows))
        return beds, moments

    def filter_inputs(self, chromosomes, donors, beds, moments, retained):
        return {
            "profile_beds": [self.cloud(file) for file in beds],
            "variability_moments": [self.cloud(file) for file in moments],
            "chromosomes": chromosomes,
            "donor_count": len(donors),
            "fit_status": "fitted",
            "retained_bed": self.cloud(retained),
            "prefix": "selected regions",
            "docker_image": "test-driver-image",
        }

    def assert_filtered_bed(self, output, donors, expected):
        with gzip.open(output / "selected regions.combined.profile.bed.gz", "rt") as handle:
            header, *rows = csv.reader(handle, delimiter="\t")
        self.assertEqual(header, [*BED_COLUMNS, *donors])
        self.assertEqual([(row[0], int(row[1]), int(row[2])) for row in rows], expected)
        return rows

    def test_filter_donor_matrices_by_exact_retained_intervals(self):
        chromosomes = ["chr2", "chr10"]
        donors = ("d1", "d2", "d3", "d4")
        beds, moments = self.profile_shards(chromosomes, donors, [
            [(1, 101, (0.15, 0.55, "NA", 0.58)), (120, 220, (0.21, 0.30, 0.39, 0.48))],
            [(1, 101, (0.33, 0.45, 0.48, 0.52)), (200, 300, (0.17, 0.50, 0.61, 0.80))],
        ])
        retained = self.write_rows("retained's.bed.gz", BED_COLUMNS, [
            ("chr10", 200, 300, "chr10:200-300"), ("chr2", 1, 101, "chr2:1-101"),
        ])
        inputs = self.filter_inputs(chromosomes, donors, beds, moments, retained)
        output = self.run_task("FilterMethBatCombinedProfiles", "filter", inputs)
        rows = self.assert_filtered_bed(output, donors, [("chr2", 1, 101), ("chr10", 200, 300)])
        with gzip.open(beds[0], "rt") as handle:
            self.assertEqual(rows[0], next(csv.reader(handle.read().splitlines()[1:], delimiter="\t")))
        with gzip.open(beds[1], "rt") as handle:
            self.assertEqual(rows[1], list(csv.reader(handle, delimiter="\t"))[2])

        reordered_profile = self.write_rows("reordered donors.bed.gz", BED_COLUMNS + ("d2", "d1", "d3", "d4"), [
            ("chr10", 1, 101, "chr10:1-101", 0.45, 0.33, 0.48, 0.52),
            ("chr10", 200, 300, "chr10:200-300", 0.50, 0.17, 0.61, 0.80),
        ])
        self.run_task("FilterMethBatCombinedProfiles", "wrong donor order", inputs | {
            "profile_beds": [inputs["profile_beds"][0], self.cloud(reordered_profile)],
        }, error="donor")
        different_coverage = self.write_rows("different coverage.bed.gz", BED_COLUMNS + donors, [
            ("chr10", 1, 101, "chr10:1-101", 0.33, 0.45, 0.48, 0.52),
            ("chr10", 200, 300, "chr10:200-300", 0.17, "NA", 0.61, 0.80),
        ])
        self.run_task("FilterMethBatCombinedProfiles", "mismatched retained donor count", inputs | {
            "profile_beds": [inputs["profile_beds"][0], self.cloud(different_coverage)],
        }, error="observed donor count")
        self.run_task("FilterMethBatCombinedProfiles", "unlocalized profile", inputs | {
            "profile_beds": [inputs["profile_beds"][0], "gs://workspace/unlocalized.bed.gz"],
        }, error="localiz")
        self.run_task("FilterMethBatCombinedProfiles", "unlocalized retained file", inputs | {
            "retained_bed": "gs://workspace/unlocalized.tsv.gz",
        }, error="localiz")

    @unittest.skipUnless(os.environ.get("METHBAT_REAL") == "1", "requires scrapper 1.8.0")
    def test_real_variability_fit_selects_regions_on_both_chromosomes(self):
        chromosomes = ["chr2", "chr10"]
        donors = tuple(f"d{i}" for i in range(200))
        rows_by_chromosome = []
        expected = []
        for index, chromosome in enumerate(chromosomes):
            regions = []
            # Base profile of 200 distinct means per chromosome with finite residual variation.
            for marker in range(200):
                site = index * 200 + marker
                mean = -2.0 + site * 0.01
                variance = (0.08 * abs(mean) + 0.20) * (1 + 0.12 * math.sin(site + 1))
                spread = math.sqrt(variance * 199 / 200)
                low, high = (1 / (1 + 2 ** -(mean + sign * spread)) for sign in (-1, 1))
                start = marker * 1000
                # Calibration rows contribute to the trend but fail the separate donor call-rate cutoff.
                profiles = ((low, high) * 100)[:189] + ("NA",) * 11
                regions.append((start, start + 1000, profiles))
            # Same large variance. One passes the default 95% call-rate threshold, one fails it.
            spread = math.sqrt(1.8 * 199 / 200)
            mean = -1.25 if index == 0 else 0.0
            low, high = (1 / (1 + 2 ** -(mean + sign * spread)) for sign in (-1, 1))
            for marker, failure_count in ((200, 0), (201, 11)):
                start = marker * 1000
                profiles = ((low, high) * 100)[:200 - failure_count] + ("NA",) * failure_count
                regions.append((start, start + 1000, profiles))
                if not failure_count:
                    expected.append((chromosome, start, start + 1000))
            rows_by_chromosome.append(regions)
        beds, moments = self.profile_shards(chromosomes, donors, rows_by_chromosome)
        fitted = self.run_task("FitMethBatVariability", "real fit", {
            "chromosome_moments": [self.cloud(file) for file in moments],
            "chromosome_count": len(chromosomes),
            "donor_count": len(donors),
            "docker_image": "test-methbat-image",
            "preemptible_tries": 0,
        })
        self.assertEqual((fitted / "variability-fit-status.txt").read_text().strip(), "fitted")
        retained = fitted / "variable_regions.bed.gz"
        filtered = self.run_task(
            "FilterMethBatCombinedProfiles", "filter real pass set",
            self.filter_inputs(chromosomes, donors, beds, moments, retained),
        )
        self.assert_filtered_bed(filtered, donors, expected)


if __name__ == "__main__":
    unittest.main()
