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

    def test_no_file_writes_at_workflow_scope(self):
        for path in (MQTL, AGGREGATE):
            with self.subTest(workflow=path.name):
                document = WDL.load(str(path))
                self.assertEqual(document.wdl_version, "1.0")
                pending = [document.workflow]
                while pending:
                    node = pending.pop()
                    if isinstance(node, WDL.Expr.Apply):
                        self.assertFalse(node.function_name.startswith("write_"), node.pos)
                    pending.extend(node.children)

    def test_mqtl_requires_manifest_and_analysis_donor_call_rate(self):
        workflow = WDL.load(str(MQTL)).workflow
        for name, value_type in (
            ("MethBatProfileManifest", WDL.Type.File),
            ("MethBatMinDonorCallPercent", WDL.Type.Int),
        ):
            with self.subTest(name=name):
                self.assertIn(name, workflow.required_inputs)
                self.assertIsInstance(workflow.required_inputs[name].type, value_type)
        for name in (
            "MethylationBed", "MethBatProfileBeds", "MethBatRegionSummaries",
            "MethBatVariabilityMoments", "MethBatProfileMetadata", "MethBatChromosomes",
            "MissingnessThreshold",
        ):
            self.assertNotIn(name, workflow.available_inputs)
        sample_list = workflow.available_inputs["SampleList"].type
        self.assertIsInstance(sample_list, WDL.Type.File)
        self.assertTrue(sample_list.optional)

    def test_mqtl_routes_the_sample_list_to_combined_profile_filtering(self):
        workflow = WDL.load(str(MQTL)).workflow
        calls = {node.name: node for node in workflow.body if isinstance(node, WDL.Call)}
        aggregate = calls["AggregateMethBat"]
        prepare = calls["PrepareMethylationData"]
        self.assertNotIn("SampleList", prepare.inputs)
        self.assertNotIn("MissingnessThreshold", prepare.inputs)
        standard_inputs = {
            "MethBatProfileManifest": "gs://workspace/profiles.tsv",
            "MethBatMinDonorCallPercent": 90,
            "OutputPrefix": "test",
            "memory": 8,
            "disk_space": 20,
            "num_threads": 2,
        }
        filtered_bed = "gs://workspace/filtered-profile.bed.gz"
        stdlib = WDL.StdLib.Base("1.0")
        for sample_list in (None, "gs://workspace/samples.tsv"):
            bindings = WDL.values_from_json(
                standard_inputs | ({"SampleList": sample_list} if sample_list else {}),
                workflow.available_inputs,
                required=workflow.required_inputs,
            )
            if sample_list is None:
                bindings = bindings.bind("SampleList", WDL.Value.Null())
            bindings = bindings.bind("AggregateMethBat.combined_bed", WDL.Value.File(filtered_bed))
            analysis_sample_list = aggregate.inputs["sample_list"].eval(bindings, stdlib)
            self.assertIsInstance(analysis_sample_list, WDL.Value.File if sample_list else WDL.Value.Null)
            self.assertEqual(analysis_sample_list.json, sample_list)
            self.assertEqual(aggregate.inputs["min_donor_call_percent"].eval(bindings, stdlib).value, 90)
            self.assertEqual(prepare.inputs["MethylationBed"].eval(bindings, stdlib).value, filtered_bed)

    def test_profile_manifest_references_reach_mqtl_as_typed_files(self):
        workflow = WDL.load(str(MQTL)).workflow
        calls = {node.name: node for node in workflow.body if isinstance(node, WDL.Call)}
        aggregate = calls["AggregateMethBat"]
        reader = calls["ReadMethBatProfileManifest"]
        self.assertIsInstance(reader.inputs["manifest_file"].type, WDL.Type.File)
        for name in ("profile_beds", "region_summaries", "variability_moments", "profile_metadata"):
            with self.subTest(name=name):
                value_type = aggregate.inputs[name].type
                self.assertIsInstance(value_type, WDL.Type.Array)
                self.assertIsInstance(value_type.item_type, WDL.Type.File)

    def test_regenie_exports_default_on_and_can_all_be_skipped(self):
        workflow = WDL.load(str(MQTL)).workflow
        stdlib = WDL.StdLib.Base("1.0")
        for name, value_type, default in (
            ("PrepareRegeniePhenotypes", WDL.Type.Boolean, True),
            ("RegeniePhenotypesPerFile", WDL.Type.Int, 100),
        ):
            with self.subTest(name=name):
                declaration = workflow.available_inputs[name]
                self.assertNotIn(name, workflow.required_inputs)
                self.assertIsInstance(declaration.type, value_type)
                self.assertEqual(declaration.expr.eval(WDL.Env.Bindings(), stdlib).json, default)
        export_names = {f"Export{mode}Regenie" for mode in ("Int", "Scaled", "Raw")}
        call_names = {node.name for node in workflow.body if isinstance(node, WDL.Call)}
        self.assertTrue(export_names.isdisjoint(call_names))
        gate, = [
            node for node in workflow.body
            if isinstance(node, WDL.Conditional)
            and any(isinstance(call, WDL.Call) and call.name in export_names for call in node.body)
        ]
        self.assertEqual({node.name for node in gate.body if isinstance(node, WDL.Call)}, export_names)
        for enabled in (False, True):
            values = WDL.Env.Bindings().bind("PrepareRegeniePhenotypes", WDL.Value.Boolean(enabled))
            self.assertEqual(gate.expr.eval(values, stdlib).json, enabled)

        outputs = {declaration.name: declaration for declaration in workflow.outputs}
        for mode in ("Int", "Scaled", "Raw"):
            with self.subTest(mode=mode):
                phenotypes = outputs[f"{mode}RegeniePhenotypes"]
                self.assertIsInstance(phenotypes.type, WDL.Type.Array)
                self.assertIsInstance(phenotypes.type.item_type, WDL.Type.File)
                self.assertFalse(phenotypes.type.optional)
                bindings = WDL.Env.Bindings().bind(f"Export{mode}Regenie.Phenotypes", WDL.Value.Null())
                self.assertEqual(phenotypes.expr.eval(bindings, stdlib).json, [])
                shard = WDL.Value.File("gs://workspace/regenie-phenotypes.tsv")
                enabled = bindings.bind(f"Export{mode}Regenie.Phenotypes", WDL.Value.Array(WDL.Type.File(), [shard]))
                self.assertEqual(phenotypes.expr.eval(enabled, stdlib).json, [shard.value])
                for suffix in ("Covariates", "TraitMap", "Batches", "ExcludedSamples", "Log"):
                    file_type = outputs[f"{mode}Regenie{suffix}"].type
                    self.assertIsInstance(file_type, WDL.Type.File)
                    self.assertTrue(file_type.optional)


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

    @unittest.skipUnless(shutil.which("Rscript"), "requires R for reading BED headers")
    def test_prepare_infers_analysis_donors_from_filtered_bed(self):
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
assert args[args.index("--MissingnessThreshold") + 1] == "100"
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

    def fit_statistics(self, moments, candidates):
        rows = []
        for shard in moments:
            with gzip.open(shard, "rt", newline="") as source:
                reader = csv.reader(source, delimiter="\t")
                next(reader)
                for row in reader:
                    candidate = int(row[0] in candidates)
                    rows.append((*row, candidate, candidate, 1, "passed" if candidate else "below_cutoff"))
        columns = MOMENT_COLUMNS + ("variability_passed", "passed", "donor_call_rate_passed", "status")
        return self.write_rows("fit statistics.tsv.gz", columns, rows)

    def filter_inputs(self, chromosomes, donors, beds, moments, retained, fit_statistics, *, cutoff=0):
        return {
            "profile_beds": [self.cloud(file) for file in beds],
            "variability_moments": [self.cloud(file) for file in moments],
            "chromosomes": chromosomes,
            "donor_count": len(donors),
            "fit_status": "fitted",
            "retained_bed": self.cloud(retained),
            "fit_statistics": self.cloud(fit_statistics),
            "min_donor_call_percent": cutoff,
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
        fit_statistics = self.fit_statistics(moments, {"chr2:1-101", "chr10:200-300"})
        inputs = self.filter_inputs(chromosomes, donors, beds, moments, retained, fit_statistics)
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

        self.run_task("FilterMethBatCombinedProfiles", "unlocalized fit statistics", inputs | {
            "fit_statistics": "gs://workspace/unlocalized.tsv.gz",
        }, error="localiz")

    def test_filter_applies_inclusive_call_rate_after_donor_selection(self):
        chromosomes = ["chr2", "chr10"]
        donors = ("d1", "d2", "d3", "d4", "d5")
        beds, moments = self.profile_shards(chromosomes, donors, [
            [(1, 101, (0.15, "NA", "NA", 0.58, "NA")), (120, 220, (0.21, "NA", 0.39, "NA", 0.48))],
            [(1, 101, (0.33, 0.45, 0.48, 0.52, 0.64)), (200, 300, (0.17, 0.50, 0.61, 0.80, 0.82))],
        ])
        candidates = [
            ("chr2", 1, 101, "chr2:1-101"),
            ("chr2", 120, 220, "chr2:120-220"),
            ("chr10", 200, 300, "chr10:200-300"),
        ]
        retained = self.write_rows("variance candidates.bed.gz", BED_COLUMNS, candidates)
        fit_statistics = self.fit_statistics(moments, {row[3] for row in candidates})
        sample_list = self.write_rows(
            "analysis donor's list.tsv", ("SampleID",), [("d4.meth_region_stats",), ("d2",)],
        )
        inputs = self.filter_inputs(chromosomes, donors, beds, moments, retained, fit_statistics, cutoff=50)
        inputs["sample_list"] = self.cloud(sample_list)
        output = self.run_task("FilterMethBatCombinedProfiles", "donor selection", inputs)

        # The first region passes with 1/2 selected donors despite only 2/5 profiled donors.
        # The second region fails with 0/2 selected donors despite 3/5 profiled donors.
        rows = self.assert_filtered_bed(output, ("d4", "d2"), [("chr2", 1, 101), ("chr10", 200, 300)])
        self.assertEqual([row[4:] for row in rows], [["0.58", "NA"], ["0.8", "0.5"]])
        with gzip.open(output / "selected regions.retained-regions.bed.gz", "rt", newline="") as source:
            header, *rows = csv.reader(source, delimiter="\t")
            self.assertEqual(header, list(BED_COLUMNS))
            self.assertEqual([row[3] for row in rows], ["chr2:1-101", "chr10:200-300"])
        with gzip.open(output / "selected regions.variability.tsv.gz", "rt", newline="") as source:
            rows = list(csv.DictReader(source, delimiter="\t"))
        observed = {
            row["region_id"]: (
                row["n_observed"], row["analysis_n_observed"], row["analysis_donor_count"],
                row["donor_call_rate_passed"], row["passed"], row["status"],
            ) for row in rows
        }
        self.assertEqual(observed, {
            "chr2:1-101": ("2", "1", "2", "1", "1", "passed"),
            "chr2:120-220": ("3", "0", "2", "0", "0", "below_donor_call_rate"),
            "chr10:1-101": ("5", "NA", "2", "NA", "0", "below_cutoff"),
            "chr10:200-300": ("5", "2", "2", "1", "1", "passed"),
        })
        self.run_task("FilterMethBatCombinedProfiles", "unlocalized sample list", inputs | {
            "sample_list": "gs://workspace/unlocalized.samples.tsv",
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
            # Same large variance. One passes a 95% call-rate threshold, one fails it.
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
            "min_donor_call_percent": 0,
            "docker_image": "test-methbat-image",
            "preemptible_tries": 0,
        })
        self.assertEqual((fitted / "variability-fit-status.txt").read_text().strip(), "fitted")
        retained = fitted / "variable_regions.bed.gz"
        filtered = self.run_task(
            "FilterMethBatCombinedProfiles", "filter real pass set",
            self.filter_inputs(
                chromosomes, donors, beds, moments, retained, fitted / "variability.tsv.gz", cutoff=95,
            ),
        )
        self.assert_filtered_bed(filtered, donors, expected)


if __name__ == "__main__":
    unittest.main()
