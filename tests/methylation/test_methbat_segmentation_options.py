#!/usr/bin/env python3
"""Check MethBat segmentation inputs and the rendered task arguments."""

import gzip
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL


WORKFLOWS = Path(__file__).resolve().parents[2] / "workflows/methylation"
OPTIONS = {
    "min_cpgs": (WDL.Type.Int, 20),
    "target_confidence": (WDL.Type.Float, 0.99),
}
ADJACENT_TRACK_OUTPUTS = (
    "adjacent_bedgraph_gz",
    "adjacent_bedgraph_tbi",
    "adjacent_merge_summary_tsv",
    "adjacent_cpg_counts_tsv_gz",
    "adjacent_segmentation_cpg_mask",
)


class CloudGeneratedFiles(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", str(directory))
        self.paths = {}

    def _virtualize_filename(self, filename):
        uri = f"gs://execution-outputs/generated/{Path(filename).name}"
        self.paths[uri] = filename
        return uri


class SegmentationOptionsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chromosome = WDL.load(str(WORKFLOWS / "MethBat_jointseg_bychromosome.wdl"))
        cls.genomewide = WDL.load(str(WORKFLOWS / "MethBat_jointseg_genomewide.wdl"))
        cls.task = next(task for task in cls.chromosome.tasks if task.name == "MethBat_joint_segmentation")

    def test_options_are_typed_and_defaulted_at_both_entry_points(self):
        for node in (self.chromosome.workflow, self.genomewide.workflow, self.task):
            inputs = {decl.name: decl for decl in node.inputs}
            for name, (expected_type, default) in OPTIONS.items():
                with self.subTest(node=node.name, option=name):
                    self.assertIn(name, inputs)
                    self.assertIsInstance(inputs[name].type, expected_type)
                    self.assertFalse(inputs[name].type.optional)
                    self.assertIsNotNone(inputs[name].expr)
                    self.assertEqual(inputs[name].expr.literal.value, default)

    def test_calls_forward_options(self):
        scatter = next(node for node in self.genomewide.workflow.body if isinstance(node, WDL.Tree.Scatter))
        direct_call = next(node for node in self.chromosome.workflow.body if isinstance(node, WDL.Tree.Call))
        scatter_call = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
        for call in (scatter_call, direct_call):
            for name in OPTIONS:
                with self.subTest(call=call.name, option=name):
                    self.assertIn(name, call.inputs)
                    self.assertEqual(str(call.inputs[name]), name)

    def test_chromosome_adjacent_merge_is_opt_in_and_routes_native_track_files(self):
        workflow = self.chromosome.workflow
        inputs = {decl.name: decl for decl in workflow.inputs}
        defaults = {
            "merge_adjacent_segments": (WDL.Type.Boolean, False),
            "adjacent_merge_max_gap_bp": (WDL.Type.Int, 1000),
            "bgzip_and_index": (WDL.Type.Boolean, False),
        }
        self.assertLessEqual(defaults.keys(), inputs.keys())
        for name, (expected_type, expected_default) in defaults.items():
            with self.subTest(input=name):
                self.assertIsInstance(inputs[name].type, expected_type)
                self.assertFalse(inputs[name].type.optional)
                self.assertEqual(inputs[name].expr.literal.value, expected_default)

        calls = {
            call.name: (node, call)
            for node in workflow.body if isinstance(node, WDL.Tree.Conditional)
            for call in node.body if isinstance(call, WDL.Tree.Call)
        }
        values = WDL.values_from_json({
            "chromo": "chr21",
            "merge_adjacent_segments": True,
            "adjacent_merge_max_gap_bp": 350,
            "bgzip_and_index": True,
        }, workflow.available_inputs)
        native_files = {
            "combined_methyl_bedgraph": "gs://synthetic-bucket/combined.bedgraph",
            "asm_bedgraph": "gs://synthetic-bucket/asm.bedgraph",
            "meth_regions_bed": "gs://synthetic-bucket/native-labels.bed",
            "segmentation_cpg_mask": "gs://synthetic-bucket/native-sites.bed.gz",
        }
        for name, path in native_files.items():
            values = values.bind(f"MethBat_joint_segmentation.{name}", WDL.Value.File(path))
        disabled = values.bind("merge_adjacent_segments", inputs["merge_adjacent_segments"].expr.literal)

        with tempfile.TemporaryDirectory() as directory:
            library = CloudGeneratedFiles(Path(directory))
            for track in ("combined_methyl", "asm"):
                with self.subTest(track=track):
                    self.assertIn(f"merge_{track}", calls)
                    gate, call = calls[f"merge_{track}"]
                    self.assertEqual(call.callee.name, "MergeChromosomeFiles")
                    self.assertFalse(gate.expr.eval(disabled, library).value)
                    self.assertTrue(gate.expr.eval(values, library).value)
                    routed_inputs = (
                        "files", "segmentation_cpg_masks", "native_regions_bed", "expected_chromosomes",
                        "merge_adjacent_segments", "adjacent_merge_mode", "adjacent_merge_max_gap_bp",
                        "bgzip_and_index",
                    )
                    arguments = {name: call.inputs[name].eval(values, library) for name in routed_inputs}
                    for name, expected_path in (
                        ("files", native_files[f"{track}_bedgraph"]),
                        ("segmentation_cpg_masks", native_files["segmentation_cpg_mask"]),
                    ):
                        (localized_file,) = arguments[name].value
                        self.assertIsInstance(localized_file, WDL.Value.File)
                        self.assertEqual(localized_file.value, expected_path)
                    labels = arguments["native_regions_bed"]
                    self.assertIsInstance(labels, WDL.Value.File)
                    self.assertEqual(labels.value, native_files["meth_regions_bed"])
                    self.assertEqual(arguments["expected_chromosomes"].json, ["chr21"])
                    self.assertTrue(arguments["merge_adjacent_segments"].value)
                    self.assertEqual(arguments["adjacent_merge_mode"].value, "two_pass")
                    self.assertEqual(arguments["adjacent_merge_max_gap_bp"].value, 350)
                    self.assertTrue(arguments["bgzip_and_index"].value)
                    task_inputs = {decl.name: decl for decl in call.callee.inputs}
                    class_mode = call.inputs.get("merge_methylation_classes",
                                                 task_inputs["merge_methylation_classes"].expr)
                    self.assertEqual(class_mode.eval(values, library).value, track == "combined_methyl")

    def test_chromosome_adjacent_outputs_are_optional_and_leave_native_outputs_available(self):
        workflow_outputs = {decl.name: decl for decl in self.chromosome.workflow.outputs}
        for decl in self.task.outputs:
            with self.subTest(native=decl.name):
                output = workflow_outputs[decl.name]
                self.assertIsInstance(output.type, WDL.Type.File)
                self.assertFalse(output.type.optional)
                self.assertEqual(str(output.expr), f"MethBat_joint_segmentation.{decl.name}")

        for track in ("combined_methyl", "asm"):
            for name in ADJACENT_TRACK_OUTPUTS:
                public_name = f"{track}_{name}"
                with self.subTest(output=public_name):
                    self.assertIn(public_name, workflow_outputs)
                    output = workflow_outputs[public_name]
                    self.assertIsInstance(output.type, WDL.Type.File)
                    self.assertTrue(output.type.optional)
                    if name != "adjacent_segmentation_cpg_mask":
                        self.assertEqual(str(output.expr), f"merge_{track}.{name}")

    def test_genomewide_uses_its_own_adjacent_merge(self):
        workflow = self.genomewide.workflow
        inputs = {decl.name: decl for decl in workflow.inputs}
        self.assertTrue(inputs["merge_adjacent_segments"].expr.literal.value)
        self.assertEqual(inputs["adjacent_merge_mode"].expr.literal.value, "two_pass")
        self.assertEqual(inputs["adjacent_merge_max_gap_bp"].expr.literal.value, 1000)
        scatter = next(node for node in workflow.body if isinstance(node, WDL.Tree.Scatter))
        segmentation = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
        chromosome_merge = segmentation.inputs.get("merge_adjacent_segments")
        if chromosome_merge is not None:
            self.assertFalse(chromosome_merge.literal.value)
        aggregation = next(node for node in workflow.body if isinstance(node, WDL.Tree.Call)
                           and node.name == "merge_chromosomes")
        for name in ("merge_adjacent_segments", "adjacent_merge_mode", "adjacent_merge_max_gap_bp"):
            self.assertEqual(str(aggregation.inputs[name]), name)

    def render_command(self, directory, *, manifest_body="identifier\tfilename\n", **overrides):
        manifest_uri = "gs://workspace/manifest.tsv"
        localized_manifest = directory / "localized manifest.tsv"
        localized_manifest.write_text(manifest_body)
        inputs = {
            "manifest_file": manifest_uri, "prefix": "result", "chromo": "chr21", "threads": 2,
            "mem_gb": 16, "disk_gb": 250, "download_parallelism": 2, "preemptible_tries": 0,
            "condense_bed_labels": False, "enable_nodata_segments": False,
        } | overrides
        values = WDL.values_from_json(inputs, self.task.available_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda file: str(localized_manifest))
        stdlib = CloudGeneratedFiles(directory)
        for declaration in (*self.task.inputs, *self.task.postinputs):
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr is not None else WDL.Value.Null()
                values = values.bind(declaration.name, value)

        original_eval = WDL.Expr.Apply._eval

        def eval_with_generated_file_mapping(expression, env, library):
            value = original_eval(expression, env, library)
            if (isinstance(expression.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in library.paths):
                return WDL.Value.File(library.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", eval_with_generated_file_mapping):
            command = self.task.command.eval(values, stdlib).value

        manifest_args = [path for path in stdlib.paths.values()
                         if Path(path).read_text() == f"{localized_manifest}\n"]
        self.assertEqual(len(manifest_args), 1)
        self.assertIn(f"'{manifest_args[0]}'", command)
        self.assertNotIn(manifest_uri, command)
        self.assertNotIn("gs://execution-outputs/generated/", command)
        return command

    def test_task_renders_default_and_custom_segmentation_arguments(self):
        cases = (({}, (20, 0.99, 0.9)), ({"min_cpgs": 35, "target_confidence": 0.975}, (35, 0.975, 0.9)))
        for overrides, expected in cases:
            with self.subTest(overrides=overrides), tempfile.TemporaryDirectory() as directory:
                for name in OPTIONS:
                    self.assertIn(name, {decl.name for decl in self.task.inputs})
                command = self.render_command(Path(directory), **overrides)
                joint_command = command.split("joint-segment \\\n", 1)[1].split("<<'PYTHON'", 1)[0]
                args = shlex.split(joint_command.replace("\\\n", ""))
                for flag, value in zip(("--min-cpgs", "--target-confidence", "--min-sample-frac"), expected):
                    self.assertEqual(args.count(flag), 1)
                    self.assertEqual(type(value)(args[args.index(flag) + 1]), value)

    def test_optional_median_depth_is_forwarded(self):
        name = "min_cohort_median_depth"
        for node in (self.chromosome.workflow, self.genomewide.workflow, self.task):
            declaration = next((value for value in node.inputs if value.name == name), None)
            self.assertIsNotNone(declaration)
            self.assertIsInstance(declaration.type, WDL.Type.Int)
            self.assertTrue(declaration.type.optional)
        scatter = next(node for node in self.genomewide.workflow.body if isinstance(node, WDL.Tree.Scatter))
        for body in (self.chromosome.workflow.body, scatter.body):
            call = next(node for node in body if isinstance(node, WDL.Tree.Call))
            self.assertEqual(str(call.inputs[name]), name)
    def test_segmentation_mask_is_a_required_file_for_each_chromosome(self):
        for node in (self.chromosome.workflow, self.task):
            mask = next(decl for decl in node.outputs if decl.name == "segmentation_cpg_mask")
            self.assertIsInstance(mask.type, WDL.Type.File)
            self.assertFalse(mask.type.optional)
        masks = next(decl.type for decl in self.genomewide.workflow.outputs
                     if decl.name == "segmentation_cpg_masks")
        self.assertIsInstance(masks, WDL.Type.Array)
        self.assertIsInstance(masks.item_type, WDL.Type.File)
        self.assertFalse(masks.item_type.optional)

    def test_joint_segmentation_exposes_only_segmentation_inputs_and_outputs(self):
        chromosome_outputs = {
            "meth_regions_bed", "combined_methyl_bedgraph", "asm_bedgraph", "jointseg_log",
            "segmentation_cpg_mask",
        }
        chromosome_workflow_outputs = chromosome_outputs | {
            f"{track}_{name}" for track in ("combined_methyl", "asm") for name in ADJACENT_TRACK_OUTPUTS
        }
        genomewide_outputs = {
            "meth_regions_profile_tsv", "meth_regions_bed_gz", "meth_regions_bed_tbi",
            "combined_methyl_bedgraph_gz", "combined_methyl_bedgraph_tbi",
            "asm_bedgraph_gz", "asm_bedgraph_tbi", "jointseg_logs",
            "combined_methyl_adjacent_bedgraph_gz", "combined_methyl_adjacent_bedgraph_tbi",
            "combined_methyl_adjacent_merge_summary_tsv",
            "combined_methyl_adjacent_cpg_counts_tsv_gz", "asm_adjacent_cpg_counts_tsv_gz",
            "asm_adjacent_bedgraph_gz", "asm_adjacent_bedgraph_tbi", "asm_adjacent_merge_summary_tsv",
            "segmentation_cpg_masks", "combined_methyl_adjacent_segmentation_cpg_masks",
            "asm_adjacent_segmentation_cpg_masks",
        }
        for node, outputs in ((self.task, chromosome_outputs),
                              (self.chromosome.workflow, chromosome_workflow_outputs),
                              (self.genomewide.workflow, genomewide_outputs)):
            with self.subTest(node=node.name):
                self.assertEqual({decl.name for decl in node.outputs}, outputs)
                retired_inputs = {
                    "profile_samples", "profile_parallelism", "emit_shared_cpg_mask",
                    "emit_segmentation_presence_mask", "shared_cpg_min_depth", "shared_cpg_min_donor_percent",
                }
                self.assertTrue(retired_inputs.isdisjoint(decl.name for decl in node.inputs))

    def guard_fixture(self, root):
        tools = root / "bin"
        tools.mkdir()
        # Keep the executable names controlled when the tests run in the MethBat image.
        for name in ("bash", "cat", "cut", "date", "du", "env", "gzip", "mkdir", "mktemp", "mv",
                     "python3", "rm", "tee", "tr", "wc", "xargs"):
            (tools / name).symlink_to(shutil.which(name))
        (tools / "awk").symlink_to(shutil.which("gawk") or shutil.which("awk"))

        def stub(name, command):
            path = tools / name
            path.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + command + "\n")
            path.chmod(0o700)

        stub("curl", "exit 1")
        stub("gcloud", "exit 1")
        stub("tabix", r"""
if [[ "$1" == -l ]]; then
    [[ "$2" == gs://fixtures/*.bed.gz ]]
    printf 'chr20\n'
    exit 0
fi
[[ "$1" == -h && "$2" == gs://fixtures/*.bed.gz ]]
printf '%s\t%s\n' "$2" "$3" >> "$FETCH_CALLS"
printf '#chrom\tbegin\tend\tmod_score\ttype\tcov\n'
if [[ "$3" == chr21 ]]; then
    printf 'chr21\t10\t11\t50\tTotal\t4\n'
fi
""")
        stub("methbat_cpg_mask", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat_cpg_mask 3'
    exit 0
fi
[[ "$1" == select && "$8" == --segmentation-presence-output ]]
{
    printf '#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n'
    if [[ "$#" == 15 ]]; then
        [[ "${10}" == --min-median-depth && "${12}" == --output && "${14}" == --bitmap-output ]]
        printf '#cohort_min_median_depth=%s\n' "${11}"
        printf '#chromosome=chr21\n#chrom\tstart\tend\n' > "${13}"
        : > "${15}"
    else
        [[ "$#" == 9 ]]
    fi
    printf '#chrom\tstart\tend\n'
    if [[ "$#" == 9 ]]; then printf 'chr21\t10\t11\n'; fi
} > "$9"
""")
        return stub

    def install_methbat(self, stub, name, version):
        stub(name, f"if [[ \"$1\" == --version ]]; then printf '%s\\n' {shlex.quote(version)}; exit 0; fi\n" + r"""
case "$1" in
    joint-segment)
        printf '#chrom\tstart\tend\tsummary_label\nchr21\t10\t11\tMethylated\n' > output/result.meth_regions.bed
        printf '#chrom\tstart\tend\tscore\nchr21\t10\t11\t0.9\n' > output/result.combined_methyl.bedgraph
        printf '#chrom\tstart\tend\tscore\nchr21\t10\t11\t0.2\n' > output/result.asm.bedgraph
        printf 'segmentation via %s\n' "${0##*/}"
        ;;
    *) exit 1 ;;
esac
""")

    def run_guard_task(self, root, *, manifest_body="identifier\tfilename\nfirst donor\tgs://fixtures/A\n", **overrides):
        command = self.render_command(root, manifest_body=manifest_body, **overrides)
        return subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True, timeout=30,
                              env=os.environ | {"PATH": str(root / "bin"), "FETCH_CALLS": str(root / "fetch.log")})

    def test_repeated_source_prefix_fails_before_fetch(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat", "methbat 0.17.0-7c5e249")
            result = self.run_guard_task(root, manifest_body=(
                "identifier\tfilename\tlabels\r\nfirst donor\tgs://fixtures/A\tlabel\r\n"
                "second donor\tgs://fixtures/A\r\n"
            ))
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("duplicate BED prefix on manifest row 3", result.stdout)
            self.assertIn("first donor and second donor", result.stdout)
            self.assertFalse((root / "fetch.log").exists())

    def test_header_only_staging_fails_before_depth_mask(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat-v0.17.0", "methbat 0.17.0-7c5e249")
            result = self.run_guard_task(root, chromo="21", min_cohort_median_depth=5)
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("no staged combined CpG rows for 21", result.stdout)
            self.assertIn("contig may be absent", result.stdout)
            self.assertFalse((root / "output/result.segmentation_cpg_mask.bed.gz").exists())
            self.assertFalse((root / "output/result.meth_regions.bed").exists())
            self.assertCountEqual((root / "fetch.log").read_text().splitlines(), [
                f"gs://fixtures/A.{track}.bed.gz\t21" for track in ("combined", "hap1", "hap2")
            ])

    def test_positive_input_with_zero_retained_cpgs_writes_empty_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat-v0.17.0", "methbat 0.17.0-7c5e249")
            result = self.run_guard_task(root, min_cohort_median_depth=5)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("no CpGs passed the cohort median depth cutoff on chr21", result.stdout)
            self.assertIn("retained_cpgs=0", result.stdout)
            self.assertEqual((root / "output/result.meth_regions.bed").read_text(), "#chrom\tstart\tend\tsummary_label\n")
            with gzip.open(root / "output/result.segmentation_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n"
                                 "#cohort_min_median_depth=5\n#chrom\tstart\tend\n")

    def test_unfiltered_segmentation_uses_the_named_legacy_binary_without_local_indexes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat", "methbat 1.2.0-7a582da")
            self.install_methbat(stub, "methbat-v0.17.0", "methbat 0.17.0-7c5e249")
            result = self.run_guard_task(root)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("segmentation via methbat-v0.17.0", result.stdout)
            self.assertIn("methbat 0.17.0-7c5e249", result.stdout)
            staging = root / "input_cpg" / "00001"
            self.assertCountEqual([path.name for path in staging.iterdir()], [
                "pileup.combined.bed.gz", "pileup.hap1.bed.gz", "pileup.hap2.bed.gz",
            ])
            for path in staging.iterdir():
                with gzip.open(path, "rt") as handle:
                    self.assertTrue(handle.read().endswith("chr21\t10\t11\t50\tTotal\t4\n"))
            output = root / "output"
            self.assertCountEqual([path.name for path in output.iterdir()], [
                "result.cohort.tsv", "result.jointseg.log", "result.meth_regions.bed",
                "result.combined_methyl.bedgraph", "result.asm.bedgraph", "result.segmentation_cpg_mask.bed.gz",
            ])
            self.assertTrue((output / "result.combined_methyl.bedgraph").read_text().endswith("0.9\n"))
            self.assertTrue((output / "result.asm.bedgraph").read_text().endswith("0.2\n"))

    def test_unfiltered_segmentation_accepts_the_verified_legacy_default_binary(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat", "methbat 0.17.0-7c5e249")
            result = self.run_guard_task(root)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("segmentation via methbat\n", result.stdout)
            self.assertIn("methbat 0.17.0-7c5e249", result.stdout)

    def test_unfiltered_segmentation_rejects_incompatible_executable_versions(self):
        for name, version in (("methbat", "methbat 1.2.0-7a582da"), ("methbat-v0.17.0", "methbat 0.17.01")):
            with self.subTest(name=name, version=version), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                stub = self.guard_fixture(root)
                self.install_methbat(stub, name, version)
                result = self.run_guard_task(root)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("joint segmentation requires MethBat v0.17.0", result.stdout)
                self.assertIn(version, result.stdout)
                self.assertFalse((root / "fetch.log").exists())

    def test_joint_segmentation_requires_a_presence_mask_selector_before_fetch(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stub = self.guard_fixture(root)
            self.install_methbat(stub, "methbat-v0.17.0", "methbat 0.17.0-7c5e249")
            stub("methbat_cpg_mask", "echo 'methbat_cpg_mask 2'")
            result = self.run_guard_task(root)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("CpG mask selector version 3 or later", result.stdout)
            self.assertFalse((root / "fetch.log").exists())

    @unittest.skipUnless(os.environ.get("METHBAT_REAL"), "requires the MethBat image binaries")
    def test_real_image_uses_same_segmentation_with_depth_filter_on_and_off(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            manifest = ["identifier\tfilename"]
            for donor in range(4):
                prefix = root / f"donor{donor}"
                manifest.append(f"donor{donor}\t{prefix}")
                for track, label in (("combined", "Total"), ("hap1", "hap1"), ("hap2", "hap2")):
                    rows = ["#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count\tdiscretized_mod_score"]
                    for start in range(10, 810, 10):
                        modified = 18 if start < 410 else 2
                        rows.append(f"chr21\t{start}\t{start + 1}\t{modified * 5}.0\t{label}\t20\t{modified}\t{20 - modified}\t0.9")
                    bed = Path(f"{prefix}.{track}.bed.gz")
                    with bed.open("wb") as handle:
                        subprocess.run(["bgzip", "-c"], input="\n".join(rows) + "\n", text=True, stdout=handle, check=True)
                    subprocess.run(["tabix", "-p", "bed", str(bed)], check=True)

            bedgraphs = []
            for cutoff in (None, 5):
                work = root / str(cutoff)
                work.mkdir()
                command = self.render_command(work, manifest_body="\n".join(manifest) + "\n", min_cohort_median_depth=cutoff)
                result = subprocess.run(["bash", "-c", command], cwd=work, text=True, capture_output=True, timeout=60)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("methbat-v0.17.0: methbat 0.17.0-", result.stdout)
                if cutoff is not None:
                    self.assertIn("retained_cpgs=80", result.stdout)
                bedgraph = (work / "output/result.combined_methyl.bedgraph").read_text()
                rows = [row for row in bedgraph.splitlines() if row.startswith("chr21\t")]
                self.assertTrue(rows)
                bedgraphs.append(rows)
            self.assertEqual(bedgraphs[0], bedgraphs[1])

    def test_median_depth_filter_applies_to_all_staged_tracks_before_segmentation(self):
        with tempfile.TemporaryDirectory(prefix="methbat filter ") as directory:
            root = Path(directory)
            tools = root / "bin"
            tools.mkdir()
            if gawk := shutil.which("gawk"):
                (tools / "awk").symlink_to(gawk)

            def stub(name, script):
                executable = tools / name
                executable.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + script)
                executable.chmod(0o700)

            stub("curl", "exit 1\n")
            stub("tabix", '[[ "$1" == "-h" && "$3" == "chr21" ]]\ngzip -dc "$2"\n')
            stub("methbat", "exit 99\n")
            stub("methbat-v0.17.0", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat 0.17.0-7c5e249'
    exit 0
fi
[[ "$1" == joint-segment ]]
for path in input_cpg/*/*.bed.gz; do
    gzip -dc "$path" | awk 'BEGIN {FS="\t"} !/^#/ { if ($2 != 20) exit 1; seen++ } END { if (seen != 1) exit 1 }'
done
echo 'verified filtered BED inputs'
""")
            stub("methbat_cpg_mask", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat_cpg_mask 3'
    exit 0
fi
action="$1"
shift
case "$action" in
    select)
        [[ "$1" == --chromosome && "$2" == chr21 && "$3" == --combined-list ]]
        [[ "$5" == --threads && "$6" == 2 && "$7" == --segmentation-presence-output ]]
        [[ "$9" == --min-median-depth && "${10}" == 5 && "${11}" == --output && "${13}" == --bitmap-output ]]
        [[ "$(wc -l < "$4" | tr -d ' ')" == 2 ]]
        while IFS= read -r bed; do
            [[ "$bed" == *.combined.bed.gz && -r "$bed" ]]
        done < "$4"
        printf '#chromosome=chr21\n#chrom\tstart\tend\nchr21\t20\t21\n' > "${12}"
        cp "${12}" "${14}"
        printf '#chromosome=chr21\n#min_sample_percent=90\n#donor_count=2\n#cohort_min_median_depth=5\n#chrom\tstart\tend\nchr21\t20\t21\n' > "$8"
        ;;
    filter)
        [[ "$1" == --chromosome && "$2" == chr21 && "$3" == --bitmap-mask && "$5" == --bed ]]
        grep -q '^chr21' "$4"
        gzip -dc "$6" | awk 'BEGIN {FS="\t"} /^#/ || $2 == 20'
        ;;
    *) exit 1 ;;
esac
""")
            bed = "#chrom\tbegin\tend\tmod_score\ttype\tcov\nchr21\t10\t11\t50\tTotal\t4\nchr21\t20\t21\t50\tTotal\t6\n"
            manifest = "identifier\tfilename\n"
            for donor in ("first donor", "second donor"):
                prefix = root / donor
                manifest += f"{donor}\t{prefix}\n"
                for track in ("combined", "hap1", "hap2"):
                    with gzip.open(f"{prefix}.{track}.bed.gz", "wt") as handle:
                        handle.write(bed)
            command = self.render_command(root, manifest_body=manifest, min_cohort_median_depth=5)
            result = subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True,
                                    env=os.environ | {"PATH": f"{tools}:{os.environ['PATH']}"}, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("verified filtered BED inputs", result.stdout)
            self.assertEqual([path.name for path in (root / "output").glob("*mask*")],
                             ["result.segmentation_cpg_mask.bed.gz"])
            with gzip.open(root / "output/result.segmentation_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#min_sample_percent=90\n#donor_count=2\n"
                                 "#cohort_min_median_depth=5\n#chrom\tstart\tend\nchr21\t20\t21\n")

    def test_required_segmentation_mask_leaves_unfiltered_inputs_intact(self):
        with tempfile.TemporaryDirectory(prefix="methbat segmentation mask ") as directory:
            root = Path(directory)
            tools = root / "bin"
            tools.mkdir()
            if gawk := shutil.which("gawk"):
                (tools / "awk").symlink_to(gawk)

            def stub(name, script):
                executable = tools / name
                executable.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + script)
                executable.chmod(0o700)

            stub("curl", "exit 1\n")
            stub("tabix", '[[ "$1" == "-h" && "$3" == "chr21" ]]\ngzip -dc "$2"\n')
            stub("methbat", "exit 99\n")
            stub("methbat-v0.17.0", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat 0.17.0-7c5e249'
    exit 0
fi
[[ "$1" == joint-segment ]]
for path in input_cpg/*/*.bed.gz; do
    [[ "$(gzip -dc "$path" | grep -c '^chr21')" == 2 ]]
done
echo 'verified unfiltered BED inputs'
""")
            stub("methbat_cpg_mask", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat_cpg_mask 3'
    exit 0
fi
[[ "$#" == 9 && "$1" == select ]]
shift
[[ "$1" == --chromosome && "$2" == chr21 && "$3" == --combined-list ]]
[[ "$5" == --threads && "$7" == --segmentation-presence-output ]]
[[ "$(wc -l < "$4" | tr -d ' ')" == 1 ]]
grep -qE '^input_cpg/.*/pileup.combined.bed.gz$' "$4"
printf '#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n#chrom\tstart\tend\nchr21\t10\t11\nchr21\t20\t21\n' > "$8"
""")
            bed = "#chrom\tbegin\tend\tmod_score\ttype\tcov\nchr21\t10\t11\t50\tTotal\t3\nchr21\t20\t21\t50\tTotal\t6\n"
            prefix = root / "first donor"
            for track in ("combined", "hap1", "hap2"):
                with gzip.open(f"{prefix}.{track}.bed.gz", "wt") as handle:
                    handle.write(bed)
            command = self.render_command(
                root, manifest_body=f"identifier\tfilename\nfirst donor\t{prefix}\n",
            )
            result = subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True,
                                    env=os.environ | {"PATH": f"{tools}:{os.environ['PATH']}"}, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("verified unfiltered BED inputs", result.stdout)
            self.assertEqual([path.name for path in (root / "output").glob("*mask*")],
                             ["result.segmentation_cpg_mask.bed.gz"])
            with gzip.open(root / "output/result.segmentation_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n"
                                 "#chrom\tstart\tend\nchr21\t10\t11\nchr21\t20\t21\n")


if __name__ == "__main__":
    unittest.main()
