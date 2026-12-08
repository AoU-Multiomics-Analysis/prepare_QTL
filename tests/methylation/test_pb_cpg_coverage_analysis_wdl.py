"""Check the CpG figure workflow contract and both File localization boundaries."""

import json
from pathlib import Path
import subprocess
import tempfile
import unittest

import WDL


ROOT = Path(__file__).resolve().parents[2]
DESCRIPTOR = ROOT / "workflows/methylation/PbCpgCoverageAnalysis.wdl"
COHORT = DESCRIPTOR.parent / "PbCpgDownsampleCohort.wdl"
OUTPUTS = {
    "coverage_calibration_pdf", "coverage_calibration_png", "methylation_circos_pdf",
    "donor_score_histogram_pdf", "retention_tradeoff_pdf", "specificity_pdf", "achieved_depth_pdf",
    "panel_a", "panel_b", "full_depth_sites", "full_depth_donor_means",
    "arm_coverage", "arm_specificity",
    "donor_score_histogram", "pooled_specificity", "run_status", "settings",
}
FIGURE_OUTPUT_PATHS = {
    "coverage_calibration_pdf": "analysis/coverage_calibration.pdf",
    "coverage_calibration_png": "analysis/coverage_calibration.png",
    "methylation_circos_pdf": "analysis/methylation_circos.pdf",
    "donor_score_histogram_pdf": "analysis/donor_score_histogram.pdf",
    "specificity_pdf": "analysis/specificity.pdf",
    "full_depth_sites": "analysis/full_depth_sites.tsv",
    "full_depth_donor_means": "analysis/full_depth_donor_means.tsv",
    "donor_score_histogram": "analysis/donor_score_histogram.tsv",
    "pooled_specificity": "analysis/pooled_specificity.tsv",
}
CLI = "/opt/mitochondrial-cpg-coverage/analyze_cohort.py"
PLOT = "/opt/mitochondrial-cpg-coverage/scripts/plot_cohort.R"


class LocalWriter(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename


class CloudWriter(LocalWriter):
    """Return a cloud File for command-time writers, as in managed Cromwell."""

    def __init__(self, directory):
        super().__init__("1.0", write_dir=directory)
        self.generated = {}

    def _virtualize_filename(self, filename):
        uri = "gs://execution-bucket/analysis/" + Path(filename).name
        self.generated[uri] = filename
        return uri


class CoverageAnalysisWdlTest(unittest.TestCase):
    def load_descriptor(self):
        self.assertTrue(DESCRIPTOR.is_file(), "The standalone coverage analysis WDL is missing")
        return WDL.load(str(DESCRIPTOR))

    def test_typed_inputs_and_workflow_outputs(self):
        descriptor = self.load_descriptor()
        task, = descriptor.tasks
        self.assertEqual(descriptor.wdl_version, "1.0")
        self.assertIsInstance(task.available_inputs["cpg_calls"].type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["run_manifests"].type.item_type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["sample_ids"].type.item_type, WDL.Type.String)
        for declaration_list in (task.outputs, descriptor.workflow.outputs):
            self.assertEqual({decl.name for decl in declaration_list}, OUTPUTS)
            self.assertTrue(all(isinstance(decl.type, WDL.Type.File) for decl in declaration_list))
        for scope in (descriptor.workflow, task):
            boundary = scope.available_inputs["boundary_exclude_bp"]
            self.assertIsInstance(boundary.type, WDL.Type.Int)
            self.assertEqual(boundary.expr.literal.value, 500)
        calls = [node for node in descriptor.workflow.body if isinstance(node, WDL.Tree.Call)]
        call, = calls
        self.assertEqual(str(call.inputs["cpg_calls"]), "cpg_calls")
        self.assertEqual(str(call.inputs["run_manifests"]), "run_manifests")
        self.assertEqual(str(call.inputs["boundary_exclude_bp"]), "boundary_exclude_bp")

    def test_latest_figure_files_are_collected_and_forwarded(self):
        descriptor = self.load_descriptor()
        task, = descriptor.tasks
        task_outputs = {output.name: output.expr for output in task.outputs}
        standalone_outputs = {output.name: output.expr for output in descriptor.workflow.outputs}
        cohort = WDL.load(str(COHORT)).workflow
        cohort_outputs = {output.name: output.expr for output in cohort.outputs}
        for name, path in FIGURE_OUTPUT_PATHS.items():
            with self.subTest(output=name):
                self.assertEqual(task_outputs[name].literal.value, path)
                expected_expression = f"AnalyzeCpGCoverage.{name}"
                self.assertEqual(str(standalone_outputs[name]), expected_expression)
                self.assertEqual(str(cohort_outputs[f"analysis_{name}"]), expected_expression)

    def test_cohort_analysis_is_optional_and_uses_the_merged_calls(self):
        self.load_descriptor()
        workflow = WDL.load(str(COHORT)).workflow
        conditional, = [node for node in workflow.body if isinstance(node, WDL.Tree.Conditional)]
        self.assertEqual(str(conditional.expr), "defined(coverage_analysis_image)")
        analysis, = conditional.body
        self.assertEqual(str(analysis.inputs["cpg_calls"]), "MergeCpGCalls.cpg_calls")
        self.assertEqual(str(analysis.inputs["run_manifests"]), "downsample.run_manifest")
        self.assertEqual(str(analysis.inputs["sample_ids"]), "sample_id")
        boundary = workflow.available_inputs["coverage_analysis_boundary_exclude_bp"]
        self.assertIsInstance(boundary.type, WDL.Type.Int)
        self.assertEqual(boundary.expr.literal.value, 500)
        self.assertEqual(
            str(analysis.inputs["boundary_exclude_bp"]), "coverage_analysis_boundary_exclude_bp",
        )
        analysis_outputs = [output for output in workflow.outputs if output.name.startswith("analysis_")]
        self.assertEqual({output.name for output in analysis_outputs}, {
            "analysis_" + name for name in OUTPUTS
        })
        self.assertTrue(all(output.type.optional for output in analysis_outputs))

    def run_localized(self, root, sample_ids, manifest_uris, *, localize_calls=True, localize_manifests=True):
        task, = self.load_descriptor().tasks
        call_uri = "gs://inputs-bucket/downsampling/submission/cpg_calls.tsv.gz"
        local_calls = root / "local call's $`;table.tsv.gz"
        local_calls.write_bytes(b"fixture\n")
        local_manifests = [root / f"sample {index}'s $`;manifest.tsv"
                           for index in range(len(manifest_uris))]
        for manifest in local_manifests:
            manifest.touch()
        values = {
            "cpg_calls": call_uri,
            "sample_ids": sample_ids,
            "run_manifests": manifest_uris,
            "docker_image": "fixture:1",
            "target_depth": 8,
        }
        if sample_ids:
            values["boundary_exclude_bp"] = 0
        incoming = WDL.values_from_json(values, task.available_inputs)
        writer = LocalWriter("1.0", write_dir=str(root))
        for decl in task.inputs:
            if not incoming.has_binding(decl.name) and decl.expr is not None:
                incoming = incoming.bind(decl.name, decl.expr.eval(incoming, writer))
        local_paths = {call_uri: str(local_calls)} if localize_calls else {}
        if localize_manifests:
            local_paths.update(zip(manifest_uris, map(str, local_manifests), strict=True))
        localized = WDL.Value.rewrite_env_paths(incoming, lambda file: local_paths.get(file.value, file.value))

        cloud_writer = CloudWriter(str(root))
        generated_lists = []
        for part in task.command.parts:
            if isinstance(part, WDL.Expr.Placeholder) and "write_lines" in str(part.expr):
                generated = part.expr.eval(localized, cloud_writer)
                self.assertIsInstance(generated, WDL.Value.File)
                local_file = WDL.Value.rewrite_paths(
                    generated, lambda file: cloud_writer.generated[file.value]
                )
                generated_lists.append(Path(local_file.value).read_text().splitlines())
        self.assertCountEqual(generated_lists, [sample_ids, [
            local_paths.get(uri, uri) for uri in manifest_uris
        ]])

        # Run the rendered shell with real quoting and checks. Stub the expensive analysis
        # commands to record their actual arguments and contents of the localized lists.
        command = task.command.eval(localized, writer).value
        setup = f"""
python3() {{ command python3 -c '
import json, pathlib, sys
args = sys.argv[1:]
assert args[0] == {json.dumps(CLI)}
capture = {{"args": args}}
for key in ("--sample-ids-file", "--run-manifests-file"):
    if key in args:
        capture[key] = pathlib.Path(args[args.index(key) + 1]).read_text().splitlines()
pathlib.Path("python.json").write_text(json.dumps(capture))
' "$@"; }}
Rscript() {{ printf '%s\\n' "$@" > r_args.txt; }}
"""
        result = subprocess.run(
            ["bash", "-c", setup + command], cwd=root, capture_output=True, text=True, check=False,
        )
        return result, local_calls, local_manifests

    def test_localized_paths_and_generated_lists_reach_the_cli(self):
        for sample_ids, manifest_uris in (
            ([], []),
            (["donor1", "donor2"], ["gs://inputs/m1.tsv", "gs://inputs/m2.tsv"]),
        ):
            with self.subTest(sample_ids=sample_ids), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                result, local_calls, local_manifests = self.run_localized(root, sample_ids, manifest_uris)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                captured = json.loads((root / "python.json").read_text())
                args = captured["args"]
                self.assertEqual(args[args.index("--calls") + 1], str(local_calls))
                self.assertEqual(args[args.index("--target-depth") + 1], "8")
                boundary_index = args.index("--boundary-exclude-bp")
                self.assertEqual(args[boundary_index + 1], "0" if sample_ids else "500")
                self.assertNotIn("gs://", json.dumps(captured))
                if sample_ids:
                    self.assertEqual(captured["--sample-ids-file"], sample_ids)
                    self.assertEqual(captured["--run-manifests-file"], list(map(str, local_manifests)))
                else:
                    self.assertNotIn("--sample-ids-file", args)
                    self.assertNotIn("--run-manifests-file", args)
                self.assertEqual(
                    (root / "r_args.txt").read_text().splitlines(), ["--vanilla", PLOT, "analysis"],
                )

    def test_unresolved_files_and_unpaired_metadata_fail_before_analysis(self):
        cases = (
            ([], [], False, True, "localization"),
            (["donor1"], ["gs://inputs/m1.tsv"], True, False, "localization"),
            (["donor1"], [], True, True, "same length"),
        )
        for ids, uris, calls_local, manifests_local, expected in cases:
            with self.subTest(expected=expected), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                result, _, _ = self.run_localized(
                    root, ids, uris, localize_calls=calls_local, localize_manifests=manifests_local,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertFalse((root / "python.json").exists())


if __name__ == "__main__":
    unittest.main()
