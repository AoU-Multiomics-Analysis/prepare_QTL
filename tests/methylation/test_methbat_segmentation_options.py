#!/usr/bin/env python3
"""Check MethBat segmentation inputs and the rendered task arguments."""

from pathlib import Path
import shlex
import tempfile
import unittest
from unittest.mock import patch

import WDL


WORKFLOWS = Path(__file__).resolve().parents[2] / "workflows/methylation"
OPTIONS = {"min_cpgs": (WDL.Type.Int, 20), "target_confidence": (WDL.Type.Float, 0.99)}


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

    def test_calls_forward_both_options(self):
        scatter = next(node for node in self.genomewide.workflow.body if isinstance(node, WDL.Tree.Scatter))
        direct_call = next(node for node in self.chromosome.workflow.body if isinstance(node, WDL.Tree.Call))
        scatter_call = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
        for call in (scatter_call, direct_call):
            for name in OPTIONS:
                with self.subTest(call=call.name, option=name):
                    self.assertIn(name, call.inputs)
                    self.assertEqual(str(call.inputs[name]), name)

    def render_command(self, directory, **overrides):
        manifest_uri = "gs://workspace/manifest.tsv"
        localized_manifest = directory / "localized manifest.tsv"
        localized_manifest.write_text("identifier\tfilename\n")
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
        cases = (({}, (20, 0.99)), ({"min_cpgs": 35, "target_confidence": 0.975}, (35, 0.975)))
        for overrides, expected in cases:
            with self.subTest(overrides=overrides), tempfile.TemporaryDirectory() as directory:
                for name in OPTIONS:
                    self.assertIn(name, {decl.name for decl in self.task.inputs})
                command = self.render_command(Path(directory), **overrides)
                joint_command = command.split("methbat joint-segment \\\n", 1)[1].split("<<'PYTHON'", 1)[0]
                args = shlex.split(joint_command.replace("\\\n", ""))
                for flag, value in zip(("--min-cpgs", "--target-confidence"), expected):
                    self.assertEqual(args.count(flag), 1)
                    self.assertEqual(type(value)(args[args.index(flag) + 1]), value)


if __name__ == "__main__":
    unittest.main()
