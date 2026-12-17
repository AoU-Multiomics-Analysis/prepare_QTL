"""Render WDL commands after simulated GCS localization. No network or Docker."""

from contextlib import ExitStack
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL

from tools.phaser.local_inputs import local_file

WDL_PATH = Path(__file__).resolve().parents[2] / "workflows/expression/phaser.wdl"


class TaskLibrary(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", write_dir=str(directory))
        self.generated = {}

    def _virtualize_filename(self, filename):
        uri = "gs://example/call-SelectGenotypes/" + Path(filename).name
        self.generated[uri] = filename
        return uri


class Localization(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tasks = {t.name: t for t in WDL.load(str(WDL_PATH)).tasks}

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def render(self, task_name, files, **values):
        task = self.tasks[task_name]
        cloud = {key: f"gs://example/{key}" for key in files}
        localized = {}
        for key, uri in cloud.items():
            self.assertIsInstance(task.available_inputs[key].type, WDL.Type.File)
            path = self.root / f"{key} ' \" $(touch UNEXPECTED) $HOME"
            path.write_text("synthetic")
            localized[uri] = str(path)
        inputs = WDL.values_from_json({**values, **cloud}, task.available_inputs)
        inputs = WDL.Value.rewrite_env_paths(inputs, lambda f: localized[f.value])
        library = TaskLibrary(self.root)
        with ExitStack() as mapping:
            # Cromwell maps incoming Files on lookup. The sample list is a new
            # File that needs a second mapping after the placeholder evaluates.
            if task_name == "SelectGenotypes":
                (writer,) = [
                    part.expr
                    for part in task.command.parts
                    if isinstance(part, WDL.Expr.Placeholder)
                    and "write_lines" in str(part.expr)
                ]
                generated = writer.eval(inputs, library)
                self.assertIsInstance(generated, WDL.Value.File)
                self.assertIn(generated.value, library.generated)
                mapped = WDL.Value.rewrite_paths(
                    generated, lambda f: library.generated[f.value]
                )
                mapping.enter_context(patch.object(writer, "eval", return_value=mapped))
                files = {**files, "sample_list": "--samples-file"}
                cloud["sample_list"] = generated.value
                localized[generated.value] = mapped.value
            command = task.command.eval(inputs, library).value
        self.assertNotIn("gs://", command)
        # Capture exact argv after shell parsing without running the sequencing tools.
        stub = "python3() { printf '%s\\0' \"$@\" > arguments; }\n"
        subprocess.run(
            ["bash", "-c", stub + command],
            cwd=self.root,
            check=True,
            capture_output=True,
        )
        self.assertFalse((self.root / "UNEXPECTED").exists())
        script, *argv = (self.root / "arguments").read_text().rstrip("\0").split("\0")
        self.assertTrue(script.startswith("/opt/phaser/"))
        self.assertEqual(len(argv) % 2, 0)
        args = dict(zip(argv[::2], argv[1::2]))
        for key, flag in files.items():
            self.assertEqual(args[flag], localized[cloud[key]])
            self.assertTrue(local_file(args[flag], key).is_file())
            with self.assertRaisesRegex(SystemExit, "Localization error"):
                local_file(cloud[key], key)
        return args

    def test_cohort_task(self):
        args = self.render(
            "SelectGenotypes",
            {"cohort_vcf": "--vcf", "cohort_index": "--index"},
            sample_ids=["SECOND", "FIRST"],
            pass_only=True,
        )
        self.assertEqual(
            Path(args["--samples-file"]).read_text().splitlines(), ["SECOND", "FIRST"]
        )
        self.assertEqual(args["--sample-count"], "2")

    def test_phaser_task(self):
        required = {key: "--" + key for key in ("bam", "bai", "vcf", "tbi")}
        optional = {
            "exclude_bed": "--exclude-bed",
            "count_exclude_bed": "--count-exclude-bed",
        }
        common = dict(
            vcf_sample="SECOND",
            min_baseq=10,
            min_mapq=255,
            threads=1,
            paired_end=True,
            pass_only=False,
        )
        args = self.render(
            "RunPhaser",
            required,
            bam_sample=None,
            exclude_bed=None,
            count_exclude_bed=None,
            **common,
        )
        self.assertFalse({"--bam-sample", *optional.values()}.intersection(args))
        sample = "RNA'$(touch UNEXPECTED)'"
        args = self.render(
            "RunPhaser", {**required, **optional}, bam_sample=sample, **common
        )
        self.assertEqual(args["--bam-sample"], sample)
        self.assertEqual(args["--pass-only"], "0")


if __name__ == "__main__":
    unittest.main()
