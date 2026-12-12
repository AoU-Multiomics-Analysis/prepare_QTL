"""Exercise blood deconvolution tasks with Terra-style file localization."""

import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL

from test_methbat_profile_segments import CloudGeneratedFiles


ROOT = Path(__file__).resolve().parents[2]
DESCRIPTOR = ROOT / "workflows/methylation/MethBat_deconvolve_blood.wdl"


class BloodDeconvolutionTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="methbat-blood-test-")
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.localized = {}
        self.assertTrue(DESCRIPTOR.is_file(), "Missing blood deconvolution workflow")
        document = WDL.load(str(DESCRIPTOR))
        self.workflow = document.workflow
        self.tasks = {task.name: task for task in document.tasks}
        self.atlas = self.root / "input atlas's.tsv"
        self.atlas.write_text(
            "chr\tstart\tend\tB-cells EPIC\tCD4T-cells EPIC\tLiver\n"
            "chr1\t10\t11\t0.7\t0.3\t0.9\n"
        )

    def cloud(self, file, object_name="input"):
        uri = f"gs://workspace/inputs/{len(self.localized)}/{object_name}"
        self.localized[uri] = str(file)
        return uri

    def run_task(self, name, label, inputs, *, error=None):
        directory = self.root / label
        directory.mkdir()
        task = self.tasks[name]
        values = WDL.values_from_json(
            {"docker_image": "test-image", **inputs}, task.available_inputs, required=task.required_inputs
        )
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
            ["bash", "-c", command],
            cwd=directory,
            env=os.environ | {"PATH": f"{self.bin}:{os.environ['PATH']}"},
            capture_output=True,
            text=True,
            timeout=30,
        )
        log = result.stdout + result.stderr
        if error:
            self.assertNotEqual(result.returncode, 0, log)
            self.assertIn(error, log.lower())
        else:
            self.assertEqual(result.returncode, 0, log)
            self.assertIn("stage=", log)
        return directory

    def sample_manifest(self, label, sample_id, bed_uri):
        manifest = self.root / f"{label} sample's.tsv"
        manifest.write_text(f"sample_id\tfile_path\n{sample_id}\t{bed_uri}\n")
        return self.cloud(manifest, "sample.tsv")

    def run_sample_workflow(self, label, sample_id, pileup, **options):
        bed_uri = self.cloud(pileup, "sample.combined.bed.gz" if pileup.suffix == ".gz" else "sample.combined.bed")
        workflow_inputs = {
            "atlas_regions": self.cloud(self.atlas),
            "sample_manifest": self.sample_manifest(label, sample_id, bed_uri),
            "docker_image": "test-image",
            **options,
        }
        values = WDL.values_from_json(
            workflow_inputs, self.workflow.available_inputs, required=self.workflow.required_inputs
        )
        stdlib = CloudGeneratedFiles(self.root)
        for declaration in self.workflow.inputs:
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib).coerce(declaration.type)
                values = values.bind(declaration.name, value)

        for node in self.workflow.body:
            if isinstance(node, WDL.Tree.Decl):
                value = node.expr.eval(values, stdlib).coerce(node.type)
                if node.name == "combined_bed":
                    self.assertIsInstance(value, WDL.Value.File)
                    self.assertEqual(value.value, bed_uri)
                values = values.bind(node.name, value)
                continue

            self.assertIsInstance(node, WDL.Tree.Call)
            inputs = {name: expression.eval(values, stdlib).json for name, expression in node.inputs.items()}
            task_dir = self.run_task(node.callee.name, f"{label}-{node.name}", inputs)
            output_library = CloudGeneratedFiles(task_dir)
            output_library.paths.update({path.name: str(path) for path in task_dir.iterdir() if path.is_file()})
            for output in node.callee.outputs:
                value = output.expr.eval(WDL.Env.Bindings(), output_library).coerce(output.type)
                if isinstance(value, WDL.Value.File):
                    path = task_dir / value.value
                    self.assertTrue(path.is_file(), path)
                    value = WDL.Value.File(self.cloud(path, path.name))
                values = values.bind(f"{node.name}.{output.name}", value)

        return {
            output.name: Path(self.localized[output.expr.eval(values, stdlib).coerce(output.type).value])
            for output in self.workflow.outputs
        }

    def install_methbat_fixture(self):
        executable = self.bin / "methbat-v0.17.0"
        executable.write_text(
            """#!/usr/bin/env python3
import argparse
import gzip
import json
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("command", choices=["deconvolve"])
parser.add_argument("--input-prefix", required=True)
parser.add_argument("--atlas-regions", required=True)
parser.add_argument("--output-estimate", required=True)
args = parser.parse_args()
prefix = Path(args.input_prefix)
assert not list(prefix.parent.glob("*.hap*.bed*"))
assert not list(prefix.parent.glob("*.tbi"))
plain = Path(str(prefix) + ".combined.bed")
compressed = Path(str(prefix) + ".combined.bed.gz")
assert plain.is_file() != compressed.is_file()
data = plain.read_text() if plain.is_file() else gzip.open(compressed, "rt").read()
weight = float(data)
labels = Path(args.atlas_regions).read_text().splitlines()[0].split("\\t")[3:]
assert labels == ["B-cells EPIC", "CD4T-cells EPIC"], labels
Path(args.output_estimate).write_text(json.dumps({
    "metrics": {
        "normalized_fraction": {labels[1]: 1 - weight, labels[0]: weight},
        "nnls_raw_fraction": {labels[1]: 2 * (1 - weight), labels[0]: 2 * weight},
    }
}))
"""
        )
        executable.chmod(0o755)

    def test_sample_workflow_localizes_manifest_pileup_and_prepared_atlas(self):
        self.install_methbat_fixture()
        plain = self.root / "read pileup's.bed"
        plain.write_text("0.75\n")
        compressed = self.root / "read pileup's.bed.gz"
        with gzip.open(compressed, "wt") as stream:
            stream.write("0.25\n")

        for label, sample_id, pileup, expected in (
            ("plain", ".sample 'two' $sample_id & (replicate)", plain, [0.75, 0.25]),
            ("gzip", "sample_1", compressed, [0.25, 0.75]),
        ):
            with self.subTest(pileup=pileup):
                result = self.run_sample_workflow(
                    label, sample_id, pileup, cell_types=["B-cells EPIC", "CD4T-cells EPIC"]
                )
                self.assertEqual(
                    result["fitted_atlas"].read_text().splitlines(),
                    ["chr\tstart\tend\tB-cells EPIC\tCD4T-cells EPIC", "chr1\t10\t11\t0.7\t0.3"],
                )
                self.assertIn("nnls_raw_fraction", json.loads(result["donor_estimate"].read_text())["metrics"])
                with result["cell_fractions"].open(newline="") as stream:
                    rows = list(csv.reader(stream, delimiter="\t"))
                self.assertEqual(len(rows), 2)
                self.assertEqual(rows[0], ["donor_id", "B-cells EPIC", "CD4T-cells EPIC"])
                self.assertEqual(rows[1][0], sample_id)
                self.assertEqual(list(map(float, rows[1][1:])), expected)

    def test_rejects_invalid_sample_manifests(self):
        header = "sample_id\tfile_path\n"
        bed_uri = "gs://workspace/inputs/sample.combined.bed.gz"
        cases = {
            "wrong_header": f"donor_id\tbed\nsample\t{bed_uri}\n",
            "missing_sample": header,
            "multiple_samples": f"{header}one\t{bed_uri}\ntwo\t{bed_uri}\n",
            "blank_id": f"{header} \t{bed_uri}\n",
            "extra_column": f"{header}sample\t{bed_uri}\tunexpected\n",
            "relative_path": f"{header}sample\tsample.combined.bed.gz\n",
            "no_object": f"{header}sample\tgs://workspace/\n",
            "bad_suffix": f"{header}sample\t{bed_uri}.tbi\n",
        }
        for label, contents in cases.items():
            with self.subTest(case=label):
                manifest = self.root / f"{label}.tsv"
                manifest.write_text(contents)
                self.run_task("PrepareBloodInputs", label, {
                    "sample_manifest": self.cloud(manifest, "sample.tsv"),
                    "atlas_regions": self.cloud(self.atlas),
                }, error="error")

    def test_omitted_cell_types_preserve_atlas(self):
        bed_uri = "gs://workspace/inputs/sample.combined.bed.gz"
        output = self.run_task("PrepareBloodInputs", "all-cell-types", {
            "atlas_regions": self.cloud(self.atlas),
            "sample_manifest": self.sample_manifest("all-cell-types", "sample_1", bed_uri),
        })
        self.assertEqual((output / "atlas.tsv").read_text().splitlines(), self.atlas.read_text().splitlines())

    def test_unresolved_uris_are_reported_as_localization_errors(self):
        missing = "gs://workspace/inputs/not-localized"
        bed_uri = "gs://workspace/inputs/sample.combined.bed.gz"
        self.run_task("PrepareBloodInputs", "unresolved-manifest", {
            "sample_manifest": missing,
            "atlas_regions": self.cloud(self.atlas),
        }, error="localiz")
        self.run_task("PrepareBloodInputs", "unresolved-atlas", {
            "sample_manifest": self.sample_manifest("unresolved-atlas", "sample_1", bed_uri),
            "atlas_regions": missing,
        }, error="localiz")
        self.run_task("DeconvolveBloodSample", "unresolved-pileup", {
            "atlas_regions": self.cloud(self.atlas),
            "sample_id": "sample_1",
            "combined_bed": bed_uri,
        }, error="localiz")

    @unittest.skipUnless(os.environ.get("METHBAT_REAL") == "1", "requires the published MethBat image")
    def test_real_methbat_fits_known_mixture_from_combined_pileup(self):
        atlas_rows = ["chr\tstart\tend\tA\tB"]
        pileup = self.root / "mixture.combined.bed.gz"
        with gzip.open(pileup, "wt") as stream:
            stream.write("#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count"
                         "\tdiscretized_mod_score\n")
            for marker in range(20):
                start = 10 + 100 * marker
                pure_a = int(marker % 2 == 0)
                atlas_rows.append(f"chr1\t{start}\t{start + 20}\t{pure_a}\t{1 - pure_a}")
                modified = 15 if pure_a else 5
                for position in range(start + 1, start + 20, 4):
                    stream.write(f"chr1\t{position}\t{position + 1}\t{modified * 5}.0\tTotal"
                                 f"\t20\t{modified}\t{20 - modified}\t0.9\n")
        self.atlas.write_text("\n".join(atlas_rows) + "\n")
        result = self.run_sample_workflow("real-methbat", "synthetic", pileup)
        with result["cell_fractions"].open(newline="") as stream:
            estimated = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(estimated), 1)
        self.assertAlmostEqual(float(estimated[0]["A"]), 0.75, delta=0.05)
        self.assertAlmostEqual(float(estimated[0]["B"]), 0.25, delta=0.05)


if __name__ == "__main__":
    unittest.main()
