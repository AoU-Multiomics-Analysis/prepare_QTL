"""Exercise blood deconvolution tasks with Terra-style file localization."""

import csv
from glob import glob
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
        self.tasks = {task.name: task for task in WDL.load(str(DESCRIPTOR)).tasks}
        self.atlas = self.root / "input atlas's.tsv"
        self.atlas.write_text(
            "chr\tstart\tend\tB-cells EPIC\tCD4T-cells EPIC\tLiver\n"
            "chr1\t10\t11\t0.7\t0.3\t0.9\n"
        )

    def cloud(self, file):
        uri = f"gs://workspace/inputs/{len(self.localized)}"
        self.localized[uri] = str(file)
        return uri

    def run_task(self, name, label, inputs, *, error=None):
        directory = self.root / label
        directory.mkdir()
        task = self.tasks[name]
        values = WDL.values_from_json({"docker_image": "test-image", **inputs}, task.available_inputs)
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

    def test_atlas_batch_and_merge_localize_all_inputs(self):
        self.install_methbat_fixture()
        donors = [".donor_2", "donor_1"]
        prepared = self.run_task("PrepareBloodAtlas", "prepared", {
            "atlas_regions": self.cloud(self.atlas),
            "cell_types": ["B-cells EPIC", "CD4T-cells EPIC"],
            "donor_ids": donors,
        })
        atlas = prepared / "atlas.tsv"
        self.assertEqual(
            atlas.read_text().splitlines(),
            ["chr\tstart\tend\tB-cells EPIC\tCD4T-cells EPIC", "chr1\t10\t11\t0.7\t0.3"],
        )
        bed = self.root / "read pileup's.bed"
        bed.write_text("0.75\n")
        compressed_bed = self.root / "read pileup's.bed.gz"
        with gzip.open(compressed_bed, "wt") as stream:
            stream.write("0.25\n")
        batches = []
        for index, (donor, pileup) in enumerate(zip(donors, [bed, compressed_bed])):
            output = self.run_task("DeconvolveBloodBatch", f"batch-{index}", {
                "atlas_regions": self.cloud(atlas),
                "donor_ids": [donor],
                "combined_beds": [self.cloud(pileup)],
            })
            # Match the task's standard glob, which excludes leading-dot paths.
            estimates = glob(str(output / "estimates" / "*.json"))
            self.assertEqual(len(estimates), 1)
            self.assertIn("nnls_raw_fraction", json.loads(Path(estimates[0]).read_text())["metrics"])
            batches.append(self.cloud(output / "fractions.tsv"))

        merged = self.run_task("MergeBloodFractions", "merge", {
            "donor_ids": donors,
            "fraction_shards": batches,
        })
        with (merged / "cell_fractions.tsv").open(newline="") as stream:
            rows = list(csv.reader(stream, delimiter="\t"))
        self.assertEqual(rows[0], ["donor_id", "B-cells EPIC", "CD4T-cells EPIC"])
        self.assertEqual([row[0] for row in rows[1:]], donors)
        self.assertEqual([list(map(float, row[1:])) for row in rows[1:]], [[0.75, 0.25], [0.25, 0.75]])

    def test_omitted_cell_types_preserve_atlas(self):
        output = self.run_task("PrepareBloodAtlas", "all-cell-types", {
            "atlas_regions": self.cloud(self.atlas),
            "donor_ids": ["donor_1"],
        })
        self.assertEqual((output / "atlas.tsv").read_text().splitlines(), self.atlas.read_text().splitlines())

    def test_unresolved_uris_are_reported_as_localization_errors(self):
        missing = "gs://workspace/inputs/not-localized"
        donor_ids = ["donor_1"]
        self.run_task("PrepareBloodAtlas", "unresolved-atlas", {
            "atlas_regions": missing,
            "donor_ids": donor_ids,
        }, error="localiz")
        self.run_task("DeconvolveBloodBatch", "unresolved-pileup", {
            "atlas_regions": self.cloud(self.atlas),
            "donor_ids": donor_ids,
            "combined_beds": [missing],
        }, error="localiz")
        self.run_task("MergeBloodFractions", "unresolved-shard", {
            "donor_ids": donor_ids,
            "fraction_shards": [missing],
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
        output = self.run_task("DeconvolveBloodBatch", "real-batch", {
            "atlas_regions": self.cloud(self.atlas),
            "donor_ids": ["synthetic"],
            "combined_beds": [self.cloud(pileup)],
        })
        with (output / "fractions.tsv").open(newline="") as stream:
            estimated = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(estimated), 1)
        self.assertAlmostEqual(float(estimated[0]["A"]), 0.75, delta=0.05)
        self.assertAlmostEqual(float(estimated[0]["B"]), 0.25, delta=0.05)


if __name__ == "__main__":
    unittest.main()
