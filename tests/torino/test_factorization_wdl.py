"""Check Terra localization before running the R solver."""
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import WDL

sys.path.insert(0, str(Path(__file__).resolve().parent))
from torino_test_support import run_task
from test_factorize import INDEX, STATS

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "workflows/torino/factorization.wdl"


class FactorizationWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(SOURCE.is_file(), "Missing importable Torino factorization workflow")
        self.doc = WDL.load(str(SOURCE))
        self.task, = self.doc.tasks
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        folder = self.root / "donor's $(touch UNSAFE)"
        folder.mkdir()
        self.files = {name: "gs://step3/" + name for name in
                      ["matrix_archive", "gene_index", "filter_stats", "sample_order"]}
        self.paths = {uri: folder / name for name, uri in self.files.items()}
        for key, content in [("gene_index", INDEX), ("filter_stats", STATS),
                             ("sample_order", "NA\nB.1\n")]:
            self.paths[self.files[key]].write_text(content)
        with tarfile.open(self.paths[self.files["matrix_archive"]], "w"):
            pass

    def execute(self, genes=None, missing=None, **overrides):
        work = Path(tempfile.mkdtemp(dir=self.root))
        paths = {uri: path for uri, path in self.paths.items() if uri != missing}
        inputs = dict(self.files, k=2, min_counts=100, gene_ids=genes, docker_image="test:local", **overrides)
        # Run only local checks here. The separate image job exercises the actual R solver.
        with patch.dict(os.environ, TORINO_DOCKER_TEST="0", TORINO_HOME=str(ROOT / "tools/torino")):
            result = run_task(self.task, inputs, paths, work, localize_lists=missing != "generated")
        self.assertFalse((work / "UNSAFE").exists())
        return work, result

    def test_omission_accepts_an_empty_chromosome_and_returns_an_empty_tar(self):
        self.assertNotIn("gene_ids", [item.name for item in self.doc.workflow.required_inputs])
        work, result = self.execute()
        self.assertEqual(result.returncode, 0, result.stderr)
        with tarfile.open(work / "fits.tar") as archive:
            self.assertFalse([m for m in archive if m.isfile()])

    def test_batch_name_is_safe_and_preserves_the_standalone_default(self):
        work, result = self.execute(output_prefix="chr21.batch-000001.")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((work / "chr21.batch-000001.fits.tar").is_file())
        self.assertFalse((work / "fits.tar").exists())
        for prefix in ["../", "foo'$(touch UNSAFE)."]:
            _, result = self.execute(output_prefix=prefix)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Invalid output prefix", result.stderr)

    def test_rejects_empty_unknown_and_injected_gene_selections(self):
        for genes, message in [([], "empty"), (["G"], "absent"),
                               (["A\nB"], "gene"), (["$(touch UNSAFE)"], "gene")]:
            with self.subTest(genes=genes):
                work, result = self.execute(genes)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr.lower())
                self.assertFalse((work / "fits.tar").exists())

    def test_rejects_unlocalized_step3_files_and_generated_gene_list(self):
        for missing in [*self.paths, "generated"]:
            with self.subTest(missing=missing):
                _, result = self.execute(["G"], missing)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("localization", result.stderr.lower())
