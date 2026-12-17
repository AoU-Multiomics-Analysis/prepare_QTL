"""Check gene selection, GTF coordinates and Cromwell file localization."""
import gzip
from pathlib import Path
import sys
import tempfile
import unittest

import WDL

sys.path.insert(0, str(Path(__file__).resolve().parent))
from torino_test_support import run_task


SOURCE = Path(__file__).resolve().parents[2] / "workflows/torino/prepare_genes.wdl"
GTF = "gs://reference/annotation.gtf.gz"
ANNOTATION = """## GTF
chr1\tGT\tgene\t8\t10\t.\t-\t.\tgene_id "G2"; gene_name "SAME"; gene_biotype "protein_coding";
chr1\tGT\tgene\t2\t4\t.\t+\t.\tgene_id "G1.2"; gene_name "SAME"; gene_type "protein_coding";
chr1\tGT\texon\t2\t3\t.\t+\t.\tgene_id "G1.2"; gene_type "protein_coding";
chr1\tGT\tgene\t1\t10\t.\t+\t.\tgene_id "L"; gene_type "lncRNA";
chr2\tGT\tgene\t1\t1\t.\t-\t.\tgene_id "G3"; gene_type "protein_coding";
"""


class PrepareGenesTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(SOURCE.is_file(), "Missing Torino gene preparation workflow")
        self.doc = WDL.load(str(SOURCE))
        self.task = next(t for t in self.doc.tasks if t.name == "PrepareGenes")
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.gtf = self.base / "cohort's $(touch INJECTED) genes.gtf"
        self.gtf.write_text(ANNOTATION)

    def run_genes(self, chromosomes, *, missing=None, error=None, **inputs):
        default = next(d.expr.literal.value for d in self.doc.workflow.inputs
                       if d.name == "protein_coding_only")
        values = dict(gtf=GTF, chromosomes=chromosomes, protein_coding_only=default)
        values.update(inputs)
        work = Path(tempfile.mkdtemp(dir=self.base))
        paths = {} if missing == "gtf" else {GTF: self.gtf}
        result = run_task(self.task, values, paths, work, mount=self.base,
                          localize_lists=missing != "generated")
        self.assertFalse((work / "INJECTED").exists())
        if error:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn(error, result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return (work / "genes.tsv").read_text().splitlines()

    def test_gzip_default_selection_orders_chromosomes_then_coordinates(self):
        self.gtf.write_bytes(gzip.compress(ANNOTATION.encode()))
        self.assertEqual(self.run_genes(["chr2", "chr1"]), [
            "chr2\t0\t1\tG3\tG3\t-",
            "chr1\t1\t4\tG1.2\tSAME\t+",
            "chr1\t7\t10\tG2\tSAME\t-",
        ])

    def test_plain_gtf_can_include_noncoding_genes(self):
        self.assertEqual(self.run_genes(["chr1"], protein_coding_only=False), [
            "chr1\t0\t10\tL\tL\t+",
            "chr1\t1\t4\tG1.2\tSAME\t+",
            "chr1\t7\t10\tG2\tSAME\t-",
        ])

    def test_unresolved_files_and_missing_gtf(self):
        for missing in ("gtf", "generated"):
            with self.subTest(missing=missing):
                self.run_genes(["chr1"], missing=missing, error="localization error")
        self.gtf.unlink()
        self.run_genes(["chr1"], error="localization error")

    def test_invalid_or_missing_chromosomes(self):
        for chromosomes in ([], ["chr1", "chr1"], ["chr1\nchr2"], ["../chr1"], [""]):
            with self.subTest(chromosomes=chromosomes):
                self.run_genes(chromosomes, error="chromosome")
        self.run_genes(["chr1", "chr9"], error="No matching gene features on chr9")

    def test_duplicate_gene_ids_and_invalid_strands(self):
        self.gtf.write_text(ANNOTATION.replace('"G3"', '"G1.2"'))
        self.run_genes(["chr2", "chr1"], error="duplicate gene_id")
        self.gtf.write_text(ANNOTATION.replace("\t-\t", "\t.\t"))
        self.run_genes(["chr1"], error="strand")


if __name__ == "__main__":
    unittest.main()
