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
chr1\tGT\tgene\t4\t5\t.\t+\t.\tgene_id "M"; gene_type "miRNA"; gene_biotype "protein_coding";
chr1\tGT\tgene\t6\t9\t.\t-\t.\tgene_id "P"; gene_biotype "processed_pseudogene";
chr1\tGT\tgene\t9\t9\t.\t+\t.\tgene_id "U";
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
        default = next(d.expr.literal.json for d in self.doc.workflow.inputs if d.name == "gene_biotypes")
        self.assertEqual(default, ["protein_coding", "lncRNA"])
        values = dict(gtf=GTF, chromosomes=chromosomes, gene_biotypes=default)
        values.update(inputs)
        work = Path(tempfile.mkdtemp(dir=self.base))
        paths = {} if missing == "gtf" else {GTF: self.gtf}
        result = run_task(self.task, values, paths, work, mount=self.base,
                          missing_list=missing if missing in ("chromosomes", "gene_biotypes") else None)
        self.assertFalse((work / "INJECTED").exists())
        if error:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn(error, result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.log = result.stdout
        return (work / "genes.tsv").read_text().splitlines()

    def test_gzip_default_selection_orders_chromosomes_then_coordinates(self):
        self.gtf.write_bytes(gzip.compress(ANNOTATION.encode()))
        self.assertEqual(self.run_genes(["chr2", "chr1"]), [
            "chr2\t0\t1\tG3\tG3\t-",
            "chr1\t0\t10\tL\tL\t+",
            "chr1\t1\t4\tG1.2\tSAME\t+",
            "chr1\t7\t10\tG2\tSAME\t-",
        ])
        self.assertIn("gene_biotype=protein_coding genes=3", self.log)
        self.assertIn("gene_biotype=lncRNA genes=1", self.log)

    def test_coding_only_matches_original_table(self):
        self.assertEqual(self.run_genes(["chr1"], gene_biotypes=["protein_coding"]), [
            "chr1\t1\t4\tG1.2\tSAME\t+",
            "chr1\t7\t10\tG2\tSAME\t-",
        ])

    def test_custom_biotypes_use_gene_type_then_gene_biotype(self):
        self.assertEqual(self.run_genes(["chr1"], gene_biotypes=["processed_pseudogene", "miRNA"]), [
            "chr1\t3\t5\tM\tM\t+",
            "chr1\t5\t9\tP\tP\t-",
        ])
        self.run_genes(["chr1"], gene_biotypes=["lncRNA", "lincRNA"])
        self.assertIn("gene_biotype=lincRNA genes=0", self.log)
        self.run_genes(["chr1"], gene_biotypes=["lncrna"], error="No matching gene features on chr1")

    def test_all_genes_includes_untyped_records(self):
        rows = self.run_genes(["chr1"], gene_biotypes=["*"])
        self.assertEqual([row.split("\t")[3] for row in rows], ["L", "G1.2", "M", "P", "G2", "U"])

    def test_invalid_biotype_list(self):
        for labels in ([], [""], [" "], ["lncRNA", "lncRNA"], ["*", "lncRNA"],
                       ["protein_coding\nlncRNA"], ["lncRNA'$(touch INJECTED)"]):
            with self.subTest(labels=labels):
                self.run_genes(["chr1"], gene_biotypes=labels, error="biotype")

    def test_unresolved_files_and_missing_gtf(self):
        for missing in ("gtf", "chromosomes", "gene_biotypes"):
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
