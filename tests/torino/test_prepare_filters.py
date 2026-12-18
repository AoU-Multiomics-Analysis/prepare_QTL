"""Check the cohort mask plan before any sample matrices are read."""
import gzip
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

import WDL

sys.path.insert(0, str(Path(__file__).resolve().parent))
from torino_test_support import run_task

SOURCE = Path(__file__).resolve().parents[2] / "workflows/torino/prepare_filters.wdl"
GTF = "gs://reference/full.gtf.gz"
GENES = "gs://reference/genes.tsv"
TPM = "gs://cohort/genes.gene_tpm.gct.gz"
SAMPLES = ["B", "100.10", "NA"]
CHR1 = ("chr1\t10\t210\tG1.2\tTwin\t+\n"
        "chr1\t300\t400\tG2\tG2\t+\n"
        "chr1\t500\t600\tG3\tG3\t+\n")
CHR2 = "chr2\t0\t80\tL\tL\t-\nchr2\t100\t200\tAlt\tAlt\t+\n"


def tpm_matrix(*genes):
    header = f"#1.2\n{len(genes)}\t{len(SAMPLES)}\nName\tDescription\t" + "\t".join(SAMPLES) + "\n"
    return header + "".join(f"{gid}\tgene" + "\t1"*len(SAMPLES) + "\n" for gid in genes)


def annotation():
    # Test data use zero-based, half-open intervals.
    def record(chrom, gid, feature, left, right, strand, kind, tag=""):
        attrs = f'gene_id "{gid}"; gene_name "Twin"; gene_type "{kind}";'
        if tag:
            attrs += f' tag "{tag}"; tag "basic";'
        return f"{chrom}\tGT\t{feature}\t{left+1}\t{right}\t.\t{strand}\t.\t{attrs}\n"

    for gid, a, b in [("G1.2", 10, 210), ("G2", 300, 400), ("G3", 500, 600)]:
        yield record("chr1", gid, "gene", a, b, "+", "protein_coding")
        spans = [(10, 60), (45, 60), (160, 210)] if gid == "G1.2" else [(a, b)]
        for lo, hi in spans:
            yield record("chr1", gid, "exon", lo, hi, "+", "protein_coding", "appris_principal_1")
    # Opposite strand, same symbol. None of these neighbors is in the target table.
    for gid, a, b in [("P1", 90, 111), ("silent", 160, 180), ("outside", 211, 215),
                      ("P2", 392, 400), ("P3", 593, 600)]:
        for feature in ("gene", "exon"):
            yield record("chr1", gid, feature, a, b, "-", "processed_pseudogene")
    yield record("chr1", "P1", "exon", 95, 106, "-", "processed_pseudogene")
    for feature in ("gene", "exon"):
        yield record("chr2", "L", feature, 0, 80, "-", "lncRNA", "appris_principal")
        yield record("chr2", "Alt", feature, 100, 200, "+", "protein_coding", "appris_alternative_1")


class PrepareFilterTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(SOURCE.is_file(), "The upstream filter workflow is missing")
        self.doc = WDL.load(str(SOURCE))
        self.task = self.doc.tasks[0]
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        inputs = self.base / "cohort's $(touch INJECTED)"
        inputs.mkdir()
        self.paths = {uri: inputs / Path(uri).name for uri in [GTF, GENES, TPM]}
        self.paths[GTF].write_bytes(gzip.compress("".join(annotation()).encode()))
        self.paths[GENES].write_text(CHR2 + CHR1)
        self.paths[TPM].write_bytes(gzip.compress(tpm_matrix("P1", "P2", "P3", "outside", "G1.2").encode()))

    def prepare(self, *, missing=None, fail=False, **overrides):
        args = dict(gtf=GTF, gene_table=GENES, sample_ids=SAMPLES, flank_bp=0,
                    gene_tpm=TPM, min_tpm=1.0, min_tpm_samples_pct=100.0)
        args.update(overrides)
        work = Path(tempfile.mkdtemp(dir=self.base))
        paths = {uri: path for uri, path in self.paths.items() if uri != missing}
        result = run_task(self.task, args, paths, work, mount=self.base,
                          missing_list=missing if missing in args else None)
        self.assertFalse((work / "INJECTED").exists())
        if fail or missing:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            if missing:
                self.assertIn("localization error", result.stderr)
            self.assertFalse((work / "torino.filters.zip").exists())
            return
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with zipfile.ZipFile(work / "torino.filters.zip") as z:
            self.plan = {name: json.loads(z.read(name)) for name in z.namelist()}
        return work

    def test_workflow_and_task_require_tpm_and_both_thresholds(self):
        args = dict(gtf=GTF, gene_table=GENES, gene_tpm=TPM, min_tpm=1.0, min_tpm_samples_pct=3.0,
                    flank_bp=50)
        for interface in [self.doc.workflow, self.task]:
            inputs = {d.name: str(d.type) for d in interface.inputs}
            self.assertEqual(inputs["gene_tpm"], "File")
            self.assertEqual(inputs["min_tpm"], "Float")
            self.assertEqual(inputs["min_tpm_samples_pct"], "Float")
            self.assertEqual(inputs["stranded"], "Boolean")
            self.assertFalse(next(d.expr.literal.json for d in interface.inputs if d.name == "stranded"))
            self.assertFalse({"expressed_genes", "use_tpm", "expression_files"}.intersection(inputs))
            WDL.values_from_json(args, interface.available_inputs, interface.required_inputs)
            for missing in ["gene_tpm", "min_tpm", "min_tpm_samples_pct"]:
                with self.subTest(missing=missing), self.assertRaises(WDL.Error.InputError):
                    WDL.values_from_json({k: v for k, v in args.items() if k != missing},
                                         interface.available_inputs, interface.required_inputs)

    def test_plan_masks_and_overlap_boundary_before_count_filter(self):
        work = self.prepare()
        self.assertEqual(self.doc.workflow.name, "TorinoPrepareFilters")
        self.assertEqual((work / "candidate_genes.txt").read_text(), "G1.2\nG3\n")
        self.assertEqual(set(self.plan), {"manifest.json", "chr1.json", "chr2.json"})
        self.assertEqual(self.plan["manifest.json"], {
            "version": 1, "stranded": False, "flank_bp": 0, "sample_ids": SAMPLES,
            "gene_table_sha256": {"chr1": hashlib.sha256(CHR1.encode()).hexdigest(),
                                  "chr2": hashlib.sha256(CHR2.encode()).hexdigest()}})
        self.assertEqual(self.plan["chr1.json"], {
            "G1.2": dict(status="candidate", reference_bases=100, overlap_bases=0, mask=[[65, 136]]),
            "G2": dict(status="excessive_overlap", reference_bases=100, overlap_bases=33, mask=[[367, 400]]),
            "G3": dict(status="candidate", reference_bases=100, overlap_bases=32, mask=[[568, 600]])})
        self.assertEqual(self.plan["chr2.json"], {
            "L": dict(status="not_protein_coding", reference_bases=None, overlap_bases=None, mask=[]),
            "Alt": dict(status="no_principal_exons", reference_bases=None, overlap_bases=None, mask=[])})
        self.prepare(flank_bp=50)
        self.assertEqual(self.plan["manifest.json"]["flank_bp"], 50)
        self.assertEqual(self.plan["chr1.json"]["G1.2"]["mask"], [[65, 136], [186, 240]])

    def test_stranded_plan_only_masks_expressed_neighbors_on_the_target_strand(self):
        # Two opposite-strand targets have the same genomic coordinates. The
        # minus-strand neighbor P2 overlaps the right edge at the 33% cutoff.
        self.paths[GENES].write_text(CHR1 + "chr1\t300\t400\tRev\tRev\t-\n")
        text = "".join(annotation())
        for feature in ("gene", "exon"):
            text += (f'chr1\tGT\t{feature}\t301\t400\t.\t-\t.\t'
                     'gene_id "Rev"; gene_type "protein_coding"; tag "appris_principal";\n'
                     f'chr1\tGT\t{feature}\t301\t306\t.\t+\t.\t'
                     'gene_id "Plus"; gene_type "lncRNA";\n')
        self.paths[GTF].write_text(text)
        self.paths[TPM].write_text(tpm_matrix("P2", "Plus"))
        self.prepare(stranded=False)
        for gid in ("G2", "Rev"):
            self.assertEqual(self.plan["chr1.json"][gid]["mask"], [[300, 331], [367, 400]])
            self.assertEqual(self.plan["chr1.json"][gid]["status"], "excessive_overlap")
        self.prepare(stranded=True)
        self.assertIs(self.plan["manifest.json"]["stranded"], True)
        self.assertEqual(self.plan["manifest.json"]["version"], 2)
        self.assertEqual(self.plan["chr1.json"]["G2"], dict(
            status="candidate", reference_bases=100, overlap_bases=31, mask=[[300, 331]]))
        self.assertEqual(self.plan["chr1.json"]["Rev"], dict(
            status="excessive_overlap", reference_bases=100, overlap_bases=33, mask=[[367, 400]]))

    def test_tpm_counts_only_cohort_columns_with_inclusive_cutoffs(self):
        tpm = ("#1.2\n3\t4\nName\tDescription\textra\tNA\t100.10\tB\n"
               "P1\tx\t0\t0\t1.5\t2\nP2\ty\t5\t0\t1.499\t2\nP3\tz\t0\t1.5\t0\t1.5\n")
        # 60% of the three selected samples requires two. Counting all four would require three.
        args = dict(min_tpm=1.5, min_tpm_samples_pct=60.0)
        self.paths[TPM].write_bytes(gzip.compress(tpm.encode()))
        work = self.prepare(**args)
        self.assertEqual((work / "expressed_genes.txt").read_text().splitlines(), ["P1", "P3"])
        self.assertEqual(self.plan["chr1.json"]["G2"]["mask"], [])
        self.assertEqual(self.plan["chr1.json"]["G3"]["mask"], [[568, 600]])
        self.paths[TPM].write_text(tpm)
        self.assertEqual((work / "torino.filters.zip").read_bytes(),
                         (self.prepare(**args) / "torino.filters.zip").read_bytes())
        for override in [dict(min_tpm=0.0), dict(min_tpm=-1.0),
                         dict(min_tpm_samples_pct=0), dict(min_tpm_samples_pct=-0.1),
                         dict(min_tpm_samples_pct=100.1)]:
            with self.subTest(override=override):
                self.prepare(fail=True, **{**args, **override})
        for before, after in [("100.10", "100.1"), ("extra", "B"), ("1.499", "NaN"),
                              ("P2", "P1"), ("3\t4\n", "2\t4\n")]:
            with self.subTest(before=before):
                self.paths[TPM].write_text(tpm.replace(before, after))
                self.prepare(fail=True, **args)

    def test_omitted_ids_use_all_tpm_columns_and_preserve_literal_names(self):
        input_type = next(d.type for d in self.doc.workflow.inputs if d.name == "sample_ids")
        self.assertTrue(input_type.optional)
        ids = ["other", "NA", "001.20", "B"]
        tpm = ("#1.2\n2\t4\nName\tDescription\tother\tNA\t001.20\tB\n"
               "P1\tx\t1\t1\t1\t1\nP2\tx\t0\t1\t1\t1\n")
        self.paths[TPM].write_bytes(gzip.compress(tpm.encode()))
        args = dict(min_tpm=1.0, min_tpm_samples_pct=100.0)
        inferred = self.prepare(sample_ids=None, **args)
        self.assertEqual(self.plan["manifest.json"]["sample_ids"], ids)
        self.assertEqual((inferred / "expressed_genes.txt").read_text(), "P1\n")
        explicit = self.prepare(sample_ids=ids, **args)
        self.assertEqual((inferred / "torino.filters.zip").read_bytes(),
                         (explicit / "torino.filters.zip").read_bytes())
        self.prepare(sample_ids=None, fail=True, min_tpm=1.0, min_tpm_samples_pct=101.0)
        self.prepare(sample_ids=[], fail=True, **args)
        for bad in ("NA", "", "bad/id"):
            self.paths[TPM].write_text(tpm.replace("other", bad))
            self.prepare(sample_ids=None, fail=True, **args)

    def test_tpm_percent_rounds_up_and_includes_exact_boundary(self):
        self.paths[TPM].write_text(
            "#1.2\n3\t4\nName\tDescription\tA\tB\tC\tD\n"
            "P1\tx\t0\t0\t0\t0\nP2\ty\t1\t0\t0\t0\nP3\tz\t1\t1\t0\t0\n")
        for pct, expected in [(0.1, ["P2", "P3"]), (25.0, ["P2", "P3"]), (25.01, ["P3"])]:
            with self.subTest(pct=pct):
                work = self.prepare(sample_ids=None, min_tpm=1.0, min_tpm_samples_pct=pct)
                self.assertEqual((work / "expressed_genes.txt").read_text().splitlines(), expected)

    def test_gene_list_is_not_a_tpm_matrix(self):
        for content in [b"P1\nP2\n", gzip.compress(b"P1\nP2\n")]:
            self.paths[TPM].write_bytes(content)
            self.prepare(sample_ids=None, fail=True)

    def test_ensembl_versions_do_not_collapse_par_y(self):
        text = "".join(annotation())
        for gid, start in [("ENSG000001.1", 190), ("ENSG000001.1_PAR_Y", 60)]:
            for feature in ("gene", "exon"):
                text += (f'chr1\tGT\t{feature}\t{start+1}\t{start+1}\t.\t+\t.\t'
                         f'gene_id "{gid}"; gene_type "lncRNA";\n')
        self.paths[GTF].write_text(text)
        self.paths[TPM].write_bytes(gzip.compress(tpm_matrix("ENSG000001.7_PAR_Y").encode()))
        work = self.prepare()
        self.assertEqual((work / "expressed_genes.txt").read_text(), "ENSG000001_PAR_Y\n")
        self.assertEqual(self.plan["chr1.json"]["G1.2"]["mask"], [[35, 86]])
        for bad in [("ENSG000001", "ENSG000001.1"), ("unknown",), ("P1", "unknown")]:
            self.paths[TPM].write_text(tpm_matrix(*bad))
            self.prepare(fail=True)

    def test_annotation_and_table_must_match(self):
        for bad in ("", CHR1 + CHR1, CHR1.replace("G1.2", "G1"), CHR1.replace("10\t210", "11\t210"),
                    CHR1.replace("\t+", "\t-"), CHR1.replace("chr1", "../bad")):
            with self.subTest(table=bad):
                self.paths[GENES].write_text(bad)
                self.prepare(fail=True)
        self.paths[GENES].write_text(CHR1)
        text = "".join(annotation())
        self.paths[GTF].write_text(text.replace("exon\t91\t111", "exon\t90\t111"))
        self.prepare(fail=True)

    def test_cohort_and_flank_must_be_valid(self):
        for ids in [[], ["B", "B"], ["B\nA"], [""], ["bad/path"]]:
            self.prepare(sample_ids=ids, fail=True)
        self.prepare(flank_bp=-1, fail=True)

    def test_input_files_and_generated_lists_must_localize(self):
        for missing in [GTF, GENES, TPM, "sample_ids"]:
            with self.subTest(missing=missing):
                self.prepare(missing=missing)
                self.prepare(stranded=True, missing=missing)
        self.prepare(sample_ids=None, missing=TPM)
        self.paths[TPM].unlink()
        self.prepare(missing="unreadable")


if __name__ == "__main__":
    unittest.main()
