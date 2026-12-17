"""End-to-end task checks with shuffled cloud tracks and hand-checked gene coordinates."""
import csv
import gzip
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
import zipfile

import pyBigWig
import WDL

sys.path.insert(0, str(Path(__file__).resolve().parent))
from torino_test_support import run_task
from test_bam_to_bigwig import make_bam

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "workflows/torino/gene_matrices.wdl"
GTF = "gs://reference/annotation.gtf.gz"
GENES = "gs://plan/genes.tsv"
SAMPLES = "gs://plan/samples.txt"
HEADER = "sample_id\tchromosome\tfilename\tbases\tread_ends\n"
ANNOTATION = """## GTF
chr1\tGT\tgene\t8\t10\t.\t-\t.\tgene_id "G2"; gene_name "SAME"; gene_biotype "protein_coding";
chr1\tGT\tgene\t2\t4\t.\t+\t.\tgene_id "G1.2"; gene_name "SAME"; gene_type "protein_coding";
chr1\tGT\texon\t2\t3\t.\t+\t.\tgene_id "G1.2"; gene_type "protein_coding";
chr1\tGT\tgene\t1\t10\t.\t+\t.\tgene_id "L"; gene_type "lncRNA";
chr2\tGT\tgene\t1\t2\t.\t-\t.\tgene_id "G3"; gene_type "protein_coding";
"""


def track(path, data):
    with pyBigWig.open(str(path), "w") as bw:
        bw.addHeader([(name, len(row)) for name, row in data.items()])
        for name, row in data.items():
            bw.addEntries(name, 0, values=[float(x) for x in row], span=1, step=1)


class MatrixTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(SOURCE.is_file(), "Missing chromosome-scattered Torino matrix workflow")
        self.doc = WDL.load(str(SOURCE))
        self.tasks = {t.name: t for t in self.doc.tasks}
        for source in ("prepare_genes.wdl", "bam_to_bigwig.wdl"):
            self.tasks.update({t.name: t for t in WDL.load(str(SOURCE.with_name(source))).tasks})
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        inputs = self.base / "cohort's $(touch INJECTED)"
        inputs.mkdir()
        self.paths = {GTF: inputs / "genes.gtf.gz"}
        with gzip.open(self.paths[GTF], "wt") as handle:
            handle.write(ANNOTATION)
        self.names = ["B.chr2.bw", "A.1.bw", "B.chr1.bw"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        self.summaries = ["gs://cohort/A.1.coverage.tsv", "gs://cohort/B.coverage.tsv"]
        self.paths.update({uri: inputs / Path(uri).name for uri in self.uris + self.summaries})
        self.paths[self.summaries[0]].write_text(HEADER + "A.1\t*\tA.1.bw\t13\t93\n")
        self.paths[self.summaries[1]].write_text(
            HEADER + "B\tchr1\tB.chr1.bw\t10\t45\nB\tchr2\tB.chr2.bw\t3\t63\n")
        track(self.paths[self.uris[0]], {"chr2": [20, 21, 22]})
        track(self.paths[self.uris[1]], {"chr1": [0] * 10, "chr2": [30, 31, 32]})
        track(self.paths[self.uris[2]], {"chr1": list(range(10))})

    def run_stage(self, task, values, *, fail=False, missing=None):
        work = Path(tempfile.mkdtemp(dir=self.base))
        paths = {k: v for k, v in self.paths.items() if k != missing}
        r = run_task(self.tasks[task], values, paths, work, mount=self.base,
                     localize_lists=missing != "generated")
        self.assertFalse((work / "INJECTED").exists())
        if fail or missing:
            self.assertNotEqual(r.returncode, 0, r.stdout)
            if isinstance(fail, str):
                self.assertIn(fail, r.stderr)
            if missing:
                self.assertIn("localization error", r.stderr)
        else:
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        return work

    def prepare(self, gene_biotypes=None):
        if gene_biotypes is None:
            gene_biotypes = next(d.expr.literal.json for d in self.doc.workflow.inputs
                                 if d.name == "gene_biotypes")
            self.assertEqual(gene_biotypes, ["protein_coding", "lncRNA"])
        values = dict(gtf=GTF, chromosomes=["chr2", "chr1"], gene_biotypes=gene_biotypes)
        self.paths[GENES] = self.run_stage("PrepareGenes", values) / "genes.tsv"

    def plan(self, *, fail=False, missing=None, gene_biotypes=None, expected=None, **overrides):
        values = dict(chromosomes=["chr2", "chr1"], sample_ids=["B", "A.1"],
                      track_names=self.names, bigwig_count=len(self.names), reference_count=1)
        values.update(overrides)
        values.setdefault("coverage_summaries", self.summaries if values["bigwig_count"] else [])
        work = self.run_stage("PlanMatrices", values, fail=fail, missing=missing)
        if fail or missing:
            return
        if GENES not in self.paths:
            self.prepare(gene_biotypes)
        self.paths[SAMPLES] = work / "samples.txt"
        self.assertEqual(self.paths[SAMPLES].read_text().splitlines(), values["sample_ids"])

        class Outputs(WDL.StdLib.TaskOutputs):
            def _devirtualize_filename(self, filename):
                return str(work / filename)

        output = next(d for d in self.tasks["PlanMatrices"].outputs if d.name == "track_indices")
        self.indices = output.expr.eval(WDL.Env.Bindings(), Outputs("1.0")).coerce(output.type).json
        self.assertEqual(self.indices, expected or [[0, 1], [2, 1]])

    def build(self, chrom, *, fail=False, missing=None, **overrides):
        indices = self.indices[["chr2", "chr1"].index(chrom)]
        values = dict(chromosome=chrom, gene_table=GENES, sample_list=SAMPLES,
                      tracks=[self.uris[i] for i in indices], flank_bp=1, genes_per_batch=1)
        values.update(overrides)
        return self.run_stage("BuildGeneMatrices", values, fail=fail, missing=missing)

    def read_matrices(self, work, chrom):
        with (work / f"{chrom}.genes.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        with tarfile.open(work / f"{chrom}.matrices.tar") as archive:
            self.assertEqual(archive.getnames(), [row["matrix"] for row in rows])
            return {name: gzip.decompress(archive.extractfile(name).read()).decode().splitlines()
                    for name in archive.getnames()}

    def test_two_chromosomes_across_all_samples(self):
        self.plan(gene_biotypes=["protein_coding"])
        first = self.read_matrices(self.build("chr1"), "chr1")
        self.assertEqual(first, {
            "G1.2.csv.gz": ["Sample_ID,chr1:0,chr1:1,chr1:2,chr1:3,chr1:4", "B,0,1,2,3,4", "A.1,0,0,0,0,0"],
            "G2.csv.gz": ["Sample_ID,chr1:6,chr1:7,chr1:8,chr1:9", "B,6,7,8,9", "A.1,0,0,0,0"]})
        self.assertEqual(self.read_matrices(self.build("chr2"), "chr2"), {
            "G3.csv.gz": ["Sample_ID,chr2:0,chr2:1,chr2:2", "B,20,21,22", "A.1,30,31,32"]})

    def test_default_includes_coding_and_lncRNA_plain_gtf(self):
        self.paths[GTF] = self.base / "annotation.gtf"
        self.paths[GTF].write_text(ANNOTATION)
        self.plan()
        matrices = self.read_matrices(self.build("chr1", flank_bp=0, genes_per_batch=64), "chr1")
        self.assertEqual(set(matrices), {"L.csv.gz", "G1.2.csv.gz", "G2.csv.gz"})
        self.assertEqual(matrices["G1.2.csv.gz"][0], "Sample_ID,chr1:1,chr1:2,chr1:3")
        self.assertEqual(matrices["L.csv.gz"][1], "B,0,1,2,3,4,5,6,7,8,9")

    def test_intervals_crossing_gene_edges_are_clipped(self):
        with pyBigWig.open(str(self.paths[self.uris[2]]), "w") as bw:
            bw.addHeader([("chr1", 10)])
            bw.addEntries(["chr1", "chr1"], [0, 3], ends=[3, 10], values=[2.0, 12.0])
        self.plan()
        matrices = self.read_matrices(self.build("chr1", flank_bp=0), "chr1")
        self.assertEqual(matrices["G1.2.csv.gz"][1], "B,2,2,12")
        self.assertEqual(matrices["G2.csv.gz"][1], "B,12,12,12")

    def sample_coverage(self, *, flank=50, gene_biotypes=None):
        self.prepare(gene_biotypes)
        self.names = ["A.1.bw", "B.bw"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        for sample in ("B", "A.1"):
            bam = self.base / f"{sample}.bam"
            make_bam(bam, records=[(0, 3, 0, "1M"), (2, 2, 0, "1M")] if sample == "B" else None)
            uri = "gs://input/" + bam.name
            self.paths[uri] = bam
            values = dict(bam=uri, sample_id=sample, gene_table=GENES, flank_bp=flank)
            work = self.run_stage("CountReadEnds", values)
            self.assertEqual([p.name for p in (work / "tracks").glob("*.bw")], [sample + ".bw"])
            self.paths[f"gs://cohort/{sample}.coverage.tsv"] = work / f"{sample}.coverage.tsv"
            for track_path in list((work / "tracks").glob("*.bw")) + list((work / "rows").glob("*.zip")):
                self.paths["gs://cohort/" + track_path.name] = track_path

    def test_stage_one_bigwigs_and_default_padding(self):
        self.sample_coverage()
        self.plan(expected=[[1, 0], [1, 0]])
        flank = next(d.expr.literal.value for d in self.doc.workflow.inputs if d.name == "flank_bp")
        self.assertEqual(flank, 50)
        work = self.build("chr1", flank_bp=flank)
        rows = self.read_matrices(work, "chr1")["G2.csv.gz"]
        self.assertEqual(rows[0].split(",")[1:], [f"chr1:{p}" for p in range(24)])
        self.assertEqual([r.split(",")[0] for r in rows[1:]], ["B", "A.1"])
        for row, expected in zip(rows[1:], [{3: 1}, {1: 2, 2: 1, 13: 1, 14: 1}]):
            counts = list(map(int, row.split(",")[1:]))
            self.assertEqual({i: n for i, n in enumerate(counts) if n}, expected)

    def plan_rows(self):
        self.names = ["A.1.chr1.rows.zip", "B.chr2.rows.zip", "B.chr1.rows.zip", "A.1.chr2.rows.zip"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        self.plan(bigwig_count=0, expected=[[1, 3], [2, 0]])

    def test_merged_gene_rows_match_bigwigs_byte_for_byte(self):
        self.sample_coverage(flank=1)
        self.plan(expected=[[1, 0], [1, 0]])
        expected = {chrom: self.build(chrom) for chrom in ("chr1", "chr2")}
        self.assertEqual(self.read_matrices(expected["chr1"], "chr1")["G1.2.csv.gz"][1:],
                         ["B,0,0,0,1,0", "A.1,0,2,1,0,0"])
        self.assertIn("L.csv.gz", self.read_matrices(expected["chr1"], "chr1"))
        for uri in self.uris:
            self.paths[uri].unlink()
        self.plan_rows()
        for chrom in expected:
            merged = self.build(chrom)
            for suffix in (".matrices.tar", ".genes.tsv"):
                self.assertEqual((merged / (chrom + suffix)).read_bytes(),
                                 (expected[chrom] / (chrom + suffix)).read_bytes())
        self.build("chr1", missing=self.uris[0])
        self.build("chr2", missing="generated")

    def test_incompatible_or_corrupt_gene_rows_are_rejected(self):
        self.sample_coverage(flank=1)
        self.plan_rows()
        self.build("chr1", flank_bp=2, fail=True)
        table = self.paths[GENES]
        saved = table.read_text()
        table.write_text(saved.replace("chr1\t1\t4", "chr1\t2\t5"))
        self.build("chr1", fail=True)
        table.write_text(saved)
        path = self.paths[self.uris[2]]
        with zipfile.ZipFile(path) as z:
            rows = {name: z.read(name) for name in z.namelist()}
        for member, value in [("metadata.tsv", rows["metadata.tsv"].replace(b"\tB\t", b"\tX\t")),
                              ("G2.csv", b"B,0\n"), ("G2.csv", b"X,0,0,0,0,0\n"),
                              ("G2.csv", b"B,0,-1,0,0,0\n"), ("G2.csv", None)]:
            with zipfile.ZipFile(path, "w") as z:
                for name, data in {**rows, member: value}.items():
                    if data is not None:
                        z.writestr(name, data)
            self.build("chr1", fail=True)

    def test_expand_coding_only_selection_from_existing_bigwigs(self):
        self.sample_coverage(flank=1, gene_biotypes=["protein_coding"])
        original = self.paths[GENES]
        self.prepare()
        self.plan(expected=[[1, 0], [1, 0]])
        expanded = self.read_matrices(self.build("chr1"), "chr1")
        self.assertIn("L.csv.gz", expanded)

        self.plan_rows()
        self.build("chr1", fail="Missing, unexpected or duplicate gene rows")
        self.paths[GENES] = original
        coding = self.read_matrices(self.build("chr1"), "chr1")
        self.assertEqual(coding, {key: rows for key, rows in expanded.items() if key != "L.csv.gz"})

    def test_same_bigwig_name_with_two_possible_owners(self):
        for owner, scope, other in [("A", "chr1", "A.chr1"), ("A.chr1", "*", "A")]:
            with self.subTest(owner=owner):
                uri = f"gs://cohort/{owner}.coverage.tsv"
                self.paths[uri] = self.base / Path(uri).name
                self.paths[uri].write_text(HEADER + f"{owner}\t{scope}\tA.chr1.bw\t10\t45\n")
                args = dict(track_names=["A.chr1.bw"], bigwig_count=1, chromosomes=["chr1"],
                            coverage_summaries=[uri])
                self.plan(sample_ids=[owner], expected=[[0]], **args)
                self.plan(sample_ids=[other], fail="Coverage summary", **args)

        # Both samples can have distinct genome-wide tracks in the same cohort.
        self.paths["gs://cohort/A.coverage.tsv"].write_text(HEADER + "A\t*\tA.bw\t10\t23\n")
        self.plan(track_names=["A.chr1.bw", "A.bw"], bigwig_count=2, chromosomes=["chr1"],
                  sample_ids=["A", "A.chr1"], expected=[[1, 0]],
                  coverage_summaries=["gs://cohort/A.coverage.tsv", "gs://cohort/A.chr1.coverage.tsv"])

    def test_summary_validation_and_chromosome_subset(self):
        self.plan(sample_ids=["B"], chromosomes=["chr1"], track_names=["B.chr1.bw"],
                  bigwig_count=1, coverage_summaries=self.summaries[1:], expected=[[0]])
        self.plan(coverage_summaries=[], fail="coverage_summaries")
        self.plan(coverage_summaries=[self.summaries[1]] * 2, fail="Duplicate")
        summary = self.paths[self.summaries[1]]
        for bad in ["", HEADER, HEADER + "B\t*\tB.chr1.bw\t10\t45\n",
                    HEADER + "B\tchr1\tB.chr1.bw\t10\t45\n",
                    HEADER + "B\tchr1\tB.chr1.bw\t10\t45\nB\tchr1\tB.chr1.bw\t10\t45\n"]:
            with self.subTest(summary=bad):
                summary.write_text(bad)
                self.plan(fail=True)

    def test_plan_rejects_empty_or_ambiguous_selections(self):
        self.plan(track_names=self.names + [self.names[0]], bigwig_count=4,
                  fail="unique, nonempty coverage filename")
        for overrides in [dict(sample_ids=["B", "B"]), dict(chromosomes=["chr2", "chr2"]),
                          dict(track_names=self.names[:-1], bigwig_count=2),
                          dict(track_names=self.names + ["B.bw"], bigwig_count=4),
                          dict(reference_count=0), dict(reference_count=2),
                          dict(bigwig_count=1), dict(bigwig_count=0), dict(track_names=[], bigwig_count=0)]:
            with self.subTest(overrides=overrides):
                self.plan(fail=True, **overrides)

    def test_localization_errors_in_both_tasks(self):
        self.plan()
        self.plan(missing="generated")
        self.plan(missing=self.summaries[0])
        for missing in (GENES, SAMPLES, self.uris[2], "generated"):
            self.build("chr1", missing=missing)

    def test_inconsistent_or_invalid_tracks_fail(self):
        self.plan()
        self.build("chr1", tracks=[self.uris[1], self.uris[2]], fail=True)
        for data in ({"chr1": [0] * 11}, {"chr1": [0.5] * 10}, {"chr2": [0] * 10},
                     {"chr1": [0] * 10, "chr2": [0] * 3}):
            track(self.paths[self.uris[2]], data)
            self.build("chr1", fail=True)
        with pyBigWig.open(str(self.paths[self.uris[2]]), "w") as bw:
            bw.addHeader([("chr1", 10)])
            bw.addEntries("chr1", 1, values=[1.0] * 9, span=1, step=1)
        self.build("chr1", fail=True)


if __name__ == "__main__":
    unittest.main()
