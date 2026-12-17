"""Exercise the rendered Terra task on a tiny RNA-seq BAM, locally or in CI."""
import csv
import hashlib
import struct
import sys
from pathlib import Path
import subprocess
import tempfile
import unittest
import zipfile

import pyBigWig
import pysam
import WDL


sys.path.insert(0, str(Path(__file__).resolve().parent))
from torino_test_support import run_task

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "workflows/torino/bam_to_bigwig.wdl"
URI = "gs://fixture/input.bam"
SIZES = {"chr1": 24, "chrY": 8, "chr2": 10}


def make_bam(path, sort_order="coordinate", records=None):
    header = {"HD": {"VN": "1.6", "SO": sort_order},
              "SQ": [{"SN": c, "LN": n} for c, n in SIZES.items()]}
    if records is None:
        # Zero-based coordinates. A reverse 2M5N3M at 4 ends at position 13.
        records = [
            (0, 1, 0, "3M"), (0, 1, 1024, "3M"), (0, 2, 256, "2M"),
            (0, 4, 16, "2M5N3M"), (0, 14, 0, "2M4N2M"),
            (2, 0, 0, "1M"), (2, 7, 16, "3M"),
        ]
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (ref, pos, flag, cigar) in enumerate(records):
            read = pysam.AlignedSegment()
            read.query_name = f"read{i}"
            read.reference_id = ref
            read.reference_start = pos
            read.flag = flag
            read.cigarstring = cigar
            read.query_sequence = "A" * read.infer_query_length()
            out.write(read)


class CoverageTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(SOURCE.is_file(), "Missing Torino BAM-to-bigWig workflow")
        self.doc = WDL.load(str(SOURCE))
        self.task = self.doc.tasks[0]
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.bam = self.base / "donor's $(touch INJECTED) sample.bam"
        make_bam(self.bam)
        self.table = self.base / "genes.tsv"
        self.table.write_text("chr1\t1\t4\tG1\tG\t+\nchrY\t1\t4\tGY\tY\t-\nchr2\t1\t4\tG2\tH\t-\n")

    def execute(self, chromosomes=(), sample="S1", missing=None, table=None, flank=1):
        values = {"sample_id": sample, "bam": URI, "chromosomes": list(chromosomes),
                  "gene_table": "gs://reference/genes.tsv", "flank_bp": flank}
        paths = {} if missing == "bam" else {URI: self.bam}
        if missing != "table":
            paths[values["gene_table"]] = table or self.table
        self.work = Path(tempfile.mkdtemp(dir=self.base))
        result = run_task(self.task, values, paths, self.work, localize_lists=missing != "list",
                          mount=self.base)
        self.assertFalse((self.work / "INJECTED").exists())
        return result

    def check_failure(self, message, **kwargs):
        result = self.execute(**kwargs)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(message, result.stderr)
        self.assertFalse(list(self.work.rglob("*.bw")))

    def read_track(self, name, chroms):
        with pyBigWig.open(str(self.work / "tracks" / name)) as bw:
            self.assertEqual(bw.chroms(), {c: SIZES[c] for c in chroms})
            return {c: bw.values(c, 0, SIZES[c]) for c in chroms}

    def collect_outputs(self):
        def discover(pattern):
            return WDL.Value.Array(WDL.Type.File(), [
                WDL.Value.File("gs://fixture/call-Coverage/glob/" + p.name)
                for p in sorted(self.work.glob(pattern.value))])

        stdlib = WDL.StdLib.TaskOutputs("1.0")
        stdlib.glob = WDL.StdLib.StaticFunction(
            "glob", [WDL.Type.String()], WDL.Type.Array(WDL.Type.File()), discover)
        env = WDL.Env.Bindings().bind("sample_id", WDL.Value.String("S1"))
        for decl in self.task.outputs:
            value = decl.expr.eval(env, stdlib).coerce(decl.type)
            env = env.bind(self.task.name + "." + decl.name, value)
        outputs = {d.name: d.expr.eval(env, stdlib).coerce(d.type) for d in self.doc.workflow.outputs}
        self.assertIsInstance(outputs["bigwigs"].type.item_type, WDL.Type.File)
        self.assertIsInstance(outputs["gene_rows"].type.item_type, WDL.Type.File)
        self.assertCountEqual([Path(p).name for p in outputs["gene_rows"].json],
                              [p.name for p in (self.work / "rows").glob("*.rows.zip")])
        self.assertIsInstance(outputs["summary"], WDL.Value.File)
        self.assertEqual(outputs["summary"].value, "S1.coverage.tsv")
        with (self.work / outputs["summary"].value).open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertCountEqual([r["filename"] for r in rows],
                              [Path(path).name for path in outputs["bigwigs"].json])
        return [(r["sample_id"], r["chromosome"], r["filename"], int(r["bases"]), int(r["read_ends"]))
                for r in rows]

    def test_all_contigs_match_torino_read_ends(self):
        result = self.execute()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        expected = {c: [0] * length for c, length in SIZES.items()}
        expected["chr1"][1:3] = [2, 1]
        expected["chr1"][13:15] = [1, 1]
        expected["chr2"][0] = expected["chr2"][9] = 1
        self.assertEqual(self.read_track("S1.bw", SIZES), expected)
        self.assertEqual(self.collect_outputs(), [("S1", "*", "S1.bw", 42, 7)])
        self.assertCountEqual([p.name for p in (self.work / "rows").iterdir()],
                              [f"S1.{chrom}.rows.zip" for chrom in SIZES])

    def test_gene_rows_for_selected_chromosomes_and_zero_counts(self):
        table = self.base / "genes' $(touch INJECTED).tsv"
        table.write_text("chr1\t1\t4\tGENE.1\tG\t+\nchrY\t5\t8\tZERO\tZ\t-\nchr2\t1\t2\tOTHER\tB\t-\n")
        result = self.execute(["chrY", "chr1"], table=table)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(len(self.collect_outputs()), 2)
        self.assertEqual(len(list(self.work.rglob("*.zip"))), 2)
        for chrom, gene, row in [("chr1", "GENE.1", b"S1,0,2,1,0,0\n"), ("chrY", "ZERO", b"S1,0,0,0,0\n")]:
            with zipfile.ZipFile(self.work / "rows" / f"S1.{chrom}.rows.zip") as archive:
                self.assertCountEqual(archive.namelist(), ["metadata.tsv", gene + ".csv"])
                self.assertEqual(archive.read(gene + ".csv"), row)

    def test_shared_gene_table_with_genome_wide_track(self):
        gtf = self.base / "annotation.gtf"
        gtf.write_text('chr1\tGT\tgene\t2\t4\t.\t-\t.\tgene_id "G"; gene_type "protein_coding";\n')
        prepare = WDL.load(str(SOURCE.with_name("prepare_genes.wdl"))).tasks[0]
        work = Path(tempfile.mkdtemp(dir=self.base))
        values = dict(gtf="gs://reference/annotation.gtf", chromosomes=["chr1"], protein_coding_only=True)
        result = run_task(prepare, values, {values["gtf"]: gtf}, work, mount=self.base)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        table = work / "genes.tsv"
        result = self.execute(table=table)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.collect_outputs(), [("S1", "*", "S1.bw", 42, 7)])
        self.assertEqual([p.name for p in (self.work / "rows").iterdir()], ["S1.chr1.rows.zip"])
        with zipfile.ZipFile(self.work / "rows" / "S1.chr1.rows.zip") as archive:
            digest = hashlib.sha256(table.read_bytes()).hexdigest()
            self.assertEqual(archive.read("metadata.tsv").decode(), f"v1\tS1\tchr1\t24\t1\t{digest}\n")
            self.assertEqual(archive.read("G.csv"), b"S1,0,2,1,0,0\n")

    def test_gene_table_is_required_and_cannot_be_empty(self):
        for stage in (self.doc.workflow, self.task):
            with self.subTest(stage=stage.name):
                self.assertIn("gene_table", stage.required_inputs)
                self.assertIsInstance(stage.required_inputs["gene_table"].type, WDL.Type.File)
        self.table.write_text("")
        self.check_failure("Empty gene table")

    def test_gene_table_must_be_local_and_match_the_bam(self):
        table = self.base / "genes.tsv"
        table.write_text("chr1\t1\t4\tG\tG\t+\n")
        for missing in ("table", "list"):
            self.check_failure("localization error", chromosomes=["chr1"], missing=missing, table=table)
        self.check_failure("No genes on chrY", chromosomes=["chrY"], table=table)
        self.check_failure("flank_bp must be nonnegative", chromosomes=["chr1"], table=table, flank=-1)
        for line, error in [
            ("chr1\t1\t26\tG\tG\t+", "Invalid coordinates"),
            ("chr1\t1\t2\t../bad\tG\t+", "Invalid or duplicate gene"),
            ("chr8\t0\t1\tG\tG\t+", "Invalid gene table chromosome"),
            ("chr1\t1\t2\tG\tG\t+\nchr1\t3\t4\tG\tG\t-", "Invalid or duplicate gene"),
        ]:
            with self.subTest(line=line):
                table.write_text(line + "\n")
                self.check_failure(error, table=table)

    def test_split_tracks_match_original_bedgraph_including_zero_contig(self):
        result = self.execute(["chrY", "chr1"])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertCountEqual(self.collect_outputs(), [
            ("S1", "chr1", "S1.chr1.bw", 24, 5), ("S1", "chrY", "S1.chrY.bw", 8, 0)])
        reference = subprocess.check_output(
            ["bedtools", "genomecov", "-5", "-bga", "-ibam", str(self.bam)], text=True)
        for chrom in ("chrY", "chr1"):
            values = self.read_track(f"S1.{chrom}.bw", [chrom])[chrom]
            expected = [None] * SIZES[chrom]
            for row in reference.splitlines():
                name, start, end, count = row.split()
                if name == chrom:
                    expected[int(start):int(end)] = [int(count)] * (int(end) - int(start))
            self.assertEqual(values, expected)

    def test_unlocalized_files_fail_before_processing(self):
        for missing in ("bam", "list"):
            with self.subTest(missing=missing):
                self.check_failure("localization error", chromosomes=["chr1"], missing=missing)
        self.bam.unlink()
        self.check_failure("localization error")

    def test_invalid_names_or_ambiguous_requests_fail(self):
        for sample, chroms, error in [
            ("x'$(touch INJECTED)", [], "Invalid sample_id"),
            ("../bad", [], "Invalid sample_id"),
            ("S1", ["chr3"], "Invalid chromosome"),
            ("S1", ["chr1", "chr1"], "Expected one unique chromosome"),
            ("S1", ["chr1\nchr2"], "Expected one unique chromosome"),
        ]:
            with self.subTest(sample=sample, chroms=chroms):
                self.check_failure(error, sample=sample, chromosomes=chroms)

    def test_rejects_wrong_sort_order_and_corrupt_bam(self):
        make_bam(self.bam, "queryname")
        self.check_failure("Expected a BAM with SO:coordinate")
        self.bam.write_bytes(b"invalid")
        self.assertNotEqual(self.execute().returncode, 0)
        self.assertFalse(list(self.work.rglob("*.bw")))

    def test_interior_bam_corruption_stops_both_layouts_before_conversion(self):
        make_bam(self.bam, records=[(0, 1, 0, "1M")] * 12000 + [(2, 3, 0, "1M")] * 12000)
        table = self.base / "genes.tsv"
        table.write_text("chr1\t1\t4\tG1\tG\t+\nchr2\t1\t4\tG2\tH\t-\n")
        result = self.execute(["chr1", "chr2"], table=table)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual([row[-1] for row in self.collect_outputs()], [12000, 12000])

        # Flip a CRC bit in the fourth BGZF block. Keep the header and EOF intact.
        data = bytearray(self.bam.read_bytes())
        offset = 0
        for _ in range(4):
            offset += struct.unpack_from("<H", data, offset + 16)[0] + 1
        self.assertLess(offset, len(data) - 28)
        data[offset - 8] ^= 1
        self.bam.write_bytes(data)
        for chroms in ([], ["chr1", "chr2"]):
            with self.subTest(chromosomes=chroms):
                result = self.execute(chroms, table=table)
                self.assertIn("Counting 5-prime", result.stdout)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertNotIn("Converting bedGraph", result.stdout)
                for pattern in ("*.bw", "*.rows.zip", "*.coverage.tsv"):
                    self.assertFalse(list(self.work.rglob(pattern)))

    def test_repeated_chromosome_cannot_overwrite_split_counts(self):
        make_bam(self.bam, records=[(0, 1, 0, "1M"), (2, 3, 0, "1M"), (0, 8, 0, "1M")])
        self.check_failure("Repeated chromosome block", chromosomes=["chr1", "chr2"])


if __name__ == "__main__":
    unittest.main()
