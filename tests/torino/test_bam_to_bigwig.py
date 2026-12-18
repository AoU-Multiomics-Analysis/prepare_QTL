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


def make_bam(path, sort_order="coordinate", records=None, *, sizes=SIZES):
    header = {"HD": {"VN": "1.6", "SO": sort_order},
              "SQ": [{"SN": c, "LN": n} for c, n in sizes.items()]}
    if records is None:
        # Zero-based coordinates. A reverse 2M5N3M at 4 ends at position 13.
        records = [
            (0, 1, 0, "3M"), (0, 1, 1024, "3M"), (0, 2, 256, "2M"),
            (0, 4, 16, "2M5N3M"), (0, 14, 0, "2M4N2M"),
            (2, 0, 0, "1M"), (2, 7, 16, "3M"),
        ]
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (ref, pos, flag, cigar, *mate) in enumerate(records):
            read = pysam.AlignedSegment()
            read.query_name = f"read{i}"
            if mate:
                read.query_name, read.next_reference_start = mate
                read.next_reference_id = ref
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

    def execute(self, *, sample="S1", missing=None, table=None, flank=1, **settings):
        values = {"sample_id": sample, "bam": URI,
                  "gene_table": "gs://reference/genes.tsv", "flank_bp": flank, **settings}
        paths = {} if missing == "bam" else {URI: self.bam}
        if missing != "table":
            paths[values["gene_table"]] = table or self.table
        self.work = Path(tempfile.mkdtemp(dir=self.base))
        result = run_task(self.task, values, paths, self.work, mount=self.base)
        self.assertFalse((self.work / "INJECTED").exists())
        return result

    def check_failure(self, message, **kwargs):
        result = self.execute(**kwargs)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(message, result.stderr)
        self.assertFalse(list(self.work.rglob("*.bw")))

    def read_track(self, name, chroms, directory="tracks"):
        with pyBigWig.open(str(self.work / directory / name)) as bw:
            self.assertEqual(bw.chroms(), {c: SIZES[c] for c in chroms})
            return {c: bw.values(c, 0, SIZES[c]) for c in chroms}

    def summary_rows(self, sample="S1", strandedness="unstranded"):
        def discover(pattern):
            return WDL.Value.Array(WDL.Type.File(), [
                WDL.Value.File("gs://fixture/call-Coverage/glob/" + p.name)
                for p in sorted(self.work.glob(pattern.value))])

        stdlib = WDL.StdLib.TaskOutputs("1.0")
        stdlib.glob = WDL.StdLib.StaticFunction(
            "glob", [WDL.Type.String()], WDL.Type.Array(WDL.Type.File()), discover)
        env = WDL.Env.Bindings().bind("sample_id", WDL.Value.String(sample))
        env = env.bind("strandedness", WDL.Value.String(strandedness))
        for decl in self.task.outputs:
            value = decl.expr.eval(env, stdlib).coerce(decl.type)
            if decl.name == "bigwig":
                self.assertEqual(value.value, f"tracks/{sample}.bw")
                # Cromwell returns null for a missing optional task output.
                value = (WDL.Value.File("gs://fixture/call-Coverage/" + value.value)
                         if (self.work / value.value).is_file() else WDL.Value.Null())
            env = env.bind(self.task.name + "." + decl.name, value)
        outputs = {d.name: d.expr.eval(env, stdlib).coerce(d.type) for d in self.doc.workflow.outputs}
        self.assertIsInstance(outputs["strand_bigwigs"].type.item_type, WDL.Type.File)
        if strandedness == "unstranded":
            self.assertIsInstance(outputs["bigwig"], WDL.Value.File)
            self.assertEqual(outputs["bigwig"].value, f"gs://fixture/call-Coverage/tracks/{sample}.bw")
            self.assertEqual(outputs["strand_bigwigs"].json, [])
        else:
            self.assertIsInstance(outputs["bigwig"], WDL.Value.Null)
            self.assertCountEqual([Path(p).name for p in outputs["strand_bigwigs"].json],
                                  [f"{sample}.plus.bw", f"{sample}.minus.bw"])
        self.assertIsInstance(outputs["gene_rows"].type.item_type, WDL.Type.File)
        self.assertCountEqual([Path(p).name for p in outputs["gene_rows"].json],
                              [p.name for p in (self.work / "rows").glob("*.rows.zip")])
        self.assertIsInstance(outputs["summary"], WDL.Value.File)
        self.assertEqual(outputs["summary"].value, f"{sample}.coverage.tsv")
        with (self.work / outputs["summary"].value).open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def collect_outputs(self, sample="S1"):
        rows = self.summary_rows(sample)
        self.assertEqual([r["filename"] for r in rows], [sample + ".bw"])
        self.assertEqual(list(rows[0]), ["sample_id", "chromosome", "filename", "bases", "read_ends"])
        return [(r["sample_id"], r["chromosome"], r["filename"], int(r["bases"]), int(r["read_ends"]))
                for r in rows]

    def test_sample_interface_and_coverage_defaults(self):
        expected = dict(coverage_mode="five_prime", strandedness="unstranded",
                        remove_secondary=False, remove_supplementary=False)
        for stage in (self.doc.workflow, self.task):
            with self.subTest(stage=stage.name):
                self.assertNotIn("chromosomes", stage.available_inputs)
                self.assertEqual({d.name: d.expr.literal.json for d in stage.inputs if d.name in expected},
                                 expected)
                self.assertEqual({d.name: str(d.type) for d in stage.outputs},
                                 {"bigwig": "File?", "strand_bigwigs": "Array[File]",
                                  "gene_rows": "Array[File]", "summary": "File"})
        call = next(node for node in self.doc.workflow.body if node.name == self.task.name)
        for name in expected:
            self.assertEqual(str(call.inputs[name]), name)

    def test_single_bigwig_output_uses_full_sample_id(self):
        result = self.execute(sample="A.1")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.collect_outputs("A.1"), [("A.1", "*", "A.1.bw", 42, 7)])

    def test_transcript_strands_preserve_mate_coordinates_and_skip_introns_and_deletions(self):
        # A has forward R2 and reverse R1. B has forward R1 and reverse R2.
        # Test both directions on exactly the same genomic window.
        make_bam(self.bam, records=[
            (0, 0, 163, "3M", "A", 8), (0, 4, 99, "2M1D2M", "B", 18),
            (0, 8, 83, "2M4N3M", "A", 0), (0, 18, 147, "4M", "B", 4),
        ])
        self.table.write_text("chr1\t0\t24\tP\tP\t+\nchr1\t0\t24\tM\tM\t-\n")
        digest = hashlib.sha256(self.table.read_bytes()).hexdigest()
        for mode, a, b in [
            ("five_prime", [0, 16], [4, 21]),
            ("depth", [0, 1, 2, 8, 9, 14, 15, 16], [4, 5, 7, 8, 18, 19, 20, 21]),
        ]:
            for library, plus, minus in [("rf", a, b), ("fr", b, a)]:
                with self.subTest(mode=mode, library=library):
                    result = self.execute(coverage_mode=mode, strandedness=library, flank=0)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    summary = self.summary_rows(strandedness=library)
                    self.assertCountEqual([r["strand"] for r in summary], ["+", "-"])
                    with zipfile.ZipFile(self.work / "rows/S1.chr1.rows.zip") as archive:
                        self.assertEqual(archive.read("metadata.tsv").decode(),
                                         f"v2\tS1\tchr1\t24\t0\t{digest}\t{mode}\t{library}\tfalse\tfalse\n")
                        for strand, gene, name, positions in [
                            ("+", "P", "S1.plus.bw", plus), ("-", "M", "S1.minus.bw", minus),
                        ]:
                            expected = [int(i in positions) for i in range(24)]
                            tracks = self.read_track(name, SIZES, "strands")
                            self.assertEqual(tracks, {"chr1": expected, "chr2": [0] * 10, "chrY": [0] * 8})
                            self.assertEqual(archive.read(gene + ".csv").decode(),
                                             "S1," + ",".join(map(str, expected)) + "\n")
                            self.assertIn(dict(sample_id="S1", chromosome="*", filename=name, bases="42",
                                               counts=str(len(positions)), coverage_mode=mode,
                                               strandedness=library, remove_secondary="false",
                                               remove_supplementary="false", strand=strand), summary)

    def test_stranded_read_two_with_unmapped_mate_keeps_its_transcript_strand(self):
        # Both mapped reads have SAM flag 0x8. In rf, R2 still matches the transcript.
        make_bam(self.bam, records=[(0, 1, 137, "3M"), (0, 5, 153, "3M"),
                                    (0, 9, 137 | 256, "2M"), (0, 12, 153 | 2048, "2M")])
        result = self.execute(strandedness="rf", remove_secondary=True, remove_supplementary=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for name, position in [("S1.plus.bw", 1), ("S1.minus.bw", 7)]:
            observed = self.read_track(name, SIZES, "strands")["chr1"]
            self.assertEqual(observed, [int(i == position) for i in range(24)])

    def test_secondary_and_supplementary_filters_are_independent_and_keep_duplicates(self):
        make_bam(self.bam, records=[(0, 0, 0, "2M"), (0, 0, 1024, "2M"),
                                    (0, 2, 256, "1M"), (0, 3, 2048, "1M")])
        for mode, secondary, supplementary, expected in [
            ("five_prime", True, False, [2, 0, 0, 1, 0]),
            ("five_prime", False, True, [2, 0, 1, 0, 0]),
            ("depth", True, True, [2, 2, 0, 0, 0]),
            ("depth", False, False, [2, 2, 1, 1, 0]),
        ]:
            with self.subTest(mode=mode, secondary=secondary, supplementary=supplementary):
                result = self.execute(coverage_mode=mode, remove_secondary=secondary,
                                      remove_supplementary=supplementary)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(self.read_track("S1.bw", SIZES)["chr1"], expected + [0] * 19)
                row, = self.summary_rows()
                settings = [mode, "unstranded", str(secondary).lower(), str(supplementary).lower()]
                self.assertEqual([row[key] for key in ("coverage_mode", "strandedness", "remove_secondary",
                                                       "remove_supplementary")], settings)
                self.assertEqual((row["strand"], int(row["counts"])), (".", sum(expected)))
                with zipfile.ZipFile(self.work / "rows/S1.chr1.rows.zip") as archive:
                    self.assertEqual(archive.read("metadata.tsv").decode().strip().split("\t")[6:], settings)
                    self.assertEqual(archive.read("G1.csv").decode(), "S1," + ",".join(map(str, expected)) + "\n")

    def test_rejects_unknown_modes_and_unpaired_reads_for_stranded_libraries(self):
        self.check_failure("coverage_mode", coverage_mode="depth'$(touch INJECTED)")
        self.check_failure("strandedness", strandedness="unknown")
        # An unpaired read, a pair without a mate number, or both mate bits set.
        for flag in (0, 1, 1 | 64 | 128):
            with self.subTest(flag=flag):
                make_bam(self.bam, records=[(0, 1, flag, "1M")])
                self.check_failure("paired", strandedness="rf")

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

    def test_gene_table_selects_rows_and_preserves_zero_counts(self):
        table = self.base / "genes' $(touch INJECTED).tsv"
        table.write_text("chr1\t1\t4\tGENE.1\tG\t+\nchrY\t5\t8\tZERO\tZ\t-\n")
        result = self.execute(table=table)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.collect_outputs(), [("S1", "*", "S1.bw", 42, 7)])
        self.assertEqual(sum(self.read_track("S1.bw", SIZES)["chr2"]), 2)
        self.assertEqual(len(list(self.work.rglob("*.zip"))), 2)
        for chrom, gene, row in [("chr1", "GENE.1", b"S1,0,2,1,0,0\n"), ("chrY", "ZERO", b"S1,0,0,0,0\n")]:
            with zipfile.ZipFile(self.work / "rows" / f"S1.{chrom}.rows.zip") as archive:
                self.assertCountEqual(archive.namelist(), ["metadata.tsv", gene + ".csv"])
                self.assertEqual(archive.read(gene + ".csv"), row)

    def test_chr10_window_after_large_chr2_in_bam_order(self):
        # Fill the first 256 bigWig blocks (1024 intervals each) so chr10 needs a
        # second index leaf. Small, single-leaf tracks hide ordering errors.
        sizes = {"chr2": 1000000, "chr10": 1000000}
        records = [(0, pos, 0, "1M") for pos in range(1, 262144, 2)]
        records.append((1, 10731, 0, "1M"))
        make_bam(self.bam, records=records, sizes=sizes)
        self.table.write_text("chr10\t10780\t43869\tG10\tG\t+\n")
        result = self.execute(flank=50)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.collect_outputs(), [("S1", "*", "S1.bw", 2000000, 131073)])
        with pyBigWig.open(str(self.work / "tracks/S1.bw")) as bw:
            self.assertEqual(bw.values("chr2", 0, 4), [0, 1, 0, 1])
            self.assertEqual(bw.values("chr10", 10730, 10733), [0, 1, 0])
        with zipfile.ZipFile(self.work / "rows/S1.chr10.rows.zip") as archive:
            self.assertEqual(archive.read("G10.csv"), b"S1,0,1" + b",0" * (43919 - 10732) + b"\n")

    def test_shared_gene_table_with_genome_wide_track(self):
        gtf = self.base / "annotation.gtf"
        gtf.write_text('chr1\tGT\tgene\t2\t4\t.\t-\t.\tgene_id "G"; gene_type "protein_coding";\n')
        prepare = WDL.load(str(SOURCE.with_name("prepare_genes.wdl"))).tasks[0]
        work = Path(tempfile.mkdtemp(dir=self.base))
        values = dict(gtf="gs://reference/annotation.gtf", chromosomes=["chr1"], gene_biotypes=["protein_coding"])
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
        self.check_failure("flank_bp must be nonnegative", table=table, flank=-1)
        for line, error in [
            ("chr1\t1\t26\tG\tG\t+", "Invalid coordinates"),
            ("chr1\t1\t2\t../bad\tG\t+", "Invalid or duplicate gene"),
            ("chr8\t0\t1\tG\tG\t+", "Invalid gene table chromosome"),
            ("chr1\t1\t2\tG\tG\t+\nchr1\t3\t4\tG\tG\t-", "Invalid or duplicate gene"),
        ]:
            with self.subTest(line=line):
                table.write_text(line + "\n")
                self.check_failure(error, table=table)

    def test_genome_wide_track_matches_original_bedgraph_including_zero_contig(self):
        result = self.execute()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        reference = subprocess.check_output(
            ["bedtools", "genomecov", "-5", "-bga", "-ibam", str(self.bam)], text=True)
        self.assertEqual([p.name for p in self.work.glob("*.bedGraph")], ["all.bedGraph"])
        self.assertEqual((self.work / "all.bedGraph").read_text(), reference)
        for chrom, values in self.read_track("S1.bw", SIZES).items():
            expected = [None] * SIZES[chrom]
            for row in reference.splitlines():
                name, start, end, count = row.split()
                if name == chrom:
                    expected[int(start):int(end)] = [int(count)] * (int(end) - int(start))
            self.assertEqual(values, expected)

    def test_unlocalized_files_fail_before_processing(self):
        for missing in ("bam", "table"):
            with self.subTest(missing=missing):
                self.check_failure("localization error", missing=missing)
        self.table.unlink()
        self.check_failure("localization error")
        self.bam.unlink()
        self.check_failure("localization error")

    def test_invalid_sample_names_fail(self):
        for sample in ("x'$(touch INJECTED)", "../bad"):
            with self.subTest(sample=sample):
                self.check_failure("Invalid sample_id", sample=sample)

    def test_rejects_wrong_sort_order_and_corrupt_bam(self):
        make_bam(self.bam, "queryname")
        self.check_failure("Expected a BAM with SO:coordinate")
        self.bam.write_bytes(b"invalid")
        self.assertNotEqual(self.execute().returncode, 0)
        self.assertFalse(list(self.work.rglob("*.bw")))

    def test_interior_bam_corruption_stops_before_conversion(self):
        make_bam(self.bam, records=[(0, 1, 0, "1M")] * 12000 + [(2, 3, 0, "1M")] * 12000)
        table = self.base / "genes.tsv"
        table.write_text("chr1\t1\t4\tG1\tG\t+\nchr2\t1\t4\tG2\tH\t-\n")
        result = self.execute(table=table)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.collect_outputs(), [("S1", "*", "S1.bw", 42, 24000)])
        track = self.read_track("S1.bw", SIZES)
        self.assertEqual([sum(track[c]) for c in ("chr1", "chr2")], [12000, 12000])

        # Flip a CRC bit in the fourth BGZF block. Keep the header and EOF intact.
        data = bytearray(self.bam.read_bytes())
        offset = 0
        for _ in range(4):
            offset += struct.unpack_from("<H", data, offset + 16)[0] + 1
        self.assertLess(offset, len(data) - 28)
        data[offset - 8] ^= 1
        self.bam.write_bytes(data)
        result = self.execute(table=table)
        self.assertIn("Counting 5-prime", result.stdout)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("Converting bedGraph", result.stdout)
        for pattern in ("*.bw", "*.rows.zip", "*.coverage.tsv"):
            self.assertFalse(list(self.work.rglob(pattern)))

    def test_repeated_chromosome_stops_conversion(self):
        make_bam(self.bam, records=[(0, 1, 0, "1M"), (2, 3, 0, "1M"), (0, 8, 0, "1M")])
        self.check_failure("not in single block")
        self.assertFalse(list(self.work.rglob("*.rows.zip")))
        self.assertFalse(list(self.work.rglob("*.coverage.tsv")))


if __name__ == "__main__":
    unittest.main()
