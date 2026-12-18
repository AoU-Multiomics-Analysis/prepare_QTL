"""Check filtered sample blocks and the final cohort-wide count decision."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
import zipfile

import WDL

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gene_matrices import track
from test_prepare_filters import annotation, CHR1, GTF, TPM
from torino_test_support import run_task

SOURCE = Path(__file__).resolve().parents[2] / "workflows/torino/gene_matrices.wdl"
TABLE = "gs://fixture/genes.tsv"
SAMPLES = "gs://fixture/samples.txt"
PLAN = "gs://fixture/torino.filters.zip"
INDEX = "gs://blocks/chr1.genes.tsv"


def read_table(path):
    with path.open() as handle:
        return {r["gene_id"]: r for r in csv.DictReader(handle, delimiter="\t")}


class FilteredAggregationTests(unittest.TestCase):
    def setUp(self):
        self.doc = WDL.load(str(SOURCE))
        self.tasks = {t.name: t for t in self.doc.tasks}
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        folder = self.base / "a donor's $(touch INJECTED)"
        folder.mkdir()
        self.paths = {u: folder / Path(u).name for u in (TABLE, SAMPLES, PLAN)}
        self.samples = ["NA", "001.2"] + [f"S{i}" for i in range(29)]
        self.paths[SAMPLES].write_text("\n".join(self.samples) + "\n")
        self.paths[TABLE].write_text(
            "chr1\t0\t6\tKEEP\tG\t+\nchr1\t6\t12\tDROP\tH\t-\n"
            "chr1\t12\t15\tLNC\tL\t+\nchr1\t15\t18\tOVER\tO\t+\n")
        self.digest = hashlib.sha256(self.paths[TABLE].read_bytes()).hexdigest()
        self.rules = {
            "KEEP": dict(status="candidate", reference_bases=3, overlap_bases=0, mask=[[1, 3]]),
            "DROP": dict(status="candidate", reference_bases=3, overlap_bases=0, mask=[[8, 9]]),
            "LNC": dict(status="not_protein_coding", reference_bases=None, overlap_bases=None, mask=[]),
            "OVER": dict(status="excessive_overlap", reference_bases=3, overlap_bases=1, mask=[[15, 16]])}
        self.plan()
        self.zips = []
        self.bigwigs = []
        for i, sample in enumerate(self.samples):
            # 30 pass for KEEP, 29 for DROP. All pass before removing the 500-count positions.
            row = [98 if i == 30 else 99, 500, 0, 1, 0, 0, 100 if i < 29 else 99, 0, 500, 0, 0, 0] + [0]*6
            uri = f"gs://fixture/{sample}.bw"
            self.bigwigs.append(uri)
            self.paths[uri] = folder / Path(uri).name
            track(self.paths[uri], {"chr1": row})
            uri = f"gs://fixture/{sample}.chr1.rows.zip"
            self.zips.append(uri)
            self.paths[uri] = folder / Path(uri).name
            with zipfile.ZipFile(self.paths[uri], "w") as z:
                z.writestr("metadata.tsv", f"v1\t{sample}\tchr1\t18\t0\t{self.digest}\n")
                for gid, left, right in [("KEEP", 0, 6), ("DROP", 6, 12), ("LNC", 12, 15), ("OVER", 15, 18)]:
                    z.writestr(gid + ".csv", sample + "," + ",".join(map(str, row[left:right])) + "\n")

    def plan(self, **overrides):
        manifest = dict(version=1, flank_bp=0, sample_ids=self.samples, gene_table_sha256={"chr1": self.digest})
        with zipfile.ZipFile(self.paths[PLAN], "w") as z:
            z.writestr("manifest.json", json.dumps({**manifest, **overrides}))
            z.writestr("chr1.json", json.dumps(self.rules))

    def run_stage(self, name, values, fail=None, missing=None):
        work = Path(tempfile.mkdtemp(dir=self.base))
        paths = {k: v for k, v in self.paths.items() if k != missing}
        result = run_task(self.tasks[name], values, paths, work, mount=self.base,
                          localize_lists=missing != "generated")
        self.assertFalse((work / "INJECTED").exists())
        if missing or fail:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn("localization error" if missing else fail, result.stderr)
        else:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return work

    def build(self, batch, size, tracks, min_counts=100, **options):
        return self.run_stage("BuildGeneMatrices", dict(
            chromosome="chr1", sample_list=SAMPLES, gene_table=TABLE, batch_index=batch,
            tracks=tracks[batch*size:(batch+1)*size], samples_per_batch=size, genes_per_batch=1,
            filter_plan=PLAN, min_counts=min_counts, flank_bp=0), **options)

    def required_samples(self, ids, *, min_samples_pct, min_counts=100, **options):
        options.setdefault("factorization_k", None)
        work = self.run_stage("PlanMatrices", dict(
            gene_table=TABLE, chromosomes=["chr1"], sample_ids=ids, track_names=[s + ".chr1.rows.zip" for s in ids],
            coverage_summaries=[], bigwig_count=0, min_counts=min_counts,
            min_samples_pct=min_samples_pct, **options))
        return int((work / "required_samples.txt").read_text())

    def merge(self, size, tracks, pct=95.0, min_counts=100, **overrides):
        # The planner sees the entire Step 3 sample list before any batches run.
        required = self.required_samples(self.paths[SAMPLES].read_text().splitlines(),
                                         samples_per_batch=size, min_samples_pct=pct, min_counts=min_counts)
        blocks = []
        for i in range((len(tracks) + size - 1) // size):
            work = self.build(i, size, tracks, min_counts=min_counts)
            if not i:
                self.paths[INDEX] = work / "chr1.genes.tsv"
            path, = work.glob("*.matrices.zip")
            uri = "gs://blocks/" + path.name
            self.paths[uri] = path
            blocks.append(uri)
        self.args = dict(chromosome="chr1", blocks=blocks, gene_index=INDEX, sample_list=SAMPLES,
                         samples_per_batch=size, genes_per_batch=2, min_counts=min_counts, required_samples=required)
        self.args.update(overrides)
        return self.run_stage("MergeGeneMatrices", self.args)

    def test_filter_inputs_have_no_task_defaults_or_bypass(self):
        for name, required in [
                ("PlanMatrices", {"min_counts": "Int", "min_samples_pct": "Float"}),
                ("BuildGeneMatrices", {"filter_plan": "File", "min_counts": "Int"}),
                ("MergeGeneMatrices", {"min_counts": "Int", "required_samples": "Int"})]:
            inputs = {d.name: d for d in self.tasks[name].inputs}
            self.assertNotIn("filtering", inputs)
            for key, expected in required.items():
                with self.subTest(task=name, key=key):
                    self.assertEqual(str(inputs[key].type), expected)
                    self.assertIsNone(inputs[key].expr)

    def test_one_batch_obeys_both_explicit_cutoffs(self):
        # Each sample has at least 99 counts after masking. No sample reaches 101.
        for cutoff, kept in [(99, ["KEEP", "DROP"]), (101, [])]:
            with self.subTest(min_counts=cutoff):
                work = self.merge(100, self.zips, pct=100.0, min_counts=cutoff)
                stats = read_table(work / "chr1.filter_stats.tsv")
                self.assertEqual([g for g, row in stats.items() if row["status"] == "kept"], kept)
                self.assertEqual(len(list(work.glob("*.filtered_matrices.tar"))), 1 if kept else 0)

    def test_split_only_retained_genes_after_combining_all_sample_blocks(self):
        # DROP only passes in the first two sample blocks. It must not take a batch slot.
        for gid in ("LNC", "OVER"):
            self.rules[gid] = dict(status="candidate", reference_bases=3, overlap_bases=0, mask=[])
        self.plan()
        for i, uri in enumerate(self.bigwigs):
            row = [100, 500, 0, 0, 0, 0, 100 if i < 29 else 99, 0, 500, 0, 0, 0, 101, 0, 0, 0, 102, 0]
            track(self.paths[uri], {"chr1": row})
        baseline = self.merge(12, self.bigwigs)
        genes = ["KEEP", "LNC", "OVER"]
        full_stats = read_table(baseline / "chr1.filter_stats.tsv")
        self.assertEqual(full_stats["DROP"]["status"], "too_few_samples")
        index = read_table(baseline / "chr1.filtered.genes.tsv")
        self.assertEqual(list(index), genes)
        self.assertEqual(read_table(baseline / "chr1.batch_stats.tsv"), {g: full_stats[g] for g in genes})
        with tarfile.open(baseline / "chr1.filtered_matrices.tar") as archive:
            matrices = {name: archive.extractfile(name).read() for name in archive.getnames()}
        for limit in (1, 2):
            with self.subTest(genes_per_archive=limit):
                args = dict(self.args, genes_per_batch=1, genes_per_archive=limit)
                work = self.run_stage("MergeGeneMatrices", args)
                self.assertEqual(read_table(work / "chr1.filter_stats.tsv"), full_stats)
                batches = [genes[i:i + limit] for i in range(0, len(genes), limit)]
                for suffix in ("filtered_matrices.tar", "filtered.genes.tsv", "batch_stats.tsv"):
                    self.assertEqual(len(list(work.glob("*." + suffix))), len(batches))
                for i, batch in enumerate(batches, 1):
                    prefix = f"chr1.batch-{i:06d}"
                    for suffix, expected in (("filtered.genes.tsv", index), ("batch_stats.tsv", full_stats)):
                        table = read_table(work / f"{prefix}.{suffix}")
                        self.assertEqual(list(table.values()), [expected[g] for g in batch])
                    with tarfile.open(work / f"{prefix}.filtered_matrices.tar") as archive:
                        self.assertEqual(archive.getnames(), [g + ".csv.gz" for g in batch])
                        for name in archive.getnames():
                            self.assertEqual(archive.extractfile(name).read(), matrices[name])

    def test_tpm_plan_flows_directly_into_batched_matrices(self):
        self.tasks["PrepareFilters"] = WDL.load(str(SOURCE.with_name("prepare_filters.wdl"))).tasks[0]
        self.paths[TABLE].write_text(CHR1)
        self.paths[GTF] = self.base / "full.gtf.gz"
        self.paths[GTF].write_bytes(gzip.compress("".join(annotation()).encode()))
        self.paths[TPM] = self.base / "cohort.gene_tpm.gct.gz"
        tpm = ("#1.2\n1\t31\nName\tDescription\t" + "\t".join(reversed(self.samples)) +
               "\nP1\tneighbor" + "\t1"*2 + "\t0"*29 + "\n")
        self.paths[TPM].write_bytes(gzip.compress(tpm.encode()))
        prep = self.run_stage("PrepareFilters", dict(
            gene_table=TABLE, gtf=GTF, sample_ids=None, flank_bp=0,
            gene_tpm=TPM, min_tpm=1.0, min_tpm_samples_pct=5.0))
        self.paths[PLAN] = prep / "torino.filters.zip"
        for i, uri in enumerate(self.bigwigs):
            row = [0]*600
            row[64:66] = [100 if i < 30 else 99, 500]
            track(self.paths[uri], {"chr1": row})
        work = self.merge(12, self.bigwigs)
        stats = read_table(work / "chr1.filter_stats.tsv")
        self.assertEqual(stats["G1.2"]["n_eligible"], "30")
        self.assertEqual(stats["G1.2"]["filtered_counts"], "3099")
        self.assertEqual(list(read_table(work / "chr1.filtered.genes.tsv")), ["G1.2"])
        with tarfile.open(work / "chr1.filtered_matrices.tar") as archive:
            matrix = gzip.decompress(archive.extractfile("G1.2.csv.gz").read()).decode().splitlines()
        self.assertIn(",chr1:64,chr1:136,", matrix[0])
        self.assertEqual([row.split(",")[0] for row in matrix[1:]], self.samples)
        self.assertNotIn(",500", "".join(matrix[1:]))

        # Neither pilot sample expresses P1. The full cohort still defines its mask.
        self.paths[SAMPLES].write_text("001.2\nNA\n")
        pilot = self.merge(1, self.bigwigs[1::-1], pct=100.0)
        pilot_stats = read_table(pilot / "chr1.filter_stats.tsv")["G1.2"]
        self.assertEqual((pilot_stats["n_eligible"], pilot_stats["filtered_counts"]), ("2", "200"))
        with tarfile.open(pilot / "chr1.filtered_matrices.tar") as archive:
            rows = gzip.decompress(archive.extractfile("G1.2.csv.gz").read()).decode().splitlines()
        self.assertEqual(rows[0], matrix[0])
        self.assertEqual(rows[1:], [matrix[2], matrix[1]])

    def test_saved_rows_require_a_plan_with_a_cohort(self):
        self.plan(sample_ids=self.samples + ["outside_pilot"])
        self.build(0, 10, self.zips)
        self.plan(sample_ids=[], sample_scope="unrestricted")
        self.build(0, 10, self.zips, fail="filter plan")

    def test_threshold_applies_after_masking_across_all_batches(self):
        for size, inputs in [(12, self.zips), (16, self.bigwigs), (100, self.zips)]:
            work = self.merge(size, inputs)
            self.assertEqual(self.args["required_samples"], 30)  # ceil(95% of 31)
            for i, uri in enumerate(self.args["blocks"]):
                with zipfile.ZipFile(self.paths[uri]) as z:
                    self.assertNotIn("LNC.csv.gz", z.namelist())
                    self.assertNotIn("OVER.csv.gz", z.namelist())
                    self.assertIn("DROP.csv.gz", z.namelist())
                    rows = gzip.decompress(z.read("KEEP.csv.gz")).splitlines()
                    self.assertEqual(len(rows), min(size, len(inputs)-i*size) + (i == 0))
                    self.assertNotIn(b",500", b"".join(rows))
            stats = read_table(work / "chr1.filter_stats.tsv")
            self.assertEqual({g: s["status"] for g, s in stats.items()}, dict(
                KEEP="kept", DROP="too_few_samples", LNC="not_protein_coding", OVER="excessive_overlap"))
            self.assertEqual([stats[g]["n_eligible"] for g in ("KEEP", "DROP")], ["30", "29"])
            for key, value in dict(total_counts=18599, filtered_counts=3099, masked_bases=2).items():
                self.assertEqual(stats["KEEP"][key], str(value))
            self.assertEqual(set(read_table(work / "chr1.excluded_genes.tsv")), {"LNC", "OVER", "DROP"})
            index = read_table(work / "chr1.filtered.genes.tsv")
            self.assertEqual(list(index), ["KEEP"])
            self.assertEqual((index["KEEP"]["n_samples"], index["KEEP"]["n_positions"]), ("31", "4"))
            with gzip.open(work / "chr1.masked_regions.bed.gz", "rt") as bed:
                self.assertEqual(bed.read(), "chr1\t1\t3\tKEEP\nchr1\t8\t9\tDROP\nchr1\t15\t16\tOVER\n")
            with tarfile.open(work / "chr1.filtered_matrices.tar") as archive:
                self.assertEqual(archive.getnames(), ["KEEP.csv.gz"])
                rows = gzip.decompress(archive.extractfile("KEEP.csv.gz").read()).decode().splitlines()
            self.assertEqual(rows, ["Sample_ID,chr1:0,chr1:3,chr1:4,chr1:5"] +
                             [s + ",99,1,0,0" for s in self.samples[:-1]] + ["S28,98,1,0,0"])

    def test_merge_rejects_equal_width_blocks_with_different_masks(self):
        self.merge(16, self.zips)
        self.rules["KEEP"]["mask"] = [[2, 4]]
        self.plan()
        replacement = self.build(1, 16, self.zips)
        self.paths[self.args["blocks"][1]], = replacement.glob("*.matrices.zip")
        self.run_stage("MergeGeneMatrices", self.args, fail="Inconsistent filter metadata")

    def test_mask_beyond_chromosome_end_keeps_the_unmasked_tail(self):
        self.rules["KEEP"]["mask"].append([19, 22])
        self.plan(flank_bp=18)
        work = self.run_stage("BuildGeneMatrices", dict(
            chromosome="chr1", sample_list=SAMPLES, gene_table=TABLE, batch_index=0,
            tracks=self.bigwigs[:1], samples_per_batch=1, genes_per_batch=1,
            filter_plan=PLAN, min_counts=100, flank_bp=18))
        self.assertEqual(read_table(work / "chr1.genes.tsv")["KEEP"]["n_positions"], "16")

    def test_plan_inputs_and_compatibility(self):
        for missing in [PLAN, "generated", TABLE, SAMPLES, self.zips[0]]:
            self.build(0, 10, self.zips, missing=missing)
        for changes in (dict(flank_bp=10), dict(sample_ids=self.samples[:-1]),
                        dict(sample_ids=[]), dict(sample_ids=None), dict(sample_ids=self.samples * 2),
                        dict(sample_ids=self.samples[:-1], sample_scope="unrestricted"),
                        dict(gene_table_sha256={"chr1": "bad"}), dict(version=2)):
            self.plan(**changes)
            self.build(0, 10, self.zips, fail="filter plan")
        self.rules["KEEP"]["mask"] = [[2, 5], [3, 4]]
        self.plan()
        self.build(0, 10, self.zips, fail="mask")

    def test_no_retained_genes_emits_reports_without_fit_batches(self):
        for gid in ("KEEP", "DROP"):
            self.rules[gid] = self.rules["LNC"]
        self.plan()
        work = self.merge(12, self.zips)
        for suffix in ("filtered_matrices.tar", "filtered.genes.tsv", "batch_stats.tsv"):
            self.assertFalse(list(work.glob("*." + suffix)))
        self.assertEqual(len(read_table(work / "chr1.filter_stats.tsv")), 4)
        self.assertEqual(len(read_table(work / "chr1.excluded_genes.tsv")), 4)
        self.assertTrue((work / "chr1.masked_regions.bed.gz").is_file())

    def test_explicit_and_fractional_percentages_use_the_step_three_cohort(self):
        for n, required in [(1, 1), (33, 1), (34, 2), (1000, 30), (1001, 31), (2000, 60)]:
            with self.subTest(n=n):
                self.assertEqual(self.required_samples([f"P{i}" for i in range(n)], min_samples_pct=3.0), required)
        # An exact decimal boundary must not round up to an extra sample.
        self.assertEqual(self.required_samples([f"P{i}" for i in range(1000)], min_samples_pct=1.1), 11)
        self.assertEqual(self.required_samples(self.samples, min_samples_pct=100.0), 31)

    def test_invalid_cohort_threshold_stops_before_scatter(self):
        args = dict(gene_table=TABLE, chromosomes=["chr1"], sample_ids=self.samples,
                    track_names=[Path(t).name for t in self.zips],
                    coverage_summaries=[], bigwig_count=0, min_counts=100, min_samples_pct=3.0, factorization_k=None)
        for change in [dict(min_samples_pct=100.1), dict(min_samples_pct=0),
                       dict(min_samples_pct=-1.0), dict(min_counts=0)]:
            self.run_stage("PlanMatrices", {**args, **change}, fail="min_samples")
