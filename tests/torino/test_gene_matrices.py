"""End-to-end task checks with shuffled cloud tracks and hand-checked gene coordinates."""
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
MANIFEST = "gs://cohort/v9_samples.tsv"
PLAN = "gs://plan/torino.filters.zip"
IMAGE = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:" + "a" * 64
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
        self.paths = {GTF: inputs / "genes.gtf.gz", PLAN: inputs / "torino.filters.zip"}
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
                     missing_list="chromosomes" if missing == "chromosomes" else None,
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
            step_one = WDL.load(str(SOURCE.with_name("prepare_genes.wdl")))
            gene_biotypes = next(d.expr.literal.json for d in step_one.workflow.inputs
                                 if d.name == "gene_biotypes")
            self.assertEqual(gene_biotypes, ["protein_coding", "lncRNA"])
        values = dict(gtf=GTF, chromosomes=["chr2", "chr1"], gene_biotypes=gene_biotypes)
        self.paths[GENES] = self.run_stage("PrepareGenes", values) / "genes.tsv"

    def plan(self, *, fail=False, missing=None, gene_biotypes=None, expected=None, **overrides):
        if GENES not in self.paths:
            self.prepare(gene_biotypes)
        values = dict(gene_table=GENES, chromosomes=None, sample_ids=["B", "A.1"],
                      track_names=self.names, bigwig_count=len(self.names),
                      min_counts=1, min_samples_pct=20.0, factorization_k=None)
        values.update(overrides)
        values.setdefault("coverage_summaries", self.summaries if values["bigwig_count"] else [])
        work = self.run_stage("PlanMatrices", values, fail=fail, missing=missing)
        if fail or missing:
            return
        self.paths[SAMPLES] = work / "samples.txt"
        self.assertEqual(self.paths[SAMPLES].read_text().splitlines(), values["sample_ids"])
        self.min_counts = values["min_counts"]

        class Outputs(WDL.StdLib.TaskOutputs):
            def _devirtualize_filename(self, filename):
                return str(work / filename)

        def output(name):
            decl = next(d for d in self.tasks["PlanMatrices"].outputs if d.name == name)
            return decl.expr.eval(WDL.Env.Bindings(), Outputs("1.0")).coerce(decl.type).json

        self.chromosomes = output("selected_chromosomes")
        self.assertEqual(self.chromosomes, values["chromosomes"] or ["chr2", "chr1"])
        self.required_samples = output("required_samples")
        profile = WDL.Value.String(output("bigwig_profile"))
        env = WDL.Env.Bindings().bind("PlanMatrices.bigwig_profile", profile)
        call = self.doc.workflow.get_node("call-BuildGeneMatrices")
        self.bigwig_profile = call.inputs["bigwig_profile"].eval(env, WDL.StdLib.Base("1.0")).json
        self.batches = output("track_indices")
        self.indices = [[i for batch in chrom for i in batch] for chrom in self.batches]
        self.assertEqual(self.indices, expected or [[0, 1], [2, 1]])

    def write_filter_plan(self, chrom, flank, stranded):
        # Isolate count extraction from the Step 2b overlap tests. The coding
        # candidates have no masked positions. L is the fixture's lncRNA.
        lines = [line for line in self.paths[GENES].read_text().splitlines(keepends=True)
                 if line.startswith(chrom + "\t")]
        digest = hashlib.sha256("".join(lines).encode()).hexdigest()
        manifest = dict(version=1, flank_bp=flank, sample_ids=self.paths[SAMPLES].read_text().splitlines(),
                        gene_table_sha256={chrom: digest})
        if stranded:
            manifest.update(version=2, stranded=True)
        rules = {}
        for line in lines:
            _, start, end, gid, _, _ = line.split("\t")
            if gid == "L":
                rules[gid] = dict(status="not_protein_coding", mask=[], reference_bases=None, overlap_bases=None)
            else:
                rules[gid] = dict(status="candidate", mask=[], reference_bases=int(end) - int(start), overlap_bases=0)
        with zipfile.ZipFile(self.paths[PLAN], "w") as plan:
            plan.writestr("manifest.json", json.dumps(manifest))
            plan.writestr(chrom + ".json", json.dumps(rules))

    def build(self, chrom, *, fail=False, missing=None, stranded=False, **overrides):
        indices = self.indices[self.chromosomes.index(chrom)]
        values = dict(chromosome=chrom, gene_table=GENES, sample_list=SAMPLES,
                      filter_plan=PLAN, min_counts=self.min_counts, batch_index=0, samples_per_batch=100,
                      tracks=[self.uris[i] for i in indices], flank_bp=1, genes_per_batch=1,
                      bigwig_profile=self.bigwig_profile)
        values.update(overrides)
        self.write_filter_plan(chrom, values["flank_bp"], stranded)
        return self.run_stage("BuildGeneMatrices", values, fail=fail, missing=missing)

    def read_batch(self, work, chrom):
        with (work / f"{chrom}.genes.tsv").open() as f:
            names = [row["matrix"] for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)]
        with zipfile.ZipFile(work / f"{chrom}.batch-0.matrices.zip") as archive:
            self.assertEqual(archive.namelist(), names + ["filter.json", "metadata.tsv"])
            return {name: gzip.decompress(archive.read(name)).decode().splitlines() for name in names}

    def read_matrices(self, work, chrom):
        with (work / f"{chrom}.filtered.genes.tsv").open() as f:
            names = [row["matrix"] for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)]
        with tarfile.open(work / f"{chrom}.filtered_matrices.tar") as archive:
            self.assertEqual(archive.getnames(), names)
            return {name: gzip.decompress(archive.extractfile(name).read()).decode().splitlines()
                    for name in archive.getnames()}

    def blocks(self, chrom, samples_per_batch, flank=1, *, stranded=False):
        batches = self.batches[self.chromosomes.index(chrom)]
        blocks = []
        index_uri = f"gs://block-0/{chrom}.genes.tsv"
        for b, indices in enumerate(batches):
            work = self.build(chrom, tracks=[self.uris[i] for i in indices], flank_bp=flank,
                              batch_index=b, samples_per_batch=samples_per_batch, stranded=stranded)
            block = work / f"{chrom}.batch-{b}.matrices.zip"
            self.assertTrue(block.is_file())
            uri = f"gs://block-{b}/{block.name}"
            self.paths[uri] = block
            blocks.append(uri)
            if b == 0:
                self.paths[index_uri] = work / f"{chrom}.genes.tsv"
        self.assertEqual(len({Path(u).name for u in blocks}), len(blocks))
        return dict(chromosome=chrom, blocks=blocks, gene_index=index_uri, sample_list=SAMPLES,
                    min_counts=self.min_counts, required_samples=self.required_samples,
                    samples_per_batch=samples_per_batch, genes_per_batch=2)

    def merge(self, inputs, **options):
        work = self.run_stage("MergeGeneMatrices", inputs, **options)
        if not options:
            chrom = inputs["chromosome"]
            for suffix in ("filter_stats.tsv", "excluded_genes.tsv", "masked_regions.bed.gz", "coverage_settings.tsv"):
                self.assertTrue((work / f"{chrom}.{suffix}").is_file(), suffix)
        return work

    def test_sample_batches_preserve_order_header_counts_and_partial_last_block(self):
        # Fixed order differs from both input order and alphabetical order.
        self.names = ["Z.bw", "05.bw", "NA.bw", "A.bw", "K.1.bw"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        self.summaries = []
        for i, uri in enumerate(self.uris):
            self.paths[uri] = self.base / self.names[i]
            track(self.paths[uri], {"chr1": [i] * 10, "chr2": [i] * 3})
            sample = self.names[i][:-3]
            summary = f"gs://cohort/{sample}.coverage.tsv"
            self.paths[summary] = self.base / Path(summary).name
            self.paths[summary].write_text(HEADER + f"{sample}\t*\t{sample}.bw\t13\t{i*13}\n")
            self.summaries.append(summary)
        order = ["NA", "K.1", "Z", "A", "05"]
        self.plan(sample_ids=order, samples_per_batch=2, expected=[[2, 4, 0, 3, 1]] * 2)
        self.assertEqual(self.batches, [[[2, 4], [0, 3], [1]]] * 2)
        for chrom in ["chr2", "chr1"]:
            direct = self.build(chrom, samples_per_batch=5)
            merged = self.merge(self.blocks(chrom, 2))
            self.assertEqual(self.read_matrices(merged, chrom), self.read_batch(direct, chrom))
            self.assertEqual((merged / f"{chrom}.filtered.genes.tsv").read_bytes(),
                             (direct / f"{chrom}.genes.tsv").read_bytes())
        self.assertEqual(self.read_matrices(merged, "chr1")["G1.2.csv.gz"], [
            "Sample_ID,chr1:0,chr1:1,chr1:2,chr1:3,chr1:4", "NA,2,2,2,2,2",
            "K.1,4,4,4,4,4", "Z,0,0,0,0,0", "A,3,3,3,3,3", "05,1,1,1,1,1"])

    def test_sample_blocks_from_saved_rows_and_cloud_localization(self):
        self.sample_coverage(flank=1)
        self.plan_rows(samples_per_batch=1)
        args = self.blocks("chr1", 1)
        merged = self.merge(args)
        batch = self.read_batch(self.build("chr1"), "chr1")
        self.assertEqual(set(batch), {"G1.2.csv.gz", "G2.csv.gz"})
        # The G2 window contains no counts for either sample.
        self.assertEqual(self.read_matrices(merged, "chr1"), {"G1.2.csv.gz": batch["G1.2.csv.gz"]})
        for missing in [SAMPLES, args["gene_index"], *args["blocks"], "generated"]:
            self.merge(args, missing=missing)
        a, b = args["blocks"]
        for blocks in [[a], [a, a], [b, a], [a, b, a]]:
            self.merge(dict(args, blocks=blocks), fail=True)
        self.paths[SAMPLES].write_text("A.1\nB\n")
        self.merge(args, fail=True)
        self.paths[SAMPLES].write_text("B\nA.1\n")
        self.paths[args["gene_index"]].write_text("wrong index\n")
        self.merge(args, fail=True)

    def test_cross_block_chromosome_length_mismatch_even_if_windows_match(self):
        self.plan(samples_per_batch=1)
        track(self.paths[self.uris[1]], {"chr1": [0] * 11, "chr2": [0] * 3})
        self.merge(self.blocks("chr1", 1, flank=0), fail=True)

    def test_block_merge_preserves_literal_symbols_and_detects_damaged_payloads(self):
        self.plan(samples_per_batch=1)
        self.paths[GENES].write_text('chr1\t1\t4\tG\t"symbol\t+\n')
        args = self.blocks("chr1", 1)
        merged = self.merge(args)
        self.assertEqual((merged / "chr1.filtered.genes.tsv").read_bytes(),
                         self.paths[args["gene_index"]].read_bytes())
        path = self.paths[args["blocks"][1]]
        with zipfile.ZipFile(path) as block:
            member = block.read("G.csv.gz")
        damaged = bytearray(path.read_bytes())
        damaged[damaged.index(member) + len(member) // 2] ^= 1
        path.write_bytes(damaged)
        self.merge(args, fail="CRC")

    def test_archive_output_names_for_dotted_chromosome(self):
        chrom = "chr1.matrices.alt"
        env = WDL.Env.Bindings().bind("chromosome", WDL.Value.String(chrom))
        env = env.bind("batch_index", WDL.Value.Int(1))
        stdlib = WDL.StdLib.TaskOutputs("1.0")
        output = next(d for d in self.tasks["BuildGeneMatrices"].outputs if d.name == "archive")
        self.assertEqual(str(output.type), "File")
        self.assertEqual(output.expr.eval(env, stdlib).value, f"{chrom}.batch-1.matrices.zip")

        # Discover actual cloud files with the declared output globs.
        def discover(pattern):
            return WDL.Value.Array(WDL.Type.File(), [
                WDL.Value.File("gs://merge/glob/" + p.name) for p in sorted(self.base.glob(pattern.value))])

        stdlib.glob = WDL.StdLib.StaticFunction(
            "glob", [WDL.Type.String()], WDL.Type.Array(WDL.Type.File()), discover)
        outputs = {d.name: d for d in self.tasks["MergeGeneMatrices"].outputs}
        suffixes = dict(archives="filtered_matrices.tar", indexes="filtered.genes.tsv", batch_stats="batch_stats.tsv")
        prefixes = [f"{chrom}.batch-{i:06d}" for i in (1, 2)]
        (self.base / f"{chrom}.filter_stats.tsv").touch()
        for prefix in reversed(prefixes):
            for suffix in suffixes.values():
                (self.base / f"{prefix}.{suffix}").touch()
        for field, suffix in suffixes.items():
            self.assertEqual(str(outputs[field].type), "Array[File]")
            self.assertEqual(outputs[field].expr.eval(env, stdlib).json,
                             [f"gs://merge/glob/{prefix}.{suffix}" for prefix in prefixes])

    def test_factorization_scatter_resolves_missing_rank_before_the_scatter(self):
        workflow = self.doc.workflow
        call = workflow.get_node("call-FactorizeGenes")
        stdlib = WDL.StdLib.Base("1.0")
        # Cromwell treats an omitted optional input in a nested scatter as required.
        # Only the workflow-level declaration can read factorization_k here.
        rank = workflow.get_node("decl-fit_k")
        env = WDL.Env.Bindings().bind("factorization_k", WDL.Value.Null())
        self.assertEqual(rank.expr.eval(env, stdlib).value, 0)
        image = workflow.get_node("decl-fit_image")
        self.assertEqual(image.expr.eval(env.bind("factorization_image", WDL.Value.Null()), stdlib).value, "")
        ref = image.expr.eval(env.bind("factorization_image", WDL.Value.String(IMAGE)), stdlib)
        self.assertEqual(ref.value, IMAGE)
        env = WDL.Env.Bindings().bind("min_counts", WDL.Value.Int(71)).bind("fit_image", ref)
        env = env.bind("PlanMatrices.sample_list", WDL.Value.File(SAMPLES))
        files = {}
        for field, source, suffix in [
            ("matrix_archive", "archives", "filtered_matrices.tar"),
            ("gene_index", "indexes", "filtered.genes.tsv"),
            ("filter_stats", "batch_stats", "batch_stats.tsv"),
        ]:
            files[field] = [f"gs://merge/chr21.batch-{i:06d}.{suffix}" for i in (1, 2)]
            env = env.bind("MergeGeneMatrices." + source,
                           WDL.Value.Array(WDL.Type.File(), [WDL.Value.File(x) for x in files[field]]))
        self.assertEqual(call.parent.expr.eval(env.bind("fit_k", WDL.Value.Int(0)), stdlib).json, [])
        env = env.bind("fit_k", WDL.Value.Int(3))
        self.assertEqual(call.parent.expr.eval(env, stdlib).json, [0, 1])
        for i in (0, 1):
            job = env.bind(call.parent.variable, WDL.Value.Int(i))
            for name, expected in files.items():
                value = call.inputs[name].eval(job, stdlib)
                self.assertIsInstance(value, WDL.Value.File)
                self.assertEqual(value.value, expected[i])
            for name, expected in dict(sample_order=SAMPLES, k=3, min_counts=71, docker_image=IMAGE,
                                       output_prefix=f"chr21.batch-{i + 1:06d}.").items():
                self.assertEqual(call.inputs[name].eval(job, stdlib).json, expected)

    def test_require_image_digest_only_when_fitting(self):
        self.plan()
        for image in ["", "torino:latest", IMAGE[:-1], IMAGE + "'$(touch INJECTED)"]:
            self.plan(factorization_k=2, factorization_image=image, fail="factorization_image")
        self.plan(factorization_k=2, factorization_image=IMAGE)

    def test_batch_size_must_be_positive(self):
        self.plan(genes_per_archive=1, factorization_k=2, factorization_image=IMAGE)
        blocks = self.blocks("chr1", 100)
        for size in [0, -1]:
            self.plan(samples_per_batch=size, fail="samples_per_batch")
            self.plan(genes_per_archive=size, fail="genes_per_archive")
            self.plan(factorization_k=size, fail="factorization_k")
            self.merge(dict(blocks, genes_per_archive=size), fail="genes_per_archive")

    def test_two_chromosomes_across_all_samples(self):
        self.plan(gene_biotypes=["protein_coding"])
        first = self.read_batch(self.build("chr1"), "chr1")
        self.assertEqual(first, {
            "G1.2.csv.gz": ["Sample_ID,chr1:0,chr1:1,chr1:2,chr1:3,chr1:4", "B,0,1,2,3,4", "A.1,0,0,0,0,0"],
            "G2.csv.gz": ["Sample_ID,chr1:6,chr1:7,chr1:8,chr1:9", "B,6,7,8,9", "A.1,0,0,0,0"]})
        self.assertEqual(self.read_batch(self.build("chr2"), "chr2"), {
            "G3.csv.gz": ["Sample_ID,chr2:0,chr2:1,chr2:2", "B,20,21,22", "A.1,30,31,32"]})

    def test_gene_table_includes_lncRNA_but_batch_excludes_it(self):
        self.paths[GTF] = self.base / "annotation.gtf"
        self.paths[GTF].write_text(ANNOTATION)
        self.plan()
        self.assertIn("chr1\t0\t10\tL\tL\t+", self.paths[GENES].read_text())
        matrices = self.read_batch(self.build("chr1", flank_bp=0, genes_per_batch=64), "chr1")
        self.assertEqual(set(matrices), {"G1.2.csv.gz", "G2.csv.gz"})
        self.assertEqual(matrices["G1.2.csv.gz"][0], "Sample_ID,chr1:1,chr1:2,chr1:3")

    def test_intervals_crossing_gene_edges_are_clipped(self):
        with pyBigWig.open(str(self.paths[self.uris[2]]), "w") as bw:
            bw.addHeader([("chr1", 10)])
            bw.addEntries(["chr1", "chr1"], [0, 3], ends=[3, 10], values=[2.0, 12.0])
        self.plan()
        matrices = self.read_batch(self.build("chr1", flank_bp=0), "chr1")
        self.assertEqual(matrices["G1.2.csv.gz"][1], "B,2,2,12")
        self.assertEqual(matrices["G2.csv.gz"][1], "B,12,12,12")

    def sample_coverage(self, *, flank=50, gene_biotypes=None, **settings):
        self.prepare(gene_biotypes)
        self.names = ["A.1.bw", "B.bw"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        for sample in ("B", "A.1"):
            bam = self.base / f"{sample}.bam"
            make_bam(bam, records=[(0, 3, 0, "1M"), (2, 2, 0, "1M")] if sample == "B" else None)
            uri = "gs://input/" + bam.name
            self.paths[uri] = bam
            values = dict(bam=uri, sample_id=sample, gene_table=GENES, flank_bp=flank, **settings)
            work = self.run_stage("CountReadEnds", values)
            self.assertEqual([p.name for p in (work / "tracks").glob("*.bw")], [sample + ".bw"])
            self.paths[f"gs://cohort/{sample}.coverage.tsv"] = work / f"{sample}.coverage.tsv"
            for track_path in list((work / "tracks").glob("*.bw")) + list((work / "rows").glob("*.zip")):
                self.paths["gs://cohort/" + track_path.name] = track_path

    def test_required_workflow_inputs_and_optional_chromosomes(self):
        workflow = self.doc.workflow
        self.assertEqual([i.uri for i in self.doc.imports], ["factorization.wdl"])
        types = {d.name: str(d.type) for d in workflow.inputs}
        self.assertEqual(types["chromosomes"], "Array[String]?")
        self.assertEqual(types["factorization_k"], "Int?")
        self.assertEqual(types["factorization_image"], "String?")
        self.assertEqual(next(d.expr.literal.value for d in workflow.inputs if d.name == "genes_per_archive"), 50)
        required = {d.name: str(d.type) for d in workflow.inputs if not d.type.optional and d.expr is None}
        self.assertEqual(required, dict(gene_table="File", manifest="File", filter_plan="File",
                                        min_counts="Int", min_samples_pct="Float"))
        self.assertFalse({"gtf", "gene_biotypes", "sample_ids", "gene_rows",
                          "bigwigs", "coverage_summaries"}.intersection(types))
        values = dict(gene_table=GENES, manifest=MANIFEST, filter_plan=PLAN, min_counts=100,
                      min_samples_pct=3.0)
        WDL.values_from_json(values, workflow.available_inputs, workflow.required_inputs)
        for missing in values:
            with self.subTest(missing=missing), self.assertRaises(WDL.Error.InputError):
                WDL.values_from_json({k: v for k, v in values.items() if k != missing},
                                     workflow.available_inputs, workflow.required_inputs)

    def test_chromosomes_follow_gene_table_or_explicit_selection(self):
        self.prepare()
        # Include disjoint rows for chr2 and put it ahead of chr1.
        with self.paths[GENES].open("a") as table:
            table.write("chr2\t2\t3\tG4\tG4\t+\n")
        self.plan()
        self.assertEqual(self.chromosomes, ["chr2", "chr1"])
        self.plan(chromosomes=["chr1", "chr2"], expected=[[2, 1], [0, 1]])
        self.plan(chromosomes=["chr1"], expected=[[2, 1]])
        self.plan(chromosomes=["chr9"], fail="absent from the gene table")
        self.plan(chromosomes=["chr1"], missing="chromosomes")
        for selection in [[], [""], ["chr1", "chr1"]]:
            with self.subTest(selection=selection):
                self.plan(chromosomes=selection, fail=True)
        self.paths[GENES].write_text("")
        self.plan(fail="Empty gene table")

    def manifest(self, text, *, compressed=False, **options):
        self.paths[MANIFEST] = self.paths[GTF].parent / "Terra's table.tsv"
        data = text.encode()
        self.paths[MANIFEST].write_bytes(gzip.compress(data) if compressed else data)
        return self.run_stage("ReadManifest", dict(manifest=MANIFEST), **options)

    def manifest_files(self, work):
        # Read the task's metadata via simulated cloud URIs. Evaluate the actual
        # workflow declarations so a regression to Array[String] fails here.
        class WorkflowFiles(WDL.StdLib.Base):
            def _devirtualize_filename(self, filename):
                return str(work / Path(filename).name)

        stdlib = WorkflowFiles("1.0")
        blocks = {node.variable: node for node in self.doc.workflow.body if isinstance(node, WDL.Tree.Scatter)}
        groups = {"chunk_tracks": [], "chunk_names": [], "chunk_summaries": []}
        for variable, pattern in [("track_chunk", "tracks-*.tsv"), ("summary_chunk", "summaries-*.txt")]:
            for path in sorted(work.glob(pattern), reverse=True):
                uri = WDL.Value.File("gs://call-ReadManifest/" + path.name)
                env = WDL.Env.Bindings().bind(variable, uri)
                for decl in blocks[variable].body:
                    value = decl.expr.eval(env, stdlib).coerce(decl.type)
                    env = env.bind(decl.name, value)
                    if decl.name in groups:
                        if decl.name != "chunk_names":
                            self.assertEqual(str(decl.type), "Array[File]")
                            self.assertTrue(all(isinstance(f, WDL.Value.File) for f in value.value))
                        groups[decl.name].extend(value.json)
        return groups["chunk_tracks"], groups["chunk_names"], groups["chunk_summaries"]

    def test_terra_table_reuses_step_two_outputs_for_both_routes(self):
        self.sample_coverage(flank=1)
        header = "entity:v9_samples_id\tbigwig\tsummary\tunrelated"
        table = [f"{s}\tgs://cohort/{s}.bw\tgs://cohort/{s}.coverage.tsv\tignored" for s in ("B", "A.1")]
        for rows in (False, True):
            with self.subTest(rows=rows):
                lines = [header + ("\tgene_rows" if rows else "")]
                for sample, line in zip(("B", "A.1"), table):
                    paths = [f"gs://cohort/{sample}.{chrom}.rows.zip" for chrom in ("chr2", "chr1")]
                    lines.append(line + ("\t" + json.dumps(paths) if rows else ""))
                work = self.manifest("\n".join(lines) + "\n", compressed=rows)
                ids = (work / "manifest.samples.txt").read_text().splitlines()
                self.assertEqual(ids, ["B", "A.1"])
                self.uris, self.names, self.summaries = self.manifest_files(work)
                self.assertEqual(self.names, [Path(uri).name for uri in self.uris])
                self.assertEqual(len(self.summaries), 0 if rows else 2)
                self.plan(sample_ids=ids, bigwig_count=0 if rows else len(self.uris),
                          expected=[[0, 2], [1, 3]] if rows else [[0, 1], [0, 1]])
                result = self.read_batch(self.build("chr1"), "chr1")
                self.assertEqual(result["G1.2.csv.gz"][1:], ["B,0,0,0,1,0", "A.1,0,2,1,0,0"])
                self.build("chr1", missing=self.uris[self.indices[1][0]])
                if not rows:
                    self.plan(missing=self.summaries[0])

    def paired_coverage(self, *, second_mode="depth"):
        # Both genes span the same ten positions. In rf libraries, a forward
        # read 2 and its reverse read 1 contribute to the plus transcript.
        self.paths[GENES] = self.base / "paired.tsv"
        self.paths[GENES].write_text("chr1\t0\t10\tP\tP\t+\nchr1\t0\t10\tM\tM\t-\n")
        for sample, mode in (("B", "depth"), ("A.1", second_mode)):
            flags = (163, 99, 83, 147) if sample == "B" else (99, 163, 147, 83)
            uri = f"gs://input/{sample}.bam"
            self.paths[uri] = self.base / Path(uri).name
            records = [(0, 0, flags[0], "2M", "left", 6), (0, 2, flags[1], "2M", "right", 8),
                       (0, 6, flags[2], "2M", "left", 0), (0, 8, flags[3], "2M", "right", 2)]
            make_bam(self.paths[uri], records=records, sizes={"chr1": 10})
            values = dict(bam=uri, sample_id=sample, gene_table=GENES, flank_bp=0, strandedness="rf",
                          coverage_mode=mode, remove_secondary=True)
            work = self.run_stage("CountReadEnds", values)
            for path in [work / f"{sample}.coverage.tsv", *work.glob("strands/*.bw"), *work.glob("rows/*.zip")]:
                self.paths["gs://cohort/" + path.name] = path

    def paired_manifest(self, field):
        # Manifest order differs from the transcript-strand order of a batch.
        lines = [f"sample_id\t{field}\tsummary"]
        for sample in ("B", "A.1"):
            prefix = "gs://cohort/" + sample
            paths = (prefix + ".chr1.rows.zip" if field == "gene_rows" else
                     json.dumps([prefix + ".minus.bw", prefix + ".plus.bw"]))
            lines.append(f"{sample}\t{paths}\t{prefix}.coverage.tsv")
        work = self.manifest("\n".join(lines) + "\n")
        self.uris, self.names, self.summaries = self.manifest_files(work)

    def test_stranded_depth_preserves_pairs_and_sample_order_in_both_routes(self):
        self.paired_coverage()
        header = "Sample_ID" + "".join(f",chr1:{i}" for i in range(10))
        expected = {
            "P.csv.gz": [header, "B,1,1,0,0,0,0,1,1,0,0", "A.1,0,0,1,1,0,0,0,0,1,1"],
            "M.csv.gz": [header, "B,0,0,1,1,0,0,0,0,1,1", "A.1,1,1,0,0,0,0,1,1,0,0"],
        }
        for field in ("strand_bigwigs", "bigwig", "gene_rows"):
            with self.subTest(field=field):
                self.paired_manifest(field)
                rows = field == "gene_rows"
                self.plan(chromosomes=["chr1"], bigwig_count=0 if rows else 4, min_counts=4,
                          samples_per_batch=1, expected=[[0, 1]] if rows else [[1, 0, 3, 2]])
                self.assertEqual(self.batches, [[[0], [1]]] if rows else [[[1, 0], [3, 2]]])
                if not rows:
                    self.assertEqual(self.bigwig_profile, "depth:rf:true:false")
                args = self.blocks("chr1", 1, flank=0, stranded=True)
                merged = self.merge(args)
                self.assertEqual(self.read_matrices(merged, "chr1"), expected)
                self.assertEqual((merged / "chr1.coverage_settings.tsv").read_text().splitlines()[1],
                                 "chr1\tdepth\trf\ttrue\tfalse\t4")
                self.build("chr1", flank_bp=0, fail="Strand setting mismatch")
                self.build("chr1", flank_bp=0, stranded=True, missing=self.uris[0])
                self.build("chr1", flank_bp=0, stranded=True, missing="generated")
        self.paired_manifest("strand_bigwigs")
        self.plan(chromosomes=["chr1"], track_names=self.names[1:], bigwig_count=3,
                  fail="Expected one track for B on chr1 strand -")

    def test_mixed_coverage_modes_fail_at_summary_row_and_batch_checks(self):
        self.paired_coverage(second_mode="five_prime")
        self.paired_manifest("strand_bigwigs")
        self.plan(chromosomes=["chr1"], samples_per_batch=1, fail="Mixed coverage settings")
        self.paired_manifest("gene_rows")
        self.plan(chromosomes=["chr1"], samples_per_batch=1, bigwig_count=0, expected=[[0, 1]])
        self.build("chr1", flank_bp=0, stranded=True, fail="Mixed coverage settings")
        self.merge(self.blocks("chr1", 1, flank=0, stranded=True), fail="Mixed coverage settings")

    def test_stranded_filter_plan_rejects_pooled_counts(self):
        self.sample_coverage(flank=1)
        self.plan(expected=[[1, 0], [1, 0]])
        self.build("chr1", stranded=True, fail="Strand setting mismatch")
        self.plan_rows()
        self.build("chr1", stranded=True, fail="Strand setting mismatch")

    def test_pooled_depth_and_secondary_filter_use_existing_unstranded_plan(self):
        self.sample_coverage(flank=1, coverage_mode="depth", remove_secondary=True)
        self.plan(expected=[[1, 0], [1, 0]])
        self.assertEqual(self.bigwig_profile, "depth:unstranded:true:false")
        batch = self.read_batch(self.build("chr1"), "chr1")
        self.assertEqual(batch["G1.2.csv.gz"][1:], ["B,0,0,0,1,0", "A.1,0,2,2,2,1"])
        self.plan_rows()
        self.assertEqual(self.read_batch(self.build("chr1"), "chr1"), batch)

    def test_manifest_with_both_track_columns_selects_the_populated_one(self):
        header = "sample_id\tbigwig\tstrand_bigwigs\tsummary\n"
        pooled, summary = "gs://cohort/A.bw", "gs://cohort/A.coverage.tsv"
        pair = ["gs://cohort/A.plus.bw", "gs://cohort/A.minus.bw"]
        for single, strands, expected in [(pooled, "", [pooled]), (pooled, "[]", [pooled]),
                                          ("", json.dumps(pair), pair)]:
            work = self.manifest(header + f"A\t{single}\t{strands}\t{summary}\n")
            tracks, _, summaries = self.manifest_files(work)
            self.assertEqual((tracks, summaries), (expected, [summary]))
        self.manifest(header + f"A\t{pooled}\t{json.dumps(pair)}\t{summary}\n", fail="manifest")

    def test_manifest_preserves_ids_and_handles_quoted_arrays(self):
        for header in ["sample_id", "v9_samples_id", "entity:sample_id"]:
            work = self.manifest(f"{header}\tgene_rows\r\n"
                                 '001.20\t"[""gs://out/001.20.chr1.rows.zip""]"\r\n'
                                 'NA\tgs://out/NA.chr1.rows.zip\r\n')
            self.assertEqual((work / "manifest.samples.txt").read_text(), "001.20\nNA\n")
        work = self.manifest('sample_id\tbigwig\tsummary\n'
                             'B\t["gs://cohort/B.chr1.bw","gs://cohort/B.chr2.bw"]\tgs://cohort/B.coverage.tsv\n')
        self.assertEqual(len(next(work.glob("tracks-*.tsv")).read_text().splitlines()), 2)

    def test_manifest_rejects_incomplete_or_misassigned_outputs(self):
        header = "sample_id\tgene_rows\n"
        row = "A\tgs://cohort/A.chr1.rows.zip\n"
        for text in ["", header, header + row * 2, header + "A\t[]\n", header + "A\t\n",
                     header + "A\t[null]\n", header + "A\t[\n", header + "A\tA.chr1.rows.zip\n",
                     header + "A\tgs://cohort/B.chr1.rows.zip\n", header + "A\tother\textra\n",
                     header + 'A\t["gs://x/dir\\nother/A.chr1.rows.zip"]\n',
                     "sample_id\tbigwig\nA\tgs://x/A.bw\n",
                     "sample_id\tbigwig\tsummary\nA\tgs://x/A.bw\tgs://x/B.coverage.tsv\n",
                     "sample_id\tgene_rows\tbigwig\tsummary\nA\t\tgs://x/A.bw\tgs://x/A.coverage.tsv\n",
                     "sample_id\tgene_rows\tgene_rows\n", "id\tgene_rows\n" + row]:
            with self.subTest(text=text):
                self.manifest(text, fail="manifest")
        self.manifest(header + row, missing=MANIFEST)

    def test_large_manifest_splits_uri_metadata_without_changing_order(self):
        ids = [f"S{i:05d}" for i in range(3000)]
        prefix = "gs://bucket/" + "a" * 170 + "/"
        work = self.manifest("sample_id\tgene_rows\n" + "".join(
            f"{s}\t{prefix}{s}.chr1.rows.zip\n" for s in ids))
        chunks = list(work.glob("tracks-*.tsv"))
        self.assertGreater(len(chunks), 1)
        self.assertEqual((work / "manifest.samples.txt").read_text().splitlines(), ids)
        uris, names, summaries = self.manifest_files(work)
        self.assertFalse(summaries)
        self.assertEqual(names, [Path(uri).name for uri in uris])
        self.assertCountEqual(uris, [f"{prefix}{s}.chr1.rows.zip" for s in ids])

    def test_stage_one_bigwigs_and_default_padding(self):
        self.sample_coverage()
        self.plan(expected=[[1, 0], [1, 0]])
        flank = next(d.expr.literal.value for d in self.doc.workflow.inputs if d.name == "flank_bp")
        self.assertEqual(flank, 50)
        work = self.build("chr1", flank_bp=flank)
        rows = self.read_batch(work, "chr1")["G2.csv.gz"]
        self.assertEqual(rows[0].split(",")[1:], [f"chr1:{p}" for p in range(24)])
        self.assertEqual([r.split(",")[0] for r in rows[1:]], ["B", "A.1"])
        for row, expected in zip(rows[1:], [{3: 1}, {1: 2, 2: 1, 13: 1, 14: 1}]):
            counts = list(map(int, row.split(",")[1:]))
            self.assertEqual({i: n for i, n in enumerate(counts) if n}, expected)

    def plan_rows(self, **overrides):
        self.names = ["A.1.chr1.rows.zip", "B.chr2.rows.zip", "B.chr1.rows.zip", "A.1.chr2.rows.zip"]
        self.uris = ["gs://cohort/" + name for name in self.names]
        self.plan(bigwig_count=0, expected=[[1, 3], [2, 0]], **overrides)

    def test_merged_gene_rows_match_bigwigs_byte_for_byte(self):
        self.sample_coverage(flank=1)
        self.plan(expected=[[1, 0], [1, 0]])
        expected = {chrom: self.merge(self.blocks(chrom, 100)) for chrom in self.chromosomes}
        self.assertEqual(self.read_matrices(expected["chr1"], "chr1")["G1.2.csv.gz"][1:],
                         ["B,0,0,0,1,0", "A.1,0,2,1,0,0"])
        self.assertNotIn("L.csv.gz", self.read_matrices(expected["chr1"], "chr1"))
        for uri in self.uris:
            self.paths[uri].unlink()
        self.plan_rows()
        for chrom in expected:
            merged = self.merge(self.blocks(chrom, 100))
            for suffix in (".filtered_matrices.tar", ".filtered.genes.tsv", ".filter_stats.tsv",
                           ".excluded_genes.tsv"):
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

    def test_expand_coding_targets_from_existing_bigwigs(self):
        self.sample_coverage(flank=1, gene_biotypes=["protein_coding"])
        original = self.paths[GENES]
        with gzip.open(self.paths[GTF], "at") as gtf:
            gtf.write('chr1\tGT\tgene\t1\t10\t.\t+\t.\tgene_id "G4"; gene_type "protein_coding";\n')
        self.prepare()
        self.plan(expected=[[1, 0], [1, 0]])
        expanded = self.read_batch(self.build("chr1"), "chr1")
        self.assertIn("G4.csv.gz", expanded)
        self.assertNotIn("L.csv.gz", expanded)

        self.plan_rows()
        self.build("chr1", fail="Missing, unexpected or duplicate gene rows")
        self.paths[GENES] = original
        coding = self.read_batch(self.build("chr1"), "chr1")
        self.assertEqual(coding, {key: rows for key, rows in expanded.items() if key != "G4.csv.gz"})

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
        for overrides in [dict(sample_ids=["B", "B"]),
                          dict(track_names=self.names[:-1], bigwig_count=2),
                          dict(track_names=self.names + ["B.bw"], bigwig_count=4),
                          dict(bigwig_count=1), dict(bigwig_count=0), dict(track_names=[], bigwig_count=0)]:
            with self.subTest(overrides=overrides):
                self.plan(fail=True, **overrides)

    def test_localization_errors_in_both_tasks(self):
        self.plan()
        self.plan(missing="generated")
        self.plan(missing=self.summaries[0])
        self.plan(missing=GENES)
        for missing in (GENES, SAMPLES, PLAN, self.uris[2], "generated"):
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
