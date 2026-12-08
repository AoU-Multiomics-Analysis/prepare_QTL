#!/usr/bin/env python3
"""Check regional alignment input and the PacBio downsampling outputs."""

import csv
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import WDL


ROOT = Path(__file__).resolve().parents[2]
IMAGE_CLI = "/opt/pb-cpg-downsample/pb_cpg_downsample.py"
CLI = Path(os.environ.get("PB_CPG_SCRIPT", ROOT / "tools/pb_cpg_downsample/pb_cpg_downsample.py"))
DESCRIPTOR = ROOT / "workflows/methylation/PbCpgDownsample.wdl"
COHORT_DESCRIPTOR = ROOT / "workflows/methylation/PbCpgDownsampleCohort.wdl"
GCS_BAM = "gs://private-fixtures/subdir/reads%2Finput.bam"
GCS_BAI = "gs://private-fixtures/indexes/reads.bam.bai"
GCS_SAMPLE_MANIFEST = "gs://private-fixtures/sample_manifest.tsv"
GCS_NUMT_MASK = "gs://private-fixtures/masks/numt.bed"
GCS_BAM_GENERATION = "1712345678901234"
PINNED_GCS_BAM = f"gs://private-fixtures/subdir/reads%252Finput.bam?generation={GCS_BAM_GENERATION}"
TRACK_SUFFIXES = (".combined.bed.gz", ".combined.bed.gz.tbi")
EXCLUDED_PILEUP_FLAGS = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
COHORT_FIELDS = [
    "sample_id", "bam", "bai", "bam_identity", "bai_sha256", "alignment_scope", "sa_tags_preserved",
]
MANIFEST_FIELDS = [
    "run_id", "target_depth", "seed", "sampling_fraction", "median_cpg_coverage",
    "status", "combined_bed", "combined_index", "himito_fraction_max_methylation",
]
LEGACY_CALL_FIELDS = [
    "donor_id", "run_id", "target_depth", "seed", "chrom", "begin", "end",
    "coverage", "mod_score",
]
CALL_FIELDS = [*LEGACY_CALL_FIELDS, "discretized_mod_score"]
STUB_TOOLS = r"""
import gzip
import json
import os
from pathlib import Path
import sys

name = Path(sys.argv[0]).name
args = sys.argv[1:]
with open(os.environ['CALL_LOG'], 'a') as log:
    log.write(json.dumps([name, *args]) + '\n')

if args == ['--version']:
    print({'samtools': 'samtools 1.23.1', 'Himito': 'Himito 0.1.0',
           'aligned_bam_to_cpg_scores': 'aligned_bam_to_cpg_scores 3.0.0'}[name])
elif name == 'Himito':
    assert args[0] == 'filter', args
    source = Path(args[args.index('-i') + 1])
    retained = Path(args[args.index('-m') + 1])
    excluded = Path(args[args.index('-n') + 1])
    assert source.is_file() and Path(str(source) + '.bai').is_file(), args
    assert args[args.index('-c') + 1] == 'chrM', args
    assert source.read_text() == '32', args
    no_numts = os.environ.get('STUB_HIMITO_ZERO_NUMTS')
    retained_count = 15 if os.environ.get('STUB_TRUNCATE_HIMITO_OUTPUT') else 16
    retained.write_text(str(32 if no_numts else retained_count))
    if not os.environ.get('STUB_OMIT_HIMITO_NUMT_OUTPUT'):
        excluded.write_text('0' if no_numts else '16')
elif name == 'aligned_bam_to_cpg_scores':
    prefix = Path(args[args.index('--output-prefix') + 1])
    bam = Path(args[args.index('--bam') + 1])
    assert Path(str(bam) + '.bai').is_file(), args
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if prefix.name == 'full':
        cov_values = () if os.environ.get('STUB_EMPTY_FULL_BED') else (4, 9, 11, 12)
    elif os.environ.get('STUB_EMPTY_SUBSET_BED'):
        cov_values = ()
    else:
        read_count = int(bam.read_text())
        cov_values = (4, max(4, read_count - 4), max(4, read_count - 1), read_count)
    with gzip.open(f'{prefix}.combined.bed.gz', 'wt') as bed:
        bed.write('##pb-cpg-tools-version=3.0.0\n##pileup-mode=model\n')
        bed.write('##modsites-mode=denovo\n##min-coverage=4\n')
        bed.write(f"##min-mapq={args[args.index('--min-mapq') + 1]}\n")
        if os.environ.get('STUB_MULTIPLE_BASEMOD_SOURCES'):
            bed.write('##basemod-source=primrose 1.2.0\n##basemod-source=primrose 1.3.0\n')
        bed.write('#chrom\tbegin\tend\tmod_score\ttype\tcov\tdiscretized_mod_score\n')
        for start, cov in enumerate(cov_values, start=4):
            if prefix.name != 'full' and start == 7 and os.environ.get('STUB_OFF_PANEL_CPG'):
                start = 10
            discretized = '0.00' if prefix.name == 'full' else '12.50'
            bed.write(f'chrM\t{start}\t{start + 1}\t2.1\tTotal\t{cov}\t{discretized}\n')
    Path(f'{prefix}.combined.bed.gz.tbi').write_text('index')
    for suffix in ('.combined.bw', '.hap1.bed.gz', '.hap1.bed.gz.tbi', '.hap1.bw'):
        Path(f'{prefix}{suffix}').write_text('incidental output')
elif args[0] == 'view' and '-X' in args:
    source, index, contig = args[args.index('-X') + 1:]
    assert contig == 'chrM' and Path(index).is_file(), args
    if source.startswith('gs://'):
        assert source == 'gs://private-fixtures/subdir/reads%252Finput.bam?generation=1712345678901234', args
        assert os.environ.get('GCS_OAUTH_TOKEN') == 'fixture-token'
        assert os.environ.get('GCS_REQUESTER_PAYS_PROJECT') == 'fixture-billing-project'
    else:
        assert Path(source).is_file(), args
    Path(args[args.index('-o') + 1]).write_text('32')
elif args[0] == 'view' and '-c' in args:
    source = Path(next(arg for arg in args[1:] if arg.endswith('.bam')))
    if '-d' in args:
        assert args[args.index('-d') + 1] == 'ML', args
        assert args[args.index('-e') + 1] == '[MM]=~"(^|;)C[+]m[.?]?(,|;)"', args
    print(int(float(source.read_text())))
elif args[0] == 'view' and '--subsample' in args:
    fraction = float(args[args.index('--subsample') + 1])
    read_count = 0 if os.environ.get('STUB_EMPTY_DRAW') else int(int(Path(args[-1]).read_text()) * fraction)
    Path(args[args.index('-o') + 1]).write_text(str(read_count))
elif args[0] == 'view' and '-b' in args and '-F' in args:
    assert Path(args[-1]).read_text() in ('16', '32'), args
    Path(args[args.index('-o') + 1]).write_text('12')
elif args[0] == 'index':
    Path(next(arg for arg in args[1:] if arg.endswith('.bam')) + '.bai').touch()
elif args[0] == 'view' and any(flag in args for flag in ('-H', '--header-only')):
    assert Path(args[-1]).is_file(), args
    print('@HD\tVN:1.6\tSO:coordinate')
    if not os.environ.get('STUB_CHRM_ONLY_HEADER'):
        print('@SQ\tSN:chr1\tLN:500')
    print('@SQ\tSN:chrM\tLN:100')
elif args[0] == 'quickcheck':
    for path in [Path(arg) for arg in args[1:] if arg.endswith('.bam')]:
        assert path.is_file(), f'missing BAM: {path}'
else:
    raise AssertionError(args)
"""


class CloudOutputFiles(WDL.StdLib.TaskOutputs):
    def __init__(self, directory):
        super().__init__("1.0", str(directory))
        self.directory = directory
        self.generated_paths = {}
        file_array = WDL.Type.Array(WDL.Type.File())
        self.glob = WDL.StdLib.StaticFunction("glob", [WDL.Type.String()], file_array, self.discover)

    def _devirtualize_filename(self, filename):
        return str(self.directory / filename)

    def _virtualize_filename(self, filename):
        uri = f"gs://execution-outputs/generated/{Path(filename).name}"
        self.generated_paths[uri] = filename
        return uri

    def render_with_generated_files(self, task, values):
        original_eval = WDL.Expr.Apply._eval

        def map_generated_file(expression, env, library):
            value = original_eval(expression, env, library)
            if (isinstance(expression.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in self.generated_paths):
                return WDL.Value.File(self.generated_paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", map_generated_file):
            return task.command.eval(values, self).value

    def discover(self, pattern):
        return WDL.Value.Array(WDL.Type.File(), [
            WDL.Value.File(f"gs://execution-outputs/glob-files/{path.name}")
            for path in sorted(self.directory.glob(pattern.value))
        ])


class WorkflowTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name).resolve()
        self.bam = self.directory / "reads.bam"
        self.bai = self.directory / "explicit index ' $.bai"
        self.call_log = self.directory / "commands.jsonl"

    def run_cli(self, bam, bai, *args, env=None, bam_identity=None, bai_sha256=None,
                alignment_scope="whole-genome", sa_tags_preserved="true"):
        bam_identity = bam_identity or f"sha256:{self.file_digest(bam)}"
        bai_sha256 = bai_sha256 or self.file_digest(bai)
        provenance = ["--bam-identity", bam_identity, "--bai-sha256", bai_sha256,
                      "--alignment-scope", alignment_scope]
        if sa_tags_preserved is not None:
            provenance.extend(("--sa-tags-preserved", sa_tags_preserved))
        return subprocess.run(
            [sys.executable, str(CLI), "--bam", str(bam), "--bai", str(bai),
             "--contig", "chrM", "--threads", "1", *provenance, *args],
            cwd=self.directory, env=env, capture_output=True, text=True,
        )

    @staticmethod
    def file_digest(file):
        file = Path(file)
        return sha256(file.read_bytes() if file.is_file() else b"").hexdigest()

    def test_rejects_index_that_terra_did_not_localize(self):
        self.bam.touch()
        result = self.run_cli(self.bam, GCS_BAI, "--target-depth", "4", "--seed", "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("localization", result.stderr.lower())
        self.assertIn("BAI", result.stderr)

    def test_rejects_mask_that_terra_did_not_localize(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        result = self.run_cli(
            self.bam, self.bai, "--target-depth", "4", "--seed", "1",
            "--numt-mask", GCS_NUMT_MASK, env=env,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("localization", result.stderr.lower())
        self.assertIn("NUMT mask", result.stderr)
        self.assertFalse(self.call_log.exists())

    def test_index_digest_mismatch_fails_before_native_open(self):
        self.bam.touch()
        self.bai.write_bytes(b"localized index bytes")
        env = self.install_stub_tools()
        result = self.run_cli(
            self.bam, self.bai, "--target-depth", "4", "--seed", "1",
            bai_sha256=sha256(b"other index bytes").hexdigest(), env=env,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("bai", result.stderr.lower())
        self.assertIn("does not match", result.stderr.lower())
        self.assertFalse(self.call_log.exists())

    def test_bam_digest_mismatch_fails_before_native_open(self):
        self.bam.write_bytes(b"localized bam bytes")
        self.bai.touch()
        env = self.install_stub_tools()
        result = self.run_cli(
            self.bam, self.bai, "--target-depth", "4", "--seed", "1",
            bam_identity=f"sha256:{sha256(b'other bam bytes').hexdigest()}", env=env,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("bam", result.stderr.lower())
        self.assertIn("does not match", result.stderr.lower())
        self.assertFalse(self.call_log.exists())

    def test_missing_sa_attestation_fails_before_native_open(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        result = self.run_cli(
            self.bam, self.bai, "--target-depth", "4", "--seed", "1", sa_tags_preserved=None, env=env,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("sa-tags-preserved", result.stderr)
        self.assertFalse(self.call_log.exists())

    def test_chrm_only_header_stops_before_himito(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_CHRM_ONLY_HEADER"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("whole-genome", result.stderr.lower())
        self.assertTrue(any("-H" in args or "--header-only" in args for args in self.commands()))
        self.assertFalse(any(args[0] == "Himito" for args in self.commands()))
        self.assertFalse((self.directory / "output").exists())

    def test_attested_whole_genome_input_can_have_zero_numt_candidates(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_HIMITO_ZERO_NUMTS"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "10", "--seed", "1", env=env)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (self.directory / "output/filter_summary.tsv").open() as handle:
            row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(int(row["numt_alignments"]), 0)
        self.assertEqual(row["bam_identity"], f"sha256:{self.file_digest(self.bam)}")
        self.assertEqual(row["bai_sha256"], self.file_digest(self.bai))
        self.assertEqual(row["alignment_scope"], "whole-genome")
        self.assertEqual(row["sa_tags_preserved"].lower(), "true")

    def write_sample_manifest(self, rows):
        manifest = self.directory / "sample manifest ' $.tsv"
        with manifest.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(COHORT_FIELDS)
            writer.writerows(rows)
        return manifest

    def run_manifest_validation(self, rows):
        manifest = self.write_sample_manifest(rows)
        return subprocess.run(
            [sys.executable, str(CLI), "--validate-manifest", str(manifest)],
            cwd=self.directory, capture_output=True, text=True,
        )

    def test_cohort_manifest_rejects_invalid_input_provenance(self):
        valid = ["sample_01", GCS_BAM, GCS_BAI, f"generation:{GCS_BAM_GENERATION}", "a" * 64,
                 "whole-genome", "true"]
        for field, value in (
            ("bam", "/tmp/local.bam"),
            ("bai", "/tmp/local.bai"),
            ("bam_identity", "generation:0"),
            ("bai_sha256", "not-a-digest"),
            ("alignment_scope", "chrM-only"),
            ("sa_tags_preserved", "false"),
        ):
            with self.subTest(field=field):
                row = valid.copy()
                row[COHORT_FIELDS.index(field)] = value
                result = self.run_manifest_validation([row])
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertNotIn("unrecognized arguments", result.stderr)
                self.assertFalse((self.directory / "validated_samples.tsv").exists())

    def test_cohort_localizes_manifest_and_passes_paired_cloud_files(self):
        rows = [
            ("sample_02", "gs://fixture-data/reads02.bam", "gs://fixture-index/reads02.bai",
             "generation:42", "b" * 64, "whole-genome", "true"),
            ("sample_01", GCS_BAM, GCS_BAI, f"generation:{GCS_BAM_GENERATION}", "a" * 64,
             "whole-genome", "true"),
        ]
        manifest = self.write_sample_manifest(rows)
        document = WDL.load(str(COHORT_DESCRIPTOR))
        workflow = document.workflow
        task = next(task for task in document.tasks if task.name == "ValidateCohortSampleManifest")
        self.assertIsInstance(workflow.available_inputs["sample_manifest"].type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["sample_manifest"].type, WDL.Type.File)
        self.assertEqual({decl.name: str(decl.type) for decl in workflow.outputs if not decl.type.optional}, {
            "sample_ids": "Array[String]", "run_manifests": "Array[File]",
            "filter_summaries": "Array[File]", "combined_beds": "Array[Array[File]]",
            "combined_indexes": "Array[Array[File]]", "cpg_calls": "File",
        })

        library = CloudOutputFiles(self.directory)
        values = WDL.values_from_json(
            {"sample_manifest": GCS_SAMPLE_MANIFEST, "docker_image": "fixture:latest",
             "numt_mask": GCS_NUMT_MASK},
            workflow.available_inputs,
        )
        for decl in workflow.inputs:
            if not values.has_binding(decl.name):
                value = decl.expr.eval(values, library) if decl.expr is not None else WDL.Value.Null()
                values = values.bind(decl.name, value)
        validation = next(node for node in workflow.body if isinstance(node, WDL.Tree.Call))
        task_inputs = WDL.Env.Bindings()
        for name, expression in validation.inputs.items():
            task_inputs = task_inputs.bind(name, expression.eval(values, library))
        localized = WDL.Value.rewrite_env_paths(
            task_inputs, lambda file: str(manifest) if file.value == GCS_SAMPLE_MANIFEST else file.value,
        )
        command = task.command.eval(localized, library).value
        self.assertNotIn(GCS_SAMPLE_MANIFEST, command)
        result = subprocess.run(["bash", "-c", command], cwd=self.directory,
                                env=self.install_stub_tools(), capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

        for decl in task.outputs:
            values = values.bind(f"{validation.name}.{decl.name}", decl.expr.eval(localized, library).coerce(decl.type))
        scatter = next(node for node in workflow.body if isinstance(node, WDL.Tree.Scatter))
        scatter_rows = scatter.expr.eval(values, library)
        child = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
        self.assertIsInstance(child.callee.available_inputs["bam"].type, WDL.Type.File)
        self.assertIsInstance(child.callee.available_inputs["bai"].type, WDL.Type.File)
        self.assertEqual(scatter_rows.json, [list(row) for row in rows])
        for row, expected in zip(scatter_rows.value, rows, strict=True):
            with self.subTest(sample=expected[0]):
                row_bindings = values.bind(scatter.variable, row)
                for decl in scatter.body:
                    if isinstance(decl, WDL.Tree.Decl):
                        value = decl.expr.eval(row_bindings, library).coerce(decl.type)
                        row_bindings = row_bindings.bind(decl.name, value)
                self.assertEqual(row_bindings["sample_id"].value, expected[0])
                self.assertEqual(child.inputs["sample_id"].eval(row_bindings, library).value, expected[0])
                mask = child.inputs["numt_mask"].eval(row_bindings, library)
                self.assertIsInstance(mask, WDL.Value.File)
                self.assertEqual(mask.value, GCS_NUMT_MASK)
                for field in ("bam", "bai"):
                    self.assertIsInstance(child.inputs[field].eval(row_bindings, library), WDL.Value.File)
                for field, value in zip(COHORT_FIELDS[1:], expected[1:], strict=True):
                    expected_value = value == "true" if field == "sa_tags_preserved" else value
                    self.assertEqual(child.inputs[field].eval(row_bindings, library).value, expected_value)

    def test_cohort_merges_localized_call_tables(self):
        document = WDL.load(str(COHORT_DESCRIPTOR))
        merge = next(
            node for node in document.workflow.body
            if isinstance(node, WDL.Tree.Call) and node.callee.name == "MergeCpGCalls"
        )
        task = merge.callee
        self.assertIsInstance(task.available_inputs["call_tables"].type.item_type, WDL.Type.File)
        call_output = next(decl for decl in task.outputs if decl.name == "cpg_calls")
        self.assertIsInstance(call_output.type, WDL.Type.File)
        library = CloudOutputFiles(self.directory)
        cloud_paths = [f"gs://call-outputs/{sample}/cpg_calls.tsv.gz" for sample in ("sample_02", "sample_01")]
        new_rows = [
            ("sample_02", "full", "", "", "chrM", "4", "5", "40", "2.1", "2.50"),
            ("sample_02", "depth_8_seed_3", "8", "3", "chrM", "4", "5", "9", "3.0", ""),
        ]
        legacy_row = ("sample_01", "full", "", "", "chrM", "7", "8", "36", "1.5")
        paths = [self.directory / f"sample calls {index} ' $.tsv.gz" for index in range(len(cloud_paths))]
        samples = [(CALL_FIELDS, new_rows), (LEGACY_CALL_FIELDS, [legacy_row])]
        for path, (fields, sample_rows) in zip(paths, samples, strict=True):
            with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(fields)
                writer.writerows(sample_rows)
        library_paths = dict(zip(cloud_paths, map(str, paths), strict=True))
        workflow_values = WDL.Env.Bindings().bind(
            "downsample.cpg_calls", WDL.Value.Array(WDL.Type.File(), list(map(WDL.Value.File, cloud_paths)))
        ).bind("docker_image", WDL.Value.String("fixture:latest")).bind("disk_gib", WDL.Value.Int(20))
        call_values = WDL.Env.Bindings()
        for name, expr in merge.inputs.items():
            call_values = call_values.bind(name, expr.eval(workflow_values, library))
        self.assertEqual(call_values["call_tables"].json, cloud_paths)
        env = self.install_stub_tools()
        unresolved = subprocess.run(
            ["bash", "-c", library.render_with_generated_files(task, call_values)],
            cwd=self.directory, env=env, capture_output=True, text=True,
        )
        self.assertNotEqual(unresolved.returncode, 0, unresolved.stdout + unresolved.stderr)
        self.assertIn("localization", unresolved.stderr.lower())
        self.assertFalse((self.directory / "cpg_calls.tsv.gz").exists())

        localized = WDL.Value.rewrite_env_paths(call_values, lambda file: library_paths[file.value])
        command = library.render_with_generated_files(task, localized)
        result = subprocess.run(["bash", "-c", command], cwd=self.directory, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        path = self.directory / call_output.expr.eval(localized, library).coerce(call_output.type).value
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            self.assertEqual(
                list(csv.reader(handle, delimiter="\t")),
                [CALL_FIELDS, *map(list, new_rows), [*legacy_row, ""]],
            )

    def test_merge_rejects_malformed_rows_before_publication(self):
        path = self.directory / "input.tsv.gz"
        paths = self.directory / "inputs.txt"
        paths.write_text(f"{path}\n", encoding="utf-8")
        legacy_row = ["sample", "full", "", "", "chrM", "4", "5", "40", "2.1"]
        for row, issue in (
            (legacy_row, "wrong number of fields"),
            ([*legacy_row, "0", "extra"], "wrong number of fields"),
            ([*legacy_row, "NaN"], "between 0 and 100"),
            ([*legacy_row, "not-a-number"], "numeric"),
        ):
            with self.subTest(row=row):
                with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                    writer.writerows((CALL_FIELDS, row))
                result = subprocess.run(
                    [sys.executable, str(CLI), "--merge-call-tables", str(paths)],
                    cwd=self.directory, capture_output=True, text=True,
                )
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn(issue, result.stderr)
                self.assertFalse((self.directory / "cpg_calls.tsv.gz").exists())

    def test_himito_cutoff_defaults_to_alignment_only(self):
        workflow = WDL.load(str(DESCRIPTOR)).workflow
        self.assertIn("fraction_max_methylation", workflow.available_inputs)
        cutoff = workflow.available_inputs["fraction_max_methylation"]
        self.assertIsInstance(cutoff.type, WDL.Type.Float)
        self.assertEqual(cutoff.expr.literal.value, 1.0)

    def test_himito_cutoff_rejects_invalid_fractions(self):
        for fraction in ('-0.1', '1.01', 'nan', 'inf'):
            with self.subTest(fraction=fraction):
                result = self.run_cli(
                    self.bam, self.bai, "--target-depth", "4", "--seed", "1",
                    "--fraction-max-methylation", fraction,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("fraction-max-methylation", result.stderr)
                self.assertNotIn("unrecognized arguments", result.stderr)
        self.assertFalse((self.directory / "output").exists())

    def test_missing_himito_output_stops_publication(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_OMIT_HIMITO_NUMT_OUTPUT"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        calls = self.commands()
        self.assertEqual(sum(args[:2] == ["Himito", "filter"] for args in calls), 1)
        self.assertFalse(any(args[0] == "aligned_bam_to_cpg_scores" for args in calls))
        self.assertFalse((self.directory / "output").exists())

    def test_truncated_himito_partition_stops_publication_below_read_cap(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_TRUNCATE_HIMITO_OUTPUT"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Himito Filter alignment counts do not match the input below its read cap", result.stderr)
        calls = self.commands()
        self.assertTrue(any(args[:2] == ["samtools", "quickcheck"] for args in calls))
        self.assertFalse(any(args[0] == "aligned_bam_to_cpg_scores" for args in calls))
        self.assertFalse((self.directory / "output").exists())

    def test_header_only_full_pileup_stops_sampling_and_publication(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_EMPTY_FULL_BED"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("full", result.stderr.lower())
        self.assertIn("cpg", result.stderr.lower())
        calls = self.commands()
        self.assertEqual(sum(args[0] == "aligned_bam_to_cpg_scores" for args in calls), 1)
        self.assertFalse(any("--subsample" in args for args in calls))
        self.assertFalse((self.directory / "output").exists())

    def test_export_accepts_more_than_one_base_modification_source(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_MULTIPLE_BASEMOD_SOURCES"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with gzip.open(self.directory / "output/cpg_calls.tsv.gz", "rt", encoding="utf-8") as stream:
            self.assertEqual(len(list(csv.DictReader(stream, delimiter="\t"))), 8)

    def test_header_only_downsample_has_a_track_and_no_median(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_EMPTY_SUBSET_BED"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        runs = self.read_manifest()
        self.assert_published_outputs(runs, ("full", "depth_4_seed_1"))
        self.assertEqual(runs["depth_4_seed_1"]["median_cpg_coverage"], "")
        self.assertEqual({row["run_id"] for row in self.read_call_table()}, {"full"})

    def test_empty_draw_has_no_tracks_or_median(self):
        self.bam.touch()
        self.bai.touch()
        env = self.install_stub_tools()
        env["STUB_EMPTY_DRAW"] = "1"
        result = self.run_cli(self.bam, self.bai, "--target-depth", "4", "--seed", "1", env=env)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        runs = self.read_manifest()
        self.assert_published_outputs(runs, ("full",))
        row = runs["depth_4_seed_1"]
        self.assertEqual(row["status"], "no_eligible_reads")
        self.assertAlmostEqual(float(row["sampling_fraction"]), 0.4)
        self.assertEqual(float(row["himito_fraction_max_methylation"]), 1.0)
        self.assertEqual((row["median_cpg_coverage"], row["combined_bed"], row["combined_index"]), ("", "", ""))
        self.assertEqual(sum(args[0] == "aligned_bam_to_cpg_scores" for args in self.commands()), 1)
        self.assertEqual({row["run_id"] for row in self.read_call_table()}, {"full"})

    def install_stub_tools(self):
        binary_directory = self.directory / "bin"
        binary_directory.mkdir()
        for tool in ("samtools", "Himito", "aligned_bam_to_cpg_scores"):
            executable = binary_directory / tool
            executable.write_text(f"#!{sys.executable}\n{STUB_TOOLS}")
            executable.chmod(0o755)
        python = binary_directory / "python3"
        python.write_text(
            f"#!{sys.executable}\n"
            "import os, sys\n"
            f"if sys.argv[1:2] == [{IMAGE_CLI!r}]:\n"
            f"    sys.argv[1] = {str(CLI)!r}\n"
            "os.execv(sys.executable, [sys.executable, *sys.argv[1:]])\n"
        )
        python.chmod(0o755)
        return dict(os.environ, PATH=f"{binary_directory}{os.pathsep}{os.environ['PATH']}",
                    CALL_LOG=str(self.call_log), GCS_OAUTH_TOKEN="fixture-token")

    def commands(self):
        return [json.loads(line) for line in self.call_log.read_text().splitlines()]

    def read_manifest(self):
        with (self.directory / "output/run_manifest.tsv").open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(reader.fieldnames, MANIFEST_FIELDS)
            rows = list(reader)
        for row in rows:
            self.assertEqual(set(row), set(MANIFEST_FIELDS))
            self.assertNotIn(None, row.values())
        runs = {row["run_id"]: row for row in rows}
        self.assertEqual(len(runs), len(rows), "run_manifest.tsv contains duplicate run IDs")
        return runs

    def read_call_table(self):
        path = self.directory / "output/cpg_calls.tsv.gz"
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(reader.fieldnames, CALL_FIELDS)
            return list(reader)

    def assert_published_outputs(self, runs, run_ids):
        output = self.directory / "output"
        expected_files = {"run_manifest.tsv", "filter_summary.tsv", "cpg_calls.tsv.gz"}
        self.assertEqual({run_id for run_id, row in runs.items() if row["status"] == "complete"}, set(run_ids))
        for run_id in run_ids:
            row = runs[run_id]
            manifest_files = (row["combined_bed"], row["combined_index"])
            self.assertEqual(manifest_files, tuple(run_id + suffix for suffix in TRACK_SUFFIXES))
            expected_files.update(manifest_files)
        self.assertEqual({item.name for item in output.iterdir()}, expected_files)
        for filename in expected_files:
            self.assertTrue((output / filename).is_file(), filename)

    def test_terra_command_maps_index_and_streams_one_region(self):
        document = WDL.load(str(DESCRIPTOR))
        self.assertEqual(document.wdl_version, "1.0")
        workflow = document.workflow
        task, = document.tasks
        self.assertEqual(task.name, "DownsampleAndPileup")
        expected_outputs = {"run_manifest", "filter_summary", "combined_beds", "combined_indexes", "cpg_calls"}
        self.assertEqual({decl.name for decl in task.outputs}, expected_outputs)
        self.assertEqual({decl.name for decl in workflow.outputs}, expected_outputs)
        self.assertTrue(task.parameter_meta["bam"]["localization_optional"])
        self.assertNotIn("localization_optional", task.parameter_meta["bai"])
        self.assertIsInstance(task.available_inputs["bam"].type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["bai"].type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["numt_mask"].type, WDL.Type.File)
        self.assertTrue(task.available_inputs["numt_mask"].type.optional)
        available_inputs = workflow.available_inputs
        self.assertEqual(available_inputs["contig"].expr.literal.value, "chrM")
        self.assertEqual(available_inputs["min_mapq"].expr.literal.value, 1)
        self.assertEqual([value.value for value in available_inputs["target_depths"].expr.literal.value],
                         [4, 6, 8, 10, 12, 15, 20, 30])
        self.assertEqual([value.value for value in available_inputs["seeds"].expr.literal.value], [1])

        self.bai.touch()
        mask = self.directory / "localized NUMT mask ' $.bed"
        mask.write_text("chrM\t8\t9\n", encoding="utf-8")
        values = WDL.values_from_json(
            {"bam": GCS_BAM, "bai": GCS_BAI, "bam_identity": f"generation:{GCS_BAM_GENERATION}",
             "bai_sha256": self.file_digest(self.bai), "alignment_scope": "whole-genome",
             "sa_tags_preserved": True, "target_depths": [4, 8, 10, 32], "seeds": [3, 11],
             "threads": 1, "min_mapq": 30, "docker_image": "fixture:latest",
             "billing_project": "fixture-billing-project", "fraction_max_methylation": 0.35,
             "numt_mask": GCS_NUMT_MASK, "sample_id": "test_sample"},
            available_inputs,
        )
        stdlib = WDL.StdLib.Base("1.0", str(self.directory))
        for decl in workflow.inputs:
            if not values.has_binding(decl.name) and decl.expr is not None:
                values = values.bind(decl.name, decl.expr.eval(values, stdlib))
        call = next(node for node in workflow.body if isinstance(node, WDL.Tree.Call))
        call_values = WDL.Env.Bindings()
        for name, expr in call.inputs.items():
            call_values = call_values.bind(name, expr.eval(values, stdlib))
        local_paths = {GCS_BAI: str(self.bai), GCS_NUMT_MASK: str(mask)}
        values = WDL.Value.rewrite_env_paths(
            call_values, lambda file: local_paths.get(file.value, file.value),
        )
        command = task.command.eval(values, stdlib).value
        self.assertNotIn(GCS_NUMT_MASK, command)
        env = self.install_stub_tools()
        env["STUB_OFF_PANEL_CPG"] = "1"
        result = subprocess.run(
            ["bash", "-c", command], cwd=self.directory, env=env,
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

        calls = self.commands()
        extraction, = [args for args in calls if args[:2] == ["samtools", "view"] and "-X" in args]
        self.assertEqual(extraction[-3:], [PINNED_GCS_BAM, str(self.bai), "chrM"])
        partition, = [args for args in calls if args[:2] == ["Himito", "filter"]]
        self.assertGreater(calls.index(partition), calls.index(extraction))
        self.assertEqual(partition[partition.index("-i") + 1], extraction[extraction.index("-o") + 1])
        self.assertAlmostEqual(float(partition[partition.index("--fraction-max-methylation") + 1]), 0.35)
        retained = partition[partition.index("-m") + 1]
        partition_counts = [args for args in calls if args[:2] == ["samtools", "view"]
                            and "-c" in args and "-F" in args and "-d" not in args
                            and args[args.index("-F") + 1] == "UNMAP,SECONDARY"]
        self.assertEqual(len(partition_counts), 3)
        eligibility_filter, = [args for args in calls if args[:2] == ["samtools", "view"]
                               and "-b" in args and "-F" in args and "-c" not in args]
        eligible = eligibility_filter[eligibility_filter.index("-o") + 1]
        self.assertEqual(eligibility_filter[-1], retained)
        self.assertEqual(eligibility_filter[eligibility_filter.index("-q") + 1], "30")
        self.assertEqual(eligibility_filter[eligibility_filter.index("-F") + 1], EXCLUDED_PILEUP_FLAGS)
        self.assertGreater(calls.index(eligibility_filter), calls.index(partition))
        samplings = [args for args in calls if args[:2] == ["samtools", "view"] and "--subsample" in args]
        self.assertCountEqual([
            (float(args[args.index("--subsample") + 1]), int(args[args.index("--subsample-seed") + 1]))
            for args in samplings
        ], [(0.4, 3), (0.4, 11), (0.8, 3), (0.8, 11)])
        self.assertEqual({args[-1] for args in samplings}, {eligible})
        self.assertFalse(any(args[:2] == ["samtools", "coverage"] for args in calls))
        pileups = [args for args in calls if args[0] == "aligned_bam_to_cpg_scores" and "--bam" in args]
        self.assertEqual(len(pileups), 5)
        full_pileup, *subset_pileups = pileups
        self.assertEqual(Path(full_pileup[full_pileup.index("--output-prefix") + 1]).name, "full")
        self.assertEqual(full_pileup[full_pileup.index("--bam") + 1], eligible)
        self.assertGreater(calls.index(full_pileup), calls.index(eligibility_filter))
        self.assertLess(calls.index(full_pileup), calls.index(samplings[0]))
        for sampling, pileup in zip(samplings, subset_pileups, strict=True):
            self.assertEqual(pileup[pileup.index("--bam") + 1], sampling[sampling.index("-o") + 1])
            self.assertLess(calls.index(sampling), calls.index(pileup))
        for args in pileups:
            self.assertEqual(args[args.index("--pileup-mode") + 1], "model")
            self.assertEqual(args[args.index("--modsites-mode") + 1], "denovo")
            self.assertEqual(args[args.index("--min-coverage") + 1], "4")
            self.assertEqual(args[args.index("--min-mapq") + 1], "30")
            self.assertNotIn(GCS_BAM, args)
            self.assertNotIn(PINNED_GCS_BAM, args)

        runs = self.read_manifest()
        complete = ["full", "depth_4_seed_3", "depth_4_seed_11", "depth_8_seed_3", "depth_8_seed_11"]
        self.assert_published_outputs(runs, complete)
        self.assertEqual({float(row["himito_fraction_max_methylation"]) for row in runs.values()}, {0.35})
        self.assertEqual(float(runs["full"]["median_cpg_coverage"]), 10)
        self.assertEqual(float(runs["depth_4_seed_3"]["sampling_fraction"]), 0.4)
        self.assertEqual(float(runs["depth_4_seed_3"]["median_cpg_coverage"]), 4)
        self.assertEqual(float(runs["depth_8_seed_11"]["sampling_fraction"]), 0.8)
        self.assertEqual(float(runs["depth_8_seed_11"]["median_cpg_coverage"]), 6.5)
        for depth in (10, 32):
            for seed in (3, 11):
                skipped = runs[f"depth_{depth}_seed_{seed}"]
                self.assertEqual(skipped["status"], "skipped_insufficient_depth")
                self.assertEqual((skipped["median_cpg_coverage"], skipped["combined_bed"],
                                  skipped["combined_index"]), ("", "", ""))

        exported = self.read_call_table()
        self.assertCountEqual(
            [(row["run_id"], row["begin"]) for row in exported],
            [(run_id, str(start)) for run_id in complete for start in (4, 5, 6)],
        )
        self.assertEqual({row["donor_id"] for row in exported}, {"test_sample"})
        full_call, = [row for row in exported if row["run_id"] == "full" and row["begin"] == "6"]
        self.assertEqual(full_call, {
            "donor_id": "test_sample", "run_id": "full", "target_depth": "", "seed": "",
            "chrom": "chrM", "begin": "6", "end": "7", "coverage": "11", "mod_score": "2.1",
            "discretized_mod_score": "0.00",
        })
        draw_call, = [row for row in exported if row["run_id"] == "depth_8_seed_11" and row["begin"] == "6"]
        self.assertEqual(draw_call, {
            "donor_id": "test_sample", "run_id": "depth_8_seed_11", "target_depth": "8", "seed": "11",
            "chrom": "chrM", "begin": "6", "end": "7", "coverage": "8", "mod_score": "2.1",
            "discretized_mod_score": "12.50",
        })

        cloud = CloudOutputFiles(self.directory)
        summary = next(decl for decl in task.outputs if decl.name == "filter_summary")
        self.assertIsInstance(summary.type, WDL.Type.File)
        self.assertIsInstance(next(decl for decl in workflow.outputs if decl.name == "filter_summary").type,
                              WDL.Type.File)
        summary_path = self.directory / summary.expr.eval(values, cloud).coerce(summary.type).value
        self.assertEqual(summary_path.name, "filter_summary.tsv")
        with summary_path.open() as handle:
            filter_row, = csv.DictReader(handle, delimiter="\t")
        self.assertAlmostEqual(float(filter_row["fraction_max_methylation"]), 0.35)
        self.assertEqual([int(filter_row[key]) for key in (
            "input_alignments", "retained_alignments", "numt_alignments",
        )], [32, 16, 16])
        self.assertEqual(filter_row["bam_identity"], f"generation:{GCS_BAM_GENERATION}")
        self.assertEqual(filter_row["bai_sha256"], self.file_digest(self.bai))
        self.assertEqual(filter_row["alignment_scope"], "whole-genome")
        self.assertEqual(filter_row["sa_tags_preserved"].lower(), "true")
        for output_name, suffix in zip(("combined_beds", "combined_indexes"), TRACK_SUFFIXES):
            decl = next(decl for decl in task.outputs if decl.name == output_name)
            self.assertIsInstance(decl.type, WDL.Type.Array)
            self.assertIsInstance(decl.type.item_type, WDL.Type.File)
            discovered = decl.expr.eval(values, cloud).coerce(decl.type).json
            self.assertCountEqual(discovered, [
                f"gs://execution-outputs/glob-files/{run_id}{suffix}" for run_id in complete
            ])

    def test_no_file_writes_at_workflow_scope(self):
        for descriptor in (DESCRIPTOR, COHORT_DESCRIPTOR):
            with self.subTest(descriptor=descriptor.name):
                document = WDL.load(str(descriptor))
                pending = [document.workflow]
                while pending:
                    node = pending.pop()
                    if isinstance(node, WDL.Expr.Apply):
                        self.assertFalse(node.function_name.startswith("write_"), node.pos)
                    pending.extend(node.children)

    @unittest.skipUnless(os.environ.get("PB_CPG_REAL") == "1", "requires the published tool image")
    def test_real_tools_replay_methylation_on_seeded_reads(self):
        self.assertIsNotNone(shutil.which("samtools"))
        self.assertIsNotNone(shutil.which("Himito"))
        self.assertIsNotNone(shutil.which("aligned_bam_to_cpg_scores"))
        read_count = 256
        cpg_count = 80
        sequence = "ACG" * cpg_count
        quality = "I" * len(sequence)
        sam = self.directory / "fixture.sam"
        mm = "MM:Z:C+m.," + ",".join(["0"] * cpg_count) + ";"
        with sam.open("w") as handle:
            handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n@SQ\tSN:chrM\tLN:{len(sequence)}\n")
            for contig, count in (("chr1", 1), ("chrM", read_count)):
                for idx in range(count):
                    ml = "ML:B:C," + ",".join(["230" if idx % 2 else "25"] * cpg_count)
                    handle.write(
                        f"{contig}_{idx}\t0\t{contig}\t1\t60\t{len(sequence)}M\t*\t0\t0\t"
                        f"{sequence}\t{quality}\t{mm}\t{ml}\n"
                    )
            # This candidate has low ML values. Only its nuclear SA tag marks it for exclusion.
            ml = "ML:B:C," + ",".join(["25"] * cpg_count)
            handle.write(
                f"numt_candidate\t0\tchrM\t1\t60\t{len(sequence)}M\t*\t0\t0\t"
                f"{sequence}\t{quality}\t{mm}\t{ml}\tSA:Z:chr1,20,+,120M120S,60,0;\n"
            )
            # A retained QNAME can still have overlapping secondary and supplementary
            # records. These and the other excluded records must add no CpG support.
            flagged = [
                ("chrM_1", 256, 60),
                ("chrM_1", 2048, 60),
                ("duplicate", 1024, 60),
                ("failed_qc", 512, 60),
                ("low_mapq", 0, 0),
            ]
            high_ml = "ML:B:C," + ",".join(["230"] * cpg_count)
            for qname, flag, mapq in flagged:
                handle.write(
                    f"{qname}\t{flag}\tchrM\t1\t{mapq}\t{len(sequence)}M\t*\t0\t0\t"
                    f"{sequence}\t{quality}\t{mm}\t{high_ml}\n"
                )
        subprocess.run(["samtools", "view", "-b", "-o", self.bam, sam], check=True)
        subprocess.run(["samtools", "index", "-o", self.bai, self.bam], check=True)

        def sampled_read_count(seed, target):
            return int(subprocess.check_output([
                "samtools", "view", "-c", "--subsample", str(target / read_count),
                "--subsample-seed", str(seed), "-q", "1", "-F", EXCLUDED_PILEUP_FLAGS,
                "-e", 'qname != "numt_candidate"',
                "-X", self.bam, self.bai, "chrM",
            ], text=True))

        # Nonzero seeds can hash differently on different C libraries. Find a draw
        # with one to three reads so the model has no sites at its four-read floor.
        seed = next(seed for seed in range(32) if 0 < sampled_read_count(seed, 1) < 4)
        args = ("--target-depth", "24", "--target-depth", "1", "--seed", str(seed))
        result = self.run_cli(self.bam, self.bai, *args)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        full, sampled, sparse = "full", f"depth_24_seed_{seed}", f"depth_1_seed_{seed}"
        runs = self.read_manifest()
        self.assert_published_outputs(runs, (full, sampled, sparse))
        self.assertEqual(float(runs[full]["median_cpg_coverage"]), read_count)
        with (self.directory / "output/filter_summary.tsv").open() as handle:
            filter_row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(float(filter_row["fraction_max_methylation"]), 1.0)
        self.assertEqual(int(filter_row["numt_alignments"]), 1)
        self.assertEqual(int(filter_row["retained_alignments"]), read_count + 4)
        self.assertAlmostEqual(float(runs[sampled]["sampling_fraction"]), 24 / read_count)
        self.assertEqual(runs[sparse]["median_cpg_coverage"], "")

        def bed_rows(run_id):
            with gzip.open(self.directory / "output" / runs[run_id]["combined_bed"], "rt") as bed:
                return [line.rstrip().split("\t") for line in bed if not line.startswith("#")]

        full_rows = bed_rows(full)
        sampled_rows = bed_rows(sampled)
        self.assertEqual(bed_rows(sparse), [])
        self.assertGreater(len(full_rows), 0)
        self.assertEqual([row[:3] for row in sampled_rows], [row[:3] for row in full_rows])
        self.assertEqual({row[0] for row in full_rows}, {"chrM"})
        self.assertEqual({int(row[5]) for row in full_rows}, {read_count})
        sampled_coverage = sampled_read_count(seed, 24)
        self.assertEqual({int(row[5]) for row in sampled_rows}, {sampled_coverage})
        self.assertEqual(float(runs[sampled]["median_cpg_coverage"]), sampled_coverage)
        self.assertLess(int(sampled_rows[0][5]), read_count)
        calls = self.read_call_table()
        self.assertEqual({row["donor_id"] for row in calls}, {"sample"})
        self.assertCountEqual(
            [(row["run_id"], row["begin"], int(row["coverage"]), float(row["mod_score"]),
              float(row["discretized_mod_score"])) for row in calls],
            [(run_id, row[1], int(row[5]), float(row[3]), float(row[8]))
             for run_id, rows in ((full, full_rows), (sampled, sampled_rows)) for row in rows],
        )

        shutil.rmtree(self.directory / "output")
        result = self.run_cli(self.bam, self.bai, *args)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(sampled_rows, bed_rows(sampled))

        shutil.rmtree(self.directory / "output")
        result = self.run_cli(
            self.bam, self.bai, "--target-depth", str(read_count), "--seed", str(seed),
            "--fraction-max-methylation", "0.5",
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        # The lower cutoff discards the high-scoring half of the chrM reads as well as the SA read.
        stricter_runs = self.read_manifest()
        self.assert_published_outputs(stricter_runs, (full,))
        self.assertEqual(float(stricter_runs[full]["median_cpg_coverage"]), read_count / 2)
        self.assertEqual(float(stricter_runs[full]["himito_fraction_max_methylation"]), 0.5)


if __name__ == "__main__":
    unittest.main()
