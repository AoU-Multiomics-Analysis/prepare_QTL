#!/usr/bin/env python3
"""Check regional alignment input and the PacBio downsampling outputs."""

import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import WDL


ROOT = Path(__file__).resolve().parents[2]
IMAGE_CLI = "/opt/pb-cpg-downsample/pb_cpg_downsample.py"
CLI = Path(os.environ.get("PB_CPG_SCRIPT", ROOT / "tools/pb_cpg_downsample/pb_cpg_downsample.py"))
DESCRIPTOR = ROOT / "workflows/methylation/PbCpgDownsample.wdl"
GCS_BAM = "gs://private-fixtures/subdir/reads.bam"
GCS_BAI = "gs://private-fixtures/indexes/reads.bam.bai"
TRACK_SUFFIXES = (".combined.bed.gz", ".combined.bed.gz.tbi")
MANIFEST_FIELDS = [
    "run_id", "target_depth", "seed", "sampling_fraction", "mean_aligned_depth",
    "status", "combined_bed", "combined_index",
]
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
    retained.write_text('15' if os.environ.get('STUB_TRUNCATE_HIMITO_OUTPUT') else '16')
    if not os.environ.get('STUB_OMIT_HIMITO_NUMT_OUTPUT'):
        excluded.write_text('16')
elif name == 'aligned_bam_to_cpg_scores':
    prefix = Path(args[args.index('--output-prefix') + 1])
    assert Path(args[args.index('--bam') + 1]).is_file(), args
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(f'{prefix}.combined.bed.gz', 'wt') as bed:
        bed.write('chrM\t4\t5\t2.1\tTotal\t8\n')
    Path(f'{prefix}.combined.bed.gz.tbi').write_text('index')
    for suffix in ('.combined.bw', '.hap1.bed.gz', '.hap1.bed.gz.tbi', '.hap1.bw'):
        Path(f'{prefix}{suffix}').write_text('incidental output')
elif args[0] == 'view' and '-X' in args:
    source, index, contig = args[args.index('-X') + 1:]
    assert contig == 'chrM' and Path(index).is_file(), args
    if source.startswith('gs://'):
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
    Path(args[args.index('-o') + 1]).write_text(str(float(Path(args[-1]).read_text()) * fraction))
elif args[0] == 'coverage':
    depth = Path(args[-1]).read_text()
    print('#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq')
    print(f'chrM\t1\t100\t16\t100\t100\t{depth}\t40\t60')
elif args[0] == 'index':
    Path(next(arg for arg in args[1:] if arg.endswith('.bam')) + '.bai').touch()
elif args[0] == 'view' and any(flag in args for flag in ('-H', '--header-only')):
    print('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrM\tLN:100')
elif args[0] == 'quickcheck':
    for path in [Path(arg) for arg in args[1:] if arg.endswith('.bam')]:
        assert path.is_file(), f'missing BAM: {path}'
else:
    raise AssertionError(args)
"""


class CloudOutputFiles(WDL.StdLib.TaskOutputs):
    def __init__(self, directory):
        super().__init__("1.0")
        self.directory = directory
        file_array = WDL.Type.Array(WDL.Type.File())
        self.glob = WDL.StdLib.StaticFunction("glob", [WDL.Type.String()], file_array, self.discover)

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

    def run_cli(self, bam, bai, *args, env=None):
        return subprocess.run(
            [sys.executable, str(CLI), "--bam", str(bam), "--bai", str(bai),
             "--contig", "chrM", "--threads", "1", *args],
            cwd=self.directory, env=env, capture_output=True, text=True,
        )

    def test_rejects_index_that_terra_did_not_localize(self):
        self.bam.touch()
        result = self.run_cli(self.bam, GCS_BAI, "--target-depth", "4", "--seed", "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("localization", result.stderr.lower())
        self.assertIn("BAI", result.stderr)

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

    def assert_published_outputs(self, runs, run_ids):
        output = self.directory / "output"
        expected_files = {"run_manifest.tsv", "filter_summary.tsv"}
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
        expected_outputs = {"run_manifest", "filter_summary", "combined_beds", "combined_indexes"}
        self.assertEqual({decl.name for decl in task.outputs}, expected_outputs)
        self.assertEqual({decl.name for decl in workflow.outputs}, expected_outputs)
        self.assertTrue(task.parameter_meta["bam"]["localization_optional"])
        self.assertNotIn("localization_optional", task.parameter_meta["bai"])
        self.assertIsInstance(task.available_inputs["bam"].type, WDL.Type.File)
        self.assertIsInstance(task.available_inputs["bai"].type, WDL.Type.File)
        available_inputs = workflow.available_inputs
        self.assertEqual(available_inputs["contig"].expr.literal.value, "chrM")
        self.assertEqual(available_inputs["min_mapq"].expr.literal.value, 1)
        self.assertEqual([value.value for value in available_inputs["target_depths"].expr.literal.value],
                         [4, 6, 8, 10, 12, 15, 20, 30])
        self.assertEqual([value.value for value in available_inputs["seeds"].expr.literal.value], [1])

        self.bai.touch()
        values = WDL.values_from_json(
            {"bam": GCS_BAM, "bai": GCS_BAI, "target_depths": [4, 8, 16, 32], "seeds": [3, 11],
             "threads": 1, "min_mapq": 30, "docker_image": "fixture:latest",
             "billing_project": "fixture-billing-project", "fraction_max_methylation": 0.35},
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
        values = WDL.Value.rewrite_env_paths(
            call_values, lambda file: str(self.bai) if file.value == GCS_BAI else file.value,
        )
        command = task.command.eval(values, stdlib).value
        result = subprocess.run(
            ["bash", "-c", command], cwd=self.directory, env=self.install_stub_tools(),
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

        calls = self.commands()
        extraction, = [args for args in calls if args[:2] == ["samtools", "view"] and "-X" in args]
        self.assertEqual(extraction[-3:], [GCS_BAM, str(self.bai), "chrM"])
        partition, = [args for args in calls if args[:2] == ["Himito", "filter"]]
        self.assertGreater(calls.index(partition), calls.index(extraction))
        self.assertEqual(partition[partition.index("-i") + 1], extraction[extraction.index("-o") + 1])
        self.assertAlmostEqual(float(partition[partition.index("--fraction-max-methylation") + 1]), 0.35)
        retained = partition[partition.index("-m") + 1]
        count_calls = [args for args in calls if args[:2] == ["samtools", "view"] and "-c" in args and "-d" not in args]
        self.assertEqual(len(count_calls), 3)
        self.assertEqual({args[args.index("-F") + 1] for args in count_calls}, {"UNMAP,SECONDARY"})
        samplings = [args for args in calls if args[:2] == ["samtools", "view"] and "--subsample" in args]
        self.assertCountEqual([
            (float(args[args.index("--subsample") + 1]), int(args[args.index("--subsample-seed") + 1]))
            for args in samplings
        ], [(0.25, 3), (0.25, 11), (0.5, 3), (0.5, 11)])
        self.assertEqual({args[-1] for args in samplings}, {retained})
        depth_calls = [args for args in calls if args[:2] == ["samtools", "coverage"]]
        self.assertEqual(len(depth_calls), 5)
        self.assertEqual(depth_calls[0][-1], retained)
        self.assertGreater(calls.index(depth_calls[0]), calls.index(partition))
        self.assertTrue(any(args[:2] == ["samtools", "index"] and retained in args
                            for args in calls[calls.index(partition) + 1:calls.index(depth_calls[0])]))
        self.assertEqual({args[args.index("--min-MQ") + 1] for args in depth_calls}, {"30"})
        pileups = [args for args in calls if args[0] == "aligned_bam_to_cpg_scores" and "--bam" in args]
        self.assertEqual(len(pileups), 5)
        full_pileup, = [args for args in pileups if Path(args[args.index("--output-prefix") + 1]).name == "full"]
        self.assertEqual(full_pileup[full_pileup.index("--bam") + 1], retained)
        self.assertGreater(calls.index(full_pileup), calls.index(partition))
        for args in pileups:
            self.assertEqual(args[args.index("--pileup-mode") + 1], "model")
            self.assertEqual(args[args.index("--modsites-mode") + 1], "denovo")
            self.assertEqual(args[args.index("--min-coverage") + 1], "4")
            self.assertEqual(args[args.index("--min-mapq") + 1], "30")
            self.assertNotIn(GCS_BAM, args)

        runs = self.read_manifest()
        complete = ["full", "depth_4_seed_3", "depth_4_seed_11", "depth_8_seed_3", "depth_8_seed_11"]
        self.assert_published_outputs(runs, complete)
        self.assertEqual(float(runs["full"]["mean_aligned_depth"]), 16)
        self.assertEqual(float(runs["depth_4_seed_3"]["sampling_fraction"]), 0.25)
        self.assertEqual(float(runs["depth_8_seed_11"]["sampling_fraction"]), 0.50)
        for depth in (16, 32):
            for seed in (3, 11):
                skipped = runs[f"depth_{depth}_seed_{seed}"]
                self.assertEqual(skipped["status"], "skipped_insufficient_depth")
                self.assertEqual((skipped["combined_bed"], skipped["combined_index"]), ("", ""))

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
        for output_name, suffix in zip(("combined_beds", "combined_indexes"), TRACK_SUFFIXES):
            decl = next(decl for decl in task.outputs if decl.name == output_name)
            self.assertIsInstance(decl.type, WDL.Type.Array)
            self.assertIsInstance(decl.type.item_type, WDL.Type.File)
            discovered = decl.expr.eval(values, cloud).coerce(decl.type).json
            self.assertCountEqual(discovered, [
                f"gs://execution-outputs/glob-files/{run_id}{suffix}" for run_id in complete
            ])

    def test_no_file_writes_at_workflow_scope(self):
        document = WDL.load(str(DESCRIPTOR))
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
        subprocess.run(["samtools", "view", "-b", "-o", self.bam, sam], check=True)
        subprocess.run(["samtools", "index", "-o", self.bai, self.bam], check=True)

        def sparse_read_count(seed):
            return int(subprocess.check_output([
                "samtools", "view", "-c", "--subsample", str(1 / read_count),
                "--subsample-seed", str(seed), "-e", 'qname != "numt_candidate"',
                "-X", self.bam, self.bai, "chrM",
            ], text=True))

        # Nonzero seeds can hash differently on different C libraries. Find a draw
        # with one to three reads so the model has no sites at its four-read floor.
        seed = next(seed for seed in range(32) if 0 < sparse_read_count(seed) < 4)
        args = ("--target-depth", "24", "--target-depth", "1", "--seed", str(seed))
        result = self.run_cli(self.bam, self.bai, *args)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        full, sampled, sparse = "full", f"depth_24_seed_{seed}", f"depth_1_seed_{seed}"
        runs = self.read_manifest()
        self.assert_published_outputs(runs, (full, sampled, sparse))
        self.assertEqual(float(runs[full]["mean_aligned_depth"]), read_count)
        with (self.directory / "output/filter_summary.tsv").open() as handle:
            filter_row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(float(filter_row["fraction_max_methylation"]), 1.0)
        self.assertEqual(int(filter_row["numt_alignments"]), 1)
        self.assertEqual(int(filter_row["retained_alignments"]), read_count)
        self.assertAlmostEqual(float(runs[sampled]["sampling_fraction"]), 24 / read_count)
        self.assertEqual(float(runs[sparse]["mean_aligned_depth"]), sparse_read_count(seed))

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
        self.assertEqual({int(row[5]) for row in sampled_rows}, {float(runs[sampled]["mean_aligned_depth"])})
        self.assertLess(int(sampled_rows[0][5]), read_count)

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
        self.assertEqual(float(stricter_runs[full]["mean_aligned_depth"]), read_count / 2)


if __name__ == "__main__":
    unittest.main()
