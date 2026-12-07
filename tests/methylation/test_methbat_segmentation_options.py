#!/usr/bin/env python3
"""Check MethBat segmentation inputs and the rendered task arguments."""

import gzip
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import WDL


WORKFLOWS = Path(__file__).resolve().parents[2] / "workflows/methylation"
OPTIONS = {
    "min_cpgs": (WDL.Type.Int, 20),
    "target_confidence": (WDL.Type.Float, 0.99),
    "emit_shared_cpg_mask": (WDL.Type.Boolean, False),
    "shared_cpg_min_depth": (WDL.Type.Int, 4),
    "shared_cpg_min_donor_percent": (WDL.Type.Int, 95),
}


class CloudGeneratedFiles(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", str(directory))
        self.paths = {}

    def _virtualize_filename(self, filename):
        uri = f"gs://execution-outputs/generated/{Path(filename).name}"
        self.paths[uri] = filename
        return uri


class SegmentationOptionsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chromosome = WDL.load(str(WORKFLOWS / "MethBat_jointseg_bychromosome.wdl"))
        cls.genomewide = WDL.load(str(WORKFLOWS / "MethBat_jointseg_genomewide.wdl"))
        cls.task = next(task for task in cls.chromosome.tasks if task.name == "MethBat_joint_segmentation")

    def test_options_are_typed_and_defaulted_at_both_entry_points(self):
        for node in (self.chromosome.workflow, self.genomewide.workflow, self.task):
            inputs = {decl.name: decl for decl in node.inputs}
            for name, (expected_type, default) in OPTIONS.items():
                with self.subTest(node=node.name, option=name):
                    self.assertIn(name, inputs)
                    self.assertIsInstance(inputs[name].type, expected_type)
                    self.assertFalse(inputs[name].type.optional)
                    self.assertIsNotNone(inputs[name].expr)
                    self.assertEqual(inputs[name].expr.literal.value, default)
            presence = inputs["emit_segmentation_presence_mask"]
            self.assertIsInstance(presence.type, WDL.Type.Boolean)
            self.assertEqual(str(presence.expr), "emit_shared_cpg_mask")

    def test_calls_forward_options(self):
        scatter = next(node for node in self.genomewide.workflow.body if isinstance(node, WDL.Tree.Scatter))
        direct_call = next(node for node in self.chromosome.workflow.body if isinstance(node, WDL.Tree.Call))
        scatter_call = next(node for node in scatter.body if isinstance(node, WDL.Tree.Call))
        for call in (scatter_call, direct_call):
            for name in (*OPTIONS, "emit_segmentation_presence_mask"):
                with self.subTest(call=call.name, option=name):
                    self.assertIn(name, call.inputs)
                    self.assertEqual(str(call.inputs[name]), name)

    def render_command(self, directory, *, manifest_body="identifier\tfilename\n", **overrides):
        manifest_uri = "gs://workspace/manifest.tsv"
        localized_manifest = directory / "localized manifest.tsv"
        localized_manifest.write_text(manifest_body)
        inputs = {
            "manifest_file": manifest_uri, "prefix": "result", "chromo": "chr21", "threads": 2,
            "mem_gb": 16, "disk_gb": 250, "download_parallelism": 2, "preemptible_tries": 0,
            "condense_bed_labels": False, "enable_nodata_segments": False,
        } | overrides
        values = WDL.values_from_json(inputs, self.task.available_inputs)
        values = WDL.Value.rewrite_env_paths(values, lambda file: str(localized_manifest))
        stdlib = CloudGeneratedFiles(directory)
        for declaration in (*self.task.inputs, *self.task.postinputs):
            if declaration.name not in values:
                value = declaration.expr.eval(values, stdlib) if declaration.expr is not None else WDL.Value.Null()
                values = values.bind(declaration.name, value)

        original_eval = WDL.Expr.Apply._eval

        def eval_with_generated_file_mapping(expression, env, library):
            value = original_eval(expression, env, library)
            if (isinstance(expression.parent, WDL.Expr.Placeholder)
                    and isinstance(value, WDL.Value.File) and value.value in library.paths):
                return WDL.Value.File(library.paths[value.value])
            return value

        with patch.object(WDL.Expr.Apply, "_eval", eval_with_generated_file_mapping):
            command = self.task.command.eval(values, stdlib).value

        manifest_args = [path for path in stdlib.paths.values()
                         if Path(path).read_text() == f"{localized_manifest}\n"]
        self.assertEqual(len(manifest_args), 1)
        self.assertIn(f"'{manifest_args[0]}'", command)
        self.assertNotIn(manifest_uri, command)
        self.assertNotIn("gs://execution-outputs/generated/", command)
        return command

    def test_task_renders_default_and_custom_segmentation_arguments(self):
        cases = (({}, (20, 0.99)), ({"min_cpgs": 35, "target_confidence": 0.975}, (35, 0.975)))
        for overrides, expected in cases:
            with self.subTest(overrides=overrides), tempfile.TemporaryDirectory() as directory:
                for name in OPTIONS:
                    self.assertIn(name, {decl.name for decl in self.task.inputs})
                command = self.render_command(Path(directory), **overrides)
                joint_command = command.split("joint-segment \\\n", 1)[1].split("<<'PYTHON'", 1)[0]
                args = shlex.split(joint_command.replace("\\\n", ""))
                for flag, value in zip(("--min-cpgs", "--target-confidence"), expected):
                    self.assertEqual(args.count(flag), 1)
                    self.assertEqual(type(value)(args[args.index(flag) + 1]), value)

    def test_optional_median_depth_is_forwarded(self):
        name = "min_cohort_median_depth"
        for node in (self.chromosome.workflow, self.genomewide.workflow, self.task):
            declaration = next((value for value in node.inputs if value.name == name), None)
            self.assertIsNotNone(declaration)
            self.assertIsInstance(declaration.type, WDL.Type.Int)
            self.assertTrue(declaration.type.optional)
        scatter = next(node for node in self.genomewide.workflow.body if isinstance(node, WDL.Tree.Scatter))
        for body in (self.chromosome.workflow.body, scatter.body):
            call = next(node for node in body if isinstance(node, WDL.Tree.Call))
            self.assertEqual(str(call.inputs[name]), name)
    def test_mask_outputs_keep_file_types(self):
        for output in ("cohort_cpg_mask", "shared_cpg_mask", "segmentation_presence_cpg_mask"):
            for node in (self.chromosome.workflow, self.task):
                mask = next(decl for decl in node.outputs if decl.name == output)
                self.assertIsInstance(mask.type, WDL.Type.File)
                self.assertTrue(mask.type.optional)
            masks = next(decl for decl in self.genomewide.workflow.outputs if decl.name == output + "s")
            self.assertIsInstance(masks.type, WDL.Type.Array)
            self.assertIsInstance(masks.type.item_type, WDL.Type.File)

    def test_median_depth_filter_applies_to_all_staged_tracks_before_segmentation(self):
        with tempfile.TemporaryDirectory(prefix="methbat filter ") as directory:
            root = Path(directory)
            tools = root / "bin"
            tools.mkdir()
            if gawk := shutil.which("gawk"):
                (tools / "awk").symlink_to(gawk)

            def stub(name, script):
                executable = tools / name
                executable.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + script)
                executable.chmod(0o700)

            stub("curl", "exit 1\n")
            stub("tabix", '[[ "$1" == "-h" && "$3" == "chr21" ]]\ngzip -dc "$2"\n')
            stub("methbat", "exit 99\n")
            stub("methbat-v0.17.0", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat 0.17.0-7c5e249'
    exit 0
fi
[[ "$1" == joint-segment ]]
for path in input_cpg/*/*.bed.gz; do
    gzip -dc "$path" | awk 'BEGIN {FS="\t"} !/^#/ { if ($2 != 20) exit 1; seen++ } END { if (seen != 1) exit 1 }'
done
echo 'verified filtered BED inputs'
""")
            stub("methbat_cpg_mask", r"""
action="$1"
shift
case "$action" in
    select)
        [[ "$1" == --chromosome && "$2" == chr21 && "$3" == --combined-list ]]
        [[ "$5" == --threads && "$6" == 2 && "$7" == --min-median-depth && "$8" == 5 ]]
        [[ "$9" == --output && "${11}" == --bitmap-output ]]
        [[ "$(wc -l < "$4" | tr -d ' ')" == 2 ]]
        while IFS= read -r bed; do
            [[ "$bed" == *.combined.bed.gz && -r "$bed" ]]
        done < "$4"
        printf '#chromosome=chr21\n#chrom\tstart\tend\nchr21\t20\t21\n' > "${10}"
        cp "${10}" "${12}"
        ;;
    filter)
        [[ "$1" == --chromosome && "$2" == chr21 && "$3" == --bitmap-mask && "$5" == --bed ]]
        grep -q '^chr21' "$4"
        gzip -dc "$6" | awk 'BEGIN {FS="\t"} /^#/ || $2 == 20'
        ;;
    *) exit 1 ;;
esac
""")
            bed = "#chrom\tbegin\tend\tmod_score\ttype\tcov\nchr21\t10\t11\t50\tTotal\t4\nchr21\t20\t21\t50\tTotal\t6\n"
            manifest = "identifier\tfilename\n"
            for donor in ("first donor", "second donor"):
                prefix = root / donor
                manifest += f"{donor}\t{prefix}\n"
                for track in ("combined", "hap1", "hap2"):
                    with gzip.open(f"{prefix}.{track}.bed.gz", "wt") as handle:
                        handle.write(bed)
            command = self.render_command(root, manifest_body=manifest, min_cohort_median_depth=5)
            result = subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True,
                                    env=os.environ | {"PATH": f"{tools}:{os.environ['PATH']}"}, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("verified filtered BED inputs", result.stdout)
            with gzip.open(root / "output/result.cohort_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#chrom\tstart\tend\nchr21\t20\t21\n")

    def test_shared_and_segmentation_presence_masks_leave_inputs_intact(self):
        with tempfile.TemporaryDirectory(prefix="methbat shared mask ") as directory:
            root = Path(directory)
            tools = root / "bin"
            tools.mkdir()
            if gawk := shutil.which("gawk"):
                (tools / "awk").symlink_to(gawk)

            def stub(name, script):
                executable = tools / name
                executable.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + script)
                executable.chmod(0o700)

            stub("curl", "exit 1\n")
            stub("tabix", '[[ "$1" == "-h" && "$3" == "chr21" ]]\ngzip -dc "$2"\n')
            stub("methbat", "exit 99\n")
            stub("methbat-v0.17.0", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat 0.17.0-7c5e249'
    exit 0
fi
[[ "$1" == joint-segment ]]
for path in input_cpg/*/*.bed.gz; do
    [[ "$(gzip -dc "$path" | grep -c '^chr21')" == 2 ]]
done
echo 'verified unfiltered BED inputs'
""")
            stub("methbat_cpg_mask", r"""
if [[ "$1" == --version ]]; then
    echo 'methbat_cpg_mask 3'
    exit 0
fi
[[ "$#" == 15 && "$1" == select ]]
shift
[[ "$1" == --chromosome && "$2" == chr21 && "$3" == --combined-list ]]
[[ "$5" == --threads && "$7" == --shared-output && "$9" == --shared-min-depth && "${10}" == 4 ]]
[[ "${11}" == --shared-min-donor-percent && "${12}" == 80 ]]
[[ "${13}" == --segmentation-presence-output ]]
[[ "$(wc -l < "$4" | tr -d ' ')" == 1 ]]
grep -qE '^input_cpg/.*/pileup.combined.bed.gz$' "$4"
printf '#chromosome=chr21\n#chrom\tstart\tend\nchr21\t20\t21\n' > "$8"
printf '#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n#chrom\tstart\tend\nchr21\t10\t11\nchr21\t20\t21\n' > "${14}"
""")
            bed = "#chrom\tbegin\tend\tmod_score\ttype\tcov\nchr21\t10\t11\t50\tTotal\t3\nchr21\t20\t21\t50\tTotal\t6\n"
            prefix = root / "first donor"
            for track in ("combined", "hap1", "hap2"):
                with gzip.open(f"{prefix}.{track}.bed.gz", "wt") as handle:
                    handle.write(bed)
            command = self.render_command(
                root, manifest_body=f"identifier\tfilename\nfirst donor\t{prefix}\n",
                emit_shared_cpg_mask=True, shared_cpg_min_donor_percent=80,
            )
            result = subprocess.run(["bash", "-c", command], cwd=root, text=True, capture_output=True,
                                    env=os.environ | {"PATH": f"{tools}:{os.environ['PATH']}"}, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("verified unfiltered BED inputs", result.stdout)
            self.assertFalse((root / "output/result.cohort_cpg_mask.bed.gz").exists())
            with gzip.open(root / "output/result.shared_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#chrom\tstart\tend\nchr21\t20\t21\n")
            with gzip.open(root / "output/result.segmentation_presence_cpg_mask.bed.gz", "rt") as handle:
                self.assertEqual(handle.read(), "#chromosome=chr21\n#min_sample_percent=90\n#donor_count=1\n"
                                 "#chrom\tstart\tend\nchr21\t10\t11\nchr21\t20\t21\n")


if __name__ == "__main__":
    unittest.main()
