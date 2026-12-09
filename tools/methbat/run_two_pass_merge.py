#!/usr/bin/env python3
"""Run the Prepare QTL MethBat two-pass merge locally."""

import argparse
import gzip
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import WDL


class LocalTaskFiles(WDL.StdLib.Base):
    def _virtualize_filename(self, filename):
        return filename

    def _devirtualize_filename(self, filename):
        return filename


def input_file(path):
    resolved = Path(path).expanduser().resolve(strict=True)
    if not resolved.is_file() or "\n" in str(resolved) or "\r" in str(resolved):
        raise ValueError(f"Expected a local input file with no line breaks in its path: {resolved}")
    return resolved


def open_track(path):
    with path.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    if compressed:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def split_track(path, directory):
    """Preserve the global header in each chromosome shard."""
    directory.mkdir()
    header = []
    chromosomes = {}
    current = None
    target = None
    try:
        with open_track(path) as source:
            for number, line in enumerate(source, 1):
                if not line.strip():
                    continue
                if line.startswith("#"):
                    if chromosomes:
                        raise ValueError(f"{path}:{number}: header after data rows")
                    header.append(line)
                    continue
                chrom = line.split("\t", 1)[0]
                if not chrom or any(char.isspace() for char in chrom):
                    raise ValueError(f"{path}:{number}: invalid chromosome {chrom!r}")
                if chrom != current:
                    if chrom in chromosomes:
                        raise ValueError(f"{path}:{number}: chromosome {chrom} appears in multiple blocks")
                    if target is not None:
                        target.close()
                    shard = directory / f"shard-{len(chromosomes):05d}.bedgraph"
                    target = shard.open("w", encoding="utf-8")
                    target.writelines(header)
                    chromosomes[chrom] = str(shard)
                    current = chrom
                target.write(line)
    finally:
        if target is not None:
            target.close()
    if not chromosomes:
        raise ValueError(f"{path}: no fitted intervals")
    return chromosomes


def run_track(task, work, output, track, bedgraph, labels, masks, gap, index):
    shards = split_track(bedgraph, work / track)
    inputs = {
        "files": list(shards.values()),
        "expected_chromosomes": list(shards),
        "segmentation_cpg_masks": [str(path) for path in masks],
        "native_regions_bed": str(labels),
        "output_name": f"{track}.bedgraph",
        "bgzip_and_index": index,
        "merge_adjacent_segments": True,
        "merge_methylation_classes": track == "combined_methyl",
        "adjacent_merge_mode": "two_pass",
        "adjacent_merge_max_gap_bp": gap,
    }
    values = WDL.values_from_json(inputs, task.available_inputs)
    library = LocalTaskFiles("1.0", str(work / "wdl-writes"))
    for decl in (*task.inputs, *task.postinputs):
        if decl.name not in values:
            value = decl.expr.eval(values, library) if decl.expr else WDL.Value.Null()
            values = values.bind(decl.name, value)

    output.mkdir()
    print(f"Running two-pass merge for {track} ({len(shards)} chromosomes)", file=sys.stderr)
    command = task.command.eval(values, library).value
    result = subprocess.run(["bash", "-c", command], cwd=output, check=False)
    if result.returncode:
        raise ValueError(f"MergeChromosomeFiles failed for {track} with exit code {result.returncode}")

    prefix = f"{track}.native_then_5pp_{gap}bp"
    expected = [f"{track}.bedgraph.gz", f"{prefix}.bedgraph.gz",
                f"{prefix}.summary.tsv", f"{prefix}.cpg_counts.tsv.gz"]
    if index:
        expected.extend([f"{track}.bedgraph.gz.tbi", f"{prefix}.bedgraph.gz.tbi"])
    for name in expected:
        if not (output / name).is_file():
            raise ValueError(f"Merge did not produce {track}/{name}")
    if len(list((output / "adjacent-cpg-masks").glob("*.bed.gz"))) != len(shards):
        raise ValueError(f"Merge did not produce one CpG mask per fitted chromosome for {track}")


def file_record(path, *, relative_to=None):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
        size = stream.tell()
    return {
        "path": str(path.relative_to(relative_to) if relative_to else path),
        "bytes": size,
        "sha256": digest.hexdigest(),
    }


def run(args):
    combined = input_file(args.combined_bedgraph)
    asm = input_file(args.asm_bedgraph)
    labels = input_file(args.native_regions_bed)
    mask_dir = args.mask_dir.expanduser().resolve(strict=True)
    masks = [input_file(path) for path in sorted(mask_dir.iterdir())
             if path.name.endswith((".segmentation_cpg_mask.bed", ".segmentation_cpg_mask.bed.gz"))]
    if not masks:
        raise ValueError(f"No *.segmentation_cpg_mask.bed or .bed.gz files in {mask_dir}")

    requested_output = args.output_dir.expanduser()
    output = requested_output.parent.resolve() / requested_output.name
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    for executable in ["bash", "bgzip"] + (["tabix"] if args.index else []):
        if not shutil.which(executable):
            raise ValueError(f"Required executable not found on PATH: {executable}")

    wdl_path = Path(__file__).resolve().parents[2] / "workflows/methylation/MethBat_jointseg_merge_files.wdl"
    wdl_record = file_record(wdl_path)
    task = next(task for task in WDL.load(str(wdl_path)).tasks if task.name == "MergeChromosomeFiles")
    manifest = {
        "algorithm": {
            "wdl": wdl_record,
            "task": task.name,
            "miniwdl_version": version("miniwdl"),
            "adjacent_merge_mode": "two_pass",
            "max_gap_bp": args.max_gap_bp,
            "tabix_index": args.index,
        },
        "inputs": {
            "combined_bedgraph": file_record(combined),
            "asm_bedgraph": file_record(asm),
            "native_regions_bed": file_record(labels),
            "segmentation_cpg_masks": [file_record(path) for path in masks],
        },
    }

    # Use a plain path for WDL-generated filenames interpolated into shell quotes.
    with tempfile.TemporaryDirectory(prefix="methbat-two-pass-", dir="/tmp") as task_dir:
        with tempfile.TemporaryDirectory(prefix=".methbat-two-pass-", dir=output.parent) as publish_dir:
            stage = Path(publish_dir) / "result"
            stage.mkdir()
            for track, bedgraph in (("combined_methyl", combined), ("asm", asm)):
                run_track(task, Path(task_dir), stage / track, track, bedgraph, labels, masks,
                          args.max_gap_bp, args.index)
            manifest["outputs"] = [
                file_record(path, relative_to=stage) for path in sorted(stage.rglob("*")) if path.is_file()
            ]
            (stage / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            if output.exists() or output.is_symlink():
                raise FileExistsError(f"Output already exists: {output}")
            stage.rename(output)
    print(f"Wrote two-pass merge outputs to {output}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--combined-bedgraph", required=True, type=Path)
    parser.add_argument("--asm-bedgraph", required=True, type=Path)
    parser.add_argument("--native-regions-bed", required=True, type=Path)
    parser.add_argument("--mask-dir", required=True, type=Path,
                        help="Directory with one native *.segmentation_cpg_mask.bed or .bed.gz per chromosome")
    parser.add_argument("--output-dir", required=True, type=Path, help="Output directory must not exist")
    parser.add_argument("--max-gap-bp", type=int, default=1000)
    parser.add_argument("--index", action="store_true", help="Create Tabix indexes for the bedGraphs")
    args = parser.parse_args()
    if args.max_gap_bp < 0:
        parser.error("--max-gap-bp must be zero or greater")
    try:
        run(args)
    except (OSError, ValueError, WDL.Error.RuntimeError, WDL.Error.SyntaxError, WDL.Error.ValidationError) as error:
        parser.exit(1, f"ERROR {error}\n")


if __name__ == "__main__":
    main()
