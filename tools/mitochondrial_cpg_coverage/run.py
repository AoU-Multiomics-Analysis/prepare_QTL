#!/usr/bin/env python3
"""Summarize and plot pb-CpG-tools coverage results with a chrM NUMT mask."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


SCRIPTS = Path(__file__).resolve().parent / "scripts"
WORKFLOW_FIELDS = ("run_id", "target_depth", "seed", "status", "combined_bed")
WORKFLOW_DEPTH_FIELDS = {"mean_aligned_depth", "median_cpg_coverage"}
HIMITO_CUTOFF_FIELD = "himito_fraction_max_methylation"
MANIFEST_FIELDS = ("donor_id", "run_id", "target_depth", "seed", "status", "bed")
DEFAULT_THRESHOLDS = (5.0, 10.0)
DEFAULT_MAX_CUTOFF = 30


def parse_himito_cutoff(value, where):
    message = f"{where}: Himito cutoff must be between 0 and 1"
    try:
        cutoff = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(message) from error
    if not 0 <= cutoff <= 1:
        raise ValueError(message)
    return cutoff


def convert_workflow_manifests(workflow_runs, target):
    depth_basis = None
    himito_cutoff = None
    with target.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(MANIFEST_FIELDS)
        for index, (donor, filename) in enumerate(workflow_runs):
            manifest = Path(filename).resolve(strict=True)
            with manifest.open(encoding="utf-8", newline="") as stream:
                source = csv.DictReader(stream, delimiter="\t")
                if source.fieldnames is None or not set(WORKFLOW_FIELDS).issubset(source.fieldnames):
                    raise ValueError(f"Invalid WDL run manifest header in {manifest.name}")
                manifest_depth_fields = WORKFLOW_DEPTH_FIELDS.intersection(source.fieldnames)
                if len(manifest_depth_fields) > 1:
                    raise ValueError(f"WDL run manifest {manifest.name} contains both depth basis columns")
                manifest_basis = next(iter(manifest_depth_fields), "unmarked")
                if index == 0:
                    depth_basis = manifest_basis
                elif manifest_basis != depth_basis:
                    raise ValueError(f"Mixed WDL run manifest depth bases: {depth_basis} and {manifest_basis}")
                cutoff_columns = source.fieldnames.count(HIMITO_CUTOFF_FIELD)
                if cutoff_columns > 1:
                    raise ValueError(f"WDL run manifest {manifest.name} repeats the Himito cutoff column")
                manifest_cutoffs = set()
                for row in source:
                    where = f"row {source.line_num} in {manifest.name}"
                    if None in row or any(row[field] is None for field in WORKFLOW_FIELDS):
                        raise ValueError(f"Invalid {where}")
                    if cutoff_columns:
                        manifest_cutoffs.add(parse_himito_cutoff(row[HIMITO_CUTOFF_FIELD], where))
                    run_id, target_depth, seed, status, bed = (row[field] for field in WORKFLOW_FIELDS)
                    if "://" in bed:
                        raise ValueError("Supply a local combined BED or an explicit --manifest")
                    if bed:
                        bed = str((manifest.parent / bed).resolve(strict=True))
                    writer.writerow((donor, run_id, target_depth, seed, status, bed))
                if len(manifest_cutoffs) > 1:
                    raise ValueError(f"WDL run manifest {manifest.name} changes Himito cutoff between rows")
                if cutoff_columns and not manifest_cutoffs:
                    raise ValueError(f"WDL run manifest {manifest.name} contains no Himito cutoff values")
                manifest_cutoff = next(iter(manifest_cutoffs), None)
                if index == 0:
                    himito_cutoff = manifest_cutoff
                elif manifest_cutoff != himito_cutoff:
                    first = "unrecorded" if himito_cutoff is None else himito_cutoff
                    current = "unrecorded" if manifest_cutoff is None else manifest_cutoff
                    raise ValueError(f"Mixed WDL run manifest Himito cutoffs: {first} and {current}")
    return himito_cutoff


def analyze(args):
    bed_reference = args.bed_reference or ("synthetic-chrM" if args.synthetic else None)
    mask_reference = args.mask_reference or ("synthetic-chrM" if args.synthetic else None)
    if not bed_reference or bed_reference != mask_reference:
        raise ValueError("Declare the same verified reference accession with --bed-reference and --mask-reference")
    output = args.output_dir.resolve()
    if output.exists():
        raise ValueError("Choose an output directory that does not already exist")
    output.parent.mkdir(parents=True, exist_ok=True)
    thresholds = sorted(set(args.score_threshold or DEFAULT_THRESHOLDS))
    label = "synthetic" if args.synthetic else "project"

    with tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent) as scratch:
        temp = Path(scratch)
        results = temp / "results"
        results.mkdir()
        manifest = args.manifest
        himito_cutoff = None
        if args.workflow_run:
            manifest = temp / "runs.tsv"
            himito_cutoff = convert_workflow_manifests(args.workflow_run, manifest)
        command = [
            sys.executable, str(SCRIPTS / "summarize.py"), "--manifest", str(manifest),
            "--numt-mask", str(args.numt_mask), "--contig", args.contig,
            "--reference", bed_reference, "--contig-length", str(args.contig_length),
            "--output-dir", str(results), "--max-cutoff", str(args.max_cutoff),
            "--bootstrap-reps", str(args.bootstrap_reps), "--bootstrap-seed", str(args.bootstrap_seed),
        ]
        for threshold in thresholds:
            command.extend(("--score-threshold", str(threshold)))
        subprocess.run(command, check=True)
        subprocess.run([
            "Rscript", "--vanilla", str(SCRIPTS / "plot.R"), str(results), str(args.max_cutoff), label,
        ], check=True)
        with (results / "settings.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("setting", "value"))
            writer.writerows((
                ("data_label", label), ("contig", args.contig), ("max_cutoff", args.max_cutoff),
                ("bed_reference", bed_reference), ("mask_reference", mask_reference),
                ("contig_length", args.contig_length),
                ("upstream_read_filter", args.read_filter),
                ("score_thresholds_pct", ",".join(map(str, thresholds))),
                ("bootstrap_reps", args.bootstrap_reps), ("bootstrap_seed", args.bootstrap_seed),
            ))
            if args.workflow_run:
                cutoff = "unrecorded" if himito_cutoff is None else himito_cutoff
                writer.writerow((HIMITO_CUTOFF_FIELD, cutoff))
        results.rename(output)
    print(f"Wrote merged CpG calls, coverage statistics, and plots to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path, help="TSV listing donors, runs, and local BED paths")
    source.add_argument("--workflow-run", action="append", nargs=2, metavar=("DONOR", "RUN_MANIFEST"),
                        help="Donor label and local WDL run_manifest.tsv. Repeat for each donor.")
    parser.add_argument("--numt-mask", type=Path, required=True, help="Half-open BED in matched chrM coordinates")
    parser.add_argument("--output-dir", type=Path, required=True, help="New directory for calls, summary tables, and plots")
    parser.add_argument("--contig", default="chrM")
    parser.add_argument("--contig-length", type=int, default=16569)
    parser.add_argument("--bed-reference", help="Reference accession for the aligned calls")
    parser.add_argument("--mask-reference", help="Reference accession for the NUMT coordinates")
    parser.add_argument("--read-filter", default="unrecorded", help="Upstream read filter label, such as himito-default")
    parser.add_argument("--max-cutoff", type=int, default=DEFAULT_MAX_CUTOFF)
    parser.add_argument("--score-threshold", type=float, action="append", help="Percent methylation cutoff. Repeatable.")
    parser.add_argument("--bootstrap-reps", type=int, default=1000)
    parser.add_argument("--bootstrap-seed", type=int, default=1)
    parser.add_argument("--synthetic", action="store_true", help="Label a synthetic demonstration")
    args = parser.parse_args()
    try:
        analyze(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
