#!/usr/bin/env python3
"""Filter a mitochondrial BAM slice, sample retained reads, and run pb-CpG-tools."""

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path


EXCLUDED_DEPTH_FLAGS = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
MIN_CPG_COVERAGE = 4
HIMITO_READ_CAP = 50_000
CPG_MODIFICATION_FILTER = '[MM]=~"(^|;)C[+]m[.?]?(,|;)"'
GCS_TOKEN_URL = (
    "http://metadata.google.internal/computeMetadata/v1/instance/"
    "service-accounts/default/token"
)
MANIFEST_FIELDS = (
    "run_id", "target_depth", "seed", "sampling_fraction", "mean_aligned_depth",
    "status", "combined_bed", "combined_index",
)


def log(message):
    print(message, flush=True)


def run(*command, capture=False, env=None):
    result = subprocess.run(
        command, check=True, text=True, stdout=subprocess.PIPE if capture else None, env=env,
    )
    return result.stdout


def local_input(path, label):
    if "://" in path:
        raise ValueError(f"Terra localization error: {label} did not resolve to a local file")
    local_path = Path(path).resolve()
    if not local_path.is_file() or not os.access(local_path, os.R_OK):
        raise ValueError(f"Cannot read the local {label}")
    return local_path


def gcs_environment(billing_project):
    env = os.environ.copy()
    if billing_project:
        env["GCS_REQUESTER_PAYS_PROJECT"] = billing_project
    if not env.get("GCS_OAUTH_TOKEN"):
        try:
            request = urllib.request.Request(GCS_TOKEN_URL, headers={"Metadata-Flavor": "Google"})
            # The VM metadata request must use the task network, even when a proxy is set.
            opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
            with opener.open(request, timeout=10) as response:
                token = json.load(response)["access_token"]
        except (OSError, KeyError, ValueError) as error:
            raise ValueError("Could not get GCS credentials for the BAM from the task service account") from error
        if not isinstance(token, str) or not token.strip():
            raise ValueError("The task service account did not return a GCS access token")
        env["GCS_OAUTH_TOKEN"] = token
    return env


def extract_contig(args, bai, output_bam):
    if args.bam.startswith("gs://"):
        log(f"Reading {args.contig} from GCS with the localized BAI")
        source, env = args.bam, gcs_environment(args.billing_project)
    else:
        log(f"Reading {args.contig} from a local BAM")
        source, env = local_input(args.bam, "BAM"), None
    run("samtools", "view", "-b", "-o", output_bam, "-X", source, bai, args.contig, env=env)
    run("samtools", "index", output_bam)


def filter_contig(args, input_bam, retained_bam, numt_bam, summary_path):
    log(f"Running Himito Filter on {args.contig}; fraction_max_methylation={args.fraction_max_methylation:g}")
    run(
        "Himito", "filter", "-i", input_bam, "-c", args.contig, "-m", retained_bam,
        "-n", numt_bam, "--fraction-max-methylation", str(args.fraction_max_methylation),
    )
    if not retained_bam.is_file() or not numt_bam.is_file():
        raise ValueError("Himito Filter did not produce both output BAMs")
    run("samtools", "quickcheck", "-v", retained_bam, numt_bam)
    run("samtools", "index", retained_bam)

    # Himito classifies mapped, nonsecondary alignments. Below its default cap,
    # all of these alignments must appear in exactly one output BAM.
    input_count, retained_count, numt_count = (
        int(run("samtools", "view", "-c", "-F", "UNMAP,SECONDARY", bam, capture=True))
        for bam in (input_bam, retained_bam, numt_bam)
    )
    if input_count <= HIMITO_READ_CAP and retained_count + numt_count != input_count:
        raise ValueError("Himito Filter alignment counts do not match the input below its read cap")
    log(f"Himito alignment counts: input={input_count} retained={retained_count} NUMT={numt_count}")
    with summary_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("fraction_max_methylation", "input_alignments", "retained_alignments", "numt_alignments"))
        writer.writerow((args.fraction_max_methylation, input_count, retained_count, numt_count))


def mean_depth(bam, args):
    report = run(
        "samtools", "coverage", "-r", args.contig, "--min-MQ", str(args.min_mapq),
        "--ff", EXCLUDED_DEPTH_FLAGS, "--depth", "0", bam, capture=True,
    )
    rows = csv.DictReader(report.splitlines(), delimiter="\t")
    if not {"#rname", "meandepth"}.issubset(rows.fieldnames or ()):
        raise ValueError("samtools coverage did not return a contig and a mean depth")
    records = list(rows)
    if len(records) != 1 or records[0]["#rname"] != args.contig:
        raise ValueError(f"samtools coverage did not return exactly one row for {args.contig}")
    depth = float(records[0]["meandepth"])
    if not math.isfinite(depth) or depth < 0:
        raise ValueError(f"Invalid mean aligned depth for {args.contig}")
    return depth


def pileup(bam, results, run_id, args):
    log(f"Running pb-CpG-tools for {run_id}")
    # The caller writes extra tracks. Collect only the combined BED and its index.
    with tempfile.TemporaryDirectory(prefix="pileup-", dir=results.parent) as directory:
        prefix = Path(directory) / run_id
        run(
            "aligned_bam_to_cpg_scores", "--bam", bam, "--output-prefix", prefix,
            "--pileup-mode", "model", "--modsites-mode", "denovo",
            "--min-coverage", str(MIN_CPG_COVERAGE), "--min-mapq", str(args.min_mapq),
            "--threads", str(args.threads),
        )
        files = [prefix.with_suffix(suffix) for suffix in (".combined.bed.gz", ".combined.bed.gz.tbi")]
        if any(not path.is_file() or path.stat().st_size == 0 for path in files):
            raise ValueError(f"pb-CpG-tools did not produce the combined BED and index for {run_id}")
        for path in files:
            path.rename(results / path.name)
        return tuple(path.name for path in files)


def downsample(args):
    bai = local_input(args.bai, "BAI")
    output = Path("output")
    if output.exists():
        raise ValueError("The output directory already exists. Run from a fresh task directory.")

    with tempfile.TemporaryDirectory(prefix="downsample-", dir=".") as directory:
        scratch = Path(directory)
        results = scratch / "output"
        results.mkdir()
        input_bam = scratch / "input_slice.bam"
        full_bam = scratch / "full.bam"
        extract_contig(args, bai, input_bam)
        filter_contig(args, input_bam, full_bam, scratch / "numt.bam", results / "filter_summary.tsv")
        baseline_depth = mean_depth(full_bam, args)
        if baseline_depth == 0:
            raise ValueError(f"No eligible alignments remain on {args.contig} after Himito and alignment filters")
        # HTSlib's expression evaluator does not support array-valued ML. Use -d for that tag.
        tagged_count = int(run(
            "samtools", "view", "-c", "-q", str(args.min_mapq), "-F", EXCLUDED_DEPTH_FLAGS,
            "-d", "ML", "-e", CPG_MODIFICATION_FILTER, full_bam, capture=True,
        ))
        if tagged_count == 0:
            raise ValueError(f"No eligible alignments on {args.contig} have C+m in MM and an ML tag")
        log(f"Retained mean aligned depth={baseline_depth:g}; eligible C+m-tagged reads={tagged_count}")

        with (results / "run_manifest.tsv").open("w", encoding="utf-8", newline="") as stream:
            manifest = csv.writer(stream, delimiter="\t", lineterminator="\n")
            manifest.writerow(MANIFEST_FIELDS)
            full_files = pileup(full_bam, results, "full", args)
            manifest.writerow(("full", "", "", 1, baseline_depth, "complete", *full_files))

            subset = scratch / "subset.bam"
            for depth in args.target_depth:
                for seed in args.seed:
                    run_id = f"depth_{depth}_seed_{seed}"
                    if depth >= baseline_depth:
                        log(f"Skipping {run_id}: target is at or above the full-depth value")
                        manifest.writerow((run_id, depth, seed, "", "", "skipped_insufficient_depth", "", ""))
                        continue
                    fraction = depth / baseline_depth
                    log(f"Sampling whole reads for {run_id} at fraction {fraction:.12g}")
                    run(
                        "samtools", "view", "--subsample", str(fraction),
                        "--subsample-seed", str(seed), "-b", "-o", subset, full_bam,
                    )
                    run("samtools", "index", subset)
                    observed_depth = mean_depth(subset, args)
                    if observed_depth == 0:
                        log(f"No eligible alignments remain for {run_id}")
                        manifest.writerow((run_id, depth, seed, fraction, 0, "no_eligible_reads", "", ""))
                        continue
                    files = pileup(subset, results, run_id, args)
                    manifest.writerow((run_id, depth, seed, fraction, observed_depth, "complete", *files))
        results.rename(output)
    log("Wrote the Himito summary, run manifest, and combined CpG BEDs and indexes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bai", required=True)
    parser.add_argument("--contig", default="chrM")
    parser.add_argument("--fraction-max-methylation", type=float, default=1.0)
    parser.add_argument("--target-depth", action="append", type=int, required=True)
    parser.add_argument("--seed", action="append", type=int, required=True)
    parser.add_argument("--min-mapq", type=int, default=1)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--billing-project")
    args = parser.parse_args()

    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.contig):
        parser.error("--contig must be one BAM reference name")
    if not 0.0 <= args.fraction_max_methylation <= 1.0:
        parser.error("--fraction-max-methylation must be between 0 and 1")
    if min(args.target_depth) < 1 or len(set(args.target_depth)) != len(args.target_depth):
        parser.error("--target-depth values must be positive and unique")
    if not all(0 <= seed <= 2147483647 for seed in args.seed) or len(set(args.seed)) != len(args.seed):
        parser.error("--seed values must be unique integers between 0 and 2147483647")
    if not 0 <= args.min_mapq <= 255 or args.threads < 1:
        parser.error("--min-mapq must be between 0 and 255 and --threads must be positive")

    try:
        downsample(args)
    except subprocess.CalledProcessError as error:
        print(f"Error: {error.cmd[0]} exited with status {error.returncode}", file=sys.stderr)
        return 1
    except (OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
