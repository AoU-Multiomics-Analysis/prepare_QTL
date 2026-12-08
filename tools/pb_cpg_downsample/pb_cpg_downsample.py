#!/usr/bin/env python3
"""Filter a mitochondrial BAM slice, sample retained reads, and run pb-CpG-tools."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from statistics import median
from urllib.parse import quote, urlsplit


EXCLUDED_ALIGNMENT_FLAGS = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
MIN_CPG_COVERAGE = 4
HIMITO_READ_CAP = 50_000
CPG_MODIFICATION_FILTER = '[MM]=~"(^|;)C[+]m[.?]?(,|;)"'
GCS_TOKEN_URL = (
    "http://metadata.google.internal/computeMetadata/v1/instance/"
    "service-accounts/default/token"
)
MANIFEST_FIELDS = (
    "run_id", "target_depth", "seed", "sampling_fraction", "median_cpg_coverage",
    "status", "combined_bed", "combined_index", "himito_fraction_max_methylation",
)
SAMPLE_MANIFEST_FIELDS = (
    "sample_id", "bam", "bai", "bam_identity", "bai_sha256", "alignment_scope", "sa_tags_preserved",
)
GCS_PATH = re.compile(r"gs://[a-z0-9][a-z0-9._-]*/[^?#\t\r\n]+")
GCS_IDENTITY = re.compile(r"generation:([1-9][0-9]*)")
SHA256 = re.compile(r"[a-fA-F0-9]{64}")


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


def validate_alignment_provenance(scope, sa_tags_preserved):
    if scope != "whole-genome" or sa_tags_preserved != "true":
        raise ValueError("NUMT filtering requires whole-genome alignment provenance and preserved SA tags")


def verify_sha256(path, expected, label):
    if not SHA256.fullmatch(expected):
        raise ValueError(f"The {label} SHA-256 must contain 64 hexadecimal characters")
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != expected.lower():
        raise ValueError(f"The {label} SHA-256 does not match the recorded input provenance")


def validate_sample_manifest(path, output):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if tuple(next(rows, ())) != SAMPLE_MANIFEST_FIELDS:
            raise ValueError("Sample manifest header must be: " + ", ".join(SAMPLE_MANIFEST_FIELDS))
        samples = []
        sample_ids = set()
        bam_versions = set()
        for number, row in enumerate(rows, start=2):
            if len(row) != len(SAMPLE_MANIFEST_FIELDS):
                raise ValueError(f"Sample manifest row {number} must contain {len(SAMPLE_MANIFEST_FIELDS)} fields")
            sample_id, bam, bai, identity, bai_sha256, alignment_scope, sa_tags_preserved = row
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample_id) or sample_id in sample_ids:
                raise ValueError(
                    f"Sample manifest row {number} must have a unique sample_id "
                    "with letters, numbers, dots, underscores, or hyphens"
                )
            if not GCS_PATH.fullmatch(bam) or not GCS_PATH.fullmatch(bai) or bam == bai:
                raise ValueError(f"Sample manifest row {number} must provide distinct gs:// paths for BAM and BAI")
            if not GCS_IDENTITY.fullmatch(identity) or not SHA256.fullmatch(bai_sha256):
                raise ValueError(f"Sample manifest row {number} must provide a BAM generation and a BAI SHA-256")
            try:
                validate_alignment_provenance(alignment_scope, sa_tags_preserved)
            except ValueError as error:
                raise ValueError(f"Sample manifest row {number}: {error}") from error
            if (bam, identity) in bam_versions:
                raise ValueError(f"Sample manifest row {number} repeats a BAM generation")
            sample_ids.add(sample_id)
            bam_versions.add((bam, identity))
            samples.append(row)
    if not samples:
        raise ValueError("Sample manifest has no samples")
    with output.open("w", encoding="utf-8", newline="") as stream:
        for row in samples:
            stream.write("\t".join(row) + "\n")
    log(f"Validated sample manifest rows={len(samples)}")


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
        generation = GCS_IDENTITY.fullmatch(args.bam_identity)
        if not GCS_PATH.fullmatch(args.bam) or not generation:
            raise ValueError("A GCS BAM requires a gs:// object path and a generation:<number> identity")
        parts = urlsplit(args.bam)
        source = f"gs://{parts.netloc}{quote(parts.path, safe='/')}?generation={generation[1]}"
        env = gcs_environment(args.billing_project)
        log(f"Reading {args.contig} from GCS with the localized BAI")
    else:
        if not args.bam_identity.startswith("sha256:"):
            raise ValueError(
                "A local BAM requires a sha256:<digest> identity. Keep a generation-pinned GCS BAM remote."
            )
        source, env = local_input(args.bam, "BAM"), None
        verify_sha256(source, args.bam_identity.removeprefix("sha256:"), "BAM")
        log(f"Reading {args.contig} from a local BAM")
    run("samtools", "view", "-b", "-o", output_bam, "-X", source, bai, args.contig, env=env)
    header = run("samtools", "view", "-H", output_bam, capture=True)
    references = {
        field[3:] for line in header.splitlines() if line.startswith("@SQ\t")
        for field in line.split("\t")[1:] if field.startswith("SN:")
    }
    if args.contig not in references or len(references) < 2:
        raise ValueError(
            "NUMT filtering requires the selected contig and other references "
            "in the original whole-genome BAM header"
        )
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
        writer.writerow((
            "fraction_max_methylation", "input_alignments", "retained_alignments", "numt_alignments",
            "bam_identity", "bai_sha256", "alignment_scope", "sa_tags_preserved",
        ))
        writer.writerow((
            args.fraction_max_methylation, input_count, retained_count, numt_count,
            args.bam_identity, args.bai_sha256.lower(), args.alignment_scope, args.sa_tags_preserved,
        ))


def median_cpg_coverage(bed):
    coverage_column = None
    coverages = []
    with gzip.open(bed, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, start=1):
            line = line.rstrip("\r\n")
            if line.startswith("#chrom\t"):
                columns = line.split("\t")
                if coverage_column is not None or columns.count("cov") != 1:
                    raise ValueError(f"{bed.name}:{number} must declare one cov column")
                coverage_column = columns.index("cov")
            elif line and not line.startswith("#"):
                if coverage_column is None:
                    raise ValueError(f"{bed.name}:{number} is missing a cov column header")
                try:
                    coverage = int(line.split("\t")[coverage_column])
                except (ValueError, IndexError) as error:
                    raise ValueError(f"{bed.name}:{number} has an invalid cov value") from error
                if coverage < MIN_CPG_COVERAGE:
                    raise ValueError(f"{bed.name}:{number} has cov below the caller minimum")
                coverages.append(coverage)
    if coverage_column is None:
        raise ValueError(f"{bed.name} is missing a cov column header")
    return median(coverages) if coverages else None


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
    validate_alignment_provenance(args.alignment_scope, args.sa_tags_preserved)
    bai = local_input(args.bai, "BAI")
    verify_sha256(bai, args.bai_sha256, "BAI")
    output = Path("output")
    if output.exists():
        raise ValueError("The output directory already exists. Run from a fresh task directory.")

    with tempfile.TemporaryDirectory(prefix="downsample-", dir=".") as directory:
        scratch = Path(directory)
        results = scratch / "output"
        results.mkdir()
        input_bam = scratch / "input_slice.bam"
        retained_bam = scratch / "retained.bam"
        extract_contig(args, bai, input_bam)
        filter_contig(args, input_bam, retained_bam, scratch / "numt.bam", results / "filter_summary.tsv")
        eligible_bam = scratch / "eligible.bam"
        log("Selecting alignments for coverage planning and CpG calling")
        run(
            "samtools", "view", "-b", "-q", str(args.min_mapq), "-F", EXCLUDED_ALIGNMENT_FLAGS,
            "-o", eligible_bam, retained_bam,
        )
        eligible_count = int(run("samtools", "view", "-c", eligible_bam, capture=True))
        if eligible_count == 0:
            raise ValueError(f"No eligible alignments remain on {args.contig} after Himito and alignment filters")
        # HTSlib's expression evaluator does not support array-valued ML. Use -d for that tag.
        tagged_count = int(run(
            "samtools", "view", "-c", "-d", "ML", "-e", CPG_MODIFICATION_FILTER, eligible_bam, capture=True,
        ))
        if tagged_count == 0:
            raise ValueError(f"No eligible alignments on {args.contig} have C+m in MM and an ML tag")
        log(f"Eligible alignments={eligible_count}; eligible C+m-tagged alignments={tagged_count}")
        run("samtools", "index", eligible_bam)
        full_bed, full_index = pileup(eligible_bam, results, "full", args)
        baseline_coverage = median_cpg_coverage(results / full_bed)
        if baseline_coverage is None:
            raise ValueError("The full-depth BED has no CpG calls to plan downsampling")
        log(f"Full-depth median CpG coverage={baseline_coverage:g}")
        cutoff = args.fraction_max_methylation

        with (results / "run_manifest.tsv").open("w", encoding="utf-8", newline="") as stream:
            manifest = csv.writer(stream, delimiter="\t", lineterminator="\n")
            manifest.writerow(MANIFEST_FIELDS)
            manifest.writerow(("full", "", "", 1, baseline_coverage, "complete", full_bed, full_index, cutoff))

            subset = scratch / "subset.bam"
            for depth in args.target_depth:
                for seed in args.seed:
                    run_id = f"depth_{depth}_seed_{seed}"
                    if depth >= baseline_coverage:
                        log(f"Skipping {run_id}: target is at or above the full-depth median CpG coverage")
                        manifest.writerow((run_id, depth, seed, "", "", "skipped_insufficient_depth", "", "", cutoff))
                        continue
                    fraction = depth / baseline_coverage
                    log(f"Sampling whole reads for {run_id} at fraction {fraction:.12g}")
                    run(
                        "samtools", "view", "--subsample", str(fraction),
                        "--subsample-seed", str(seed), "-b", "-o", subset, eligible_bam,
                    )
                    if int(run("samtools", "view", "-c", subset, capture=True)) == 0:
                        log(f"No eligible alignments remain for {run_id}")
                        manifest.writerow((run_id, depth, seed, fraction, "", "no_eligible_reads", "", "", cutoff))
                        continue
                    run("samtools", "index", subset)
                    bed, index = pileup(subset, results, run_id, args)
                    observed_coverage = median_cpg_coverage(results / bed)
                    manifest.writerow((run_id, depth, seed, fraction, observed_coverage, "complete", bed, index, cutoff))
        results.rename(output)
    log("Wrote the Himito summary, run manifest, and combined CpG BEDs and indexes")


def parse_downsampling_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--bai", required=True)
    parser.add_argument("--bam-identity", required=True)
    parser.add_argument("--bai-sha256", required=True)
    parser.add_argument("--alignment-scope", required=True)
    parser.add_argument("--sa-tags-preserved", choices=("true", "false"), required=True)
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
    return args


def main():
    try:
        if sys.argv[1:2] == ["--validate-manifest"]:
            parser = argparse.ArgumentParser(description="Validate the sample manifest for the cohort workflow.")
            parser.add_argument("--validate-manifest", required=True)
            args = parser.parse_args()
            validate_sample_manifest(local_input(args.validate_manifest, "sample manifest"), Path("validated_samples.tsv"))
        else:
            downsample(parse_downsampling_args())
    except subprocess.CalledProcessError as error:
        print(f"Error: {error.cmd[0]} exited with status {error.returncode}", file=sys.stderr)
        return 1
    except (EOFError, OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
