#!/usr/bin/env python3
"""Stage the combined BED for one chromosome and run the CpG reducer."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory, TemporaryFile
from threading import Lock
import time


BED_SUFFIX = ".combined.bed.gz"
GCS_PATH = re.compile(r"gs://[a-z0-9][a-z0-9._-]*/[^\s?#]+")
IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
METADATA_URL = (
    "http://metadata.google.internal/computeMetadata/v1/instance/"
    "service-accounts/default/token"
)
MAX_DEPTH = 2**32 - 1
TABIX_TIMEOUT_SECONDS = 15 * 60
TABIX_DIAGNOSTIC_LIMIT = 16 * 1024


def local_file(value, label):
    if "://" in value:
        raise ValueError(f"File localization error: {label} must be a readable local file")
    path = Path(value).absolute()
    if not path.is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"Cannot read the local {label}")
    return path


def bed_source(filename, manifest_directory):
    if not filename or filename.endswith("/") or re.search(r"[\x00-\x1f\x7f]", filename):
        raise ValueError("Expected a BED prefix or a .combined.bed.gz path")
    source = filename if filename.endswith(BED_SUFFIX) else filename + BED_SUFFIX
    if "://" in source:
        if not GCS_PATH.fullmatch(source):
            raise ValueError("Expected a gs:// object path without a query or fragment")
        return source, source
    if "##idx##" in source:
        raise ValueError("Provide a combined BED path with its colocated .tbi index")
    path = manifest_directory / source
    if not path.is_file() or not Path(f"{path}.tbi").is_file():
        raise ValueError("Cannot find the local combined BED and its .tbi index")
    return str(path), str(path.resolve())


def read_manifest(value):
    path = local_file(value, "cohort manifest")
    samples, seen_ids, seen_beds = [], set(), set()
    header_seen = False
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        for number, row in enumerate(rows, 1):
            if not any(field.strip() for field in row):
                continue
            if row[:2] == ["identifier", "filename"]:
                if row[2:] not in ([], ["labels"]):
                    raise ValueError(f"Invalid manifest header at row {number}")
                if header_seen or samples:
                    raise ValueError(f"Unexpected manifest header at row {number}")
                header_seen = True
                continue
            if len(row) not in (2, 3):
                raise ValueError(f"Manifest row {number} requires an identifier, a filename and optional labels")
            identifier, filename = row[:2]
            if not IDENTIFIER.fullmatch(identifier):
                raise ValueError(
                    f"Invalid donor identifier at manifest row {number}. Start with an ASCII letter or digit "
                    "and use only ASCII letters, digits, underscores, periods, or hyphens"
                )
            if identifier in seen_ids:
                raise ValueError(f"Duplicate donor identifier at manifest row {number}")
            try:
                source, bed_key = bed_source(filename, path.parent)
            except ValueError as error:
                raise ValueError(f"Manifest row {number}. {error}") from error
            if bed_key in seen_beds:
                raise ValueError(f"Duplicate combined BED at manifest row {number}")
            seen_ids.add(identifier)
            seen_beds.add(bed_key)
            samples.append((identifier, source))
    if not samples:
        raise ValueError("Cohort manifest has no donors")
    return samples


def depth(value):
    if not re.fullmatch(r"[0-9]+", value) or not 0 < int(value) <= MAX_DEPTH:
        raise argparse.ArgumentTypeError("Depth must be a positive 32-bit integer")
    return int(value)


def read_cutoffs(value):
    values = [depth(part) for part in value.split(",")]
    if values != sorted(set(values)):
        raise argparse.ArgumentTypeError("Read cutoffs must be unique and increasing")
    return values


def validate_chromosomes(chromosomes):
    if not chromosomes or len(set(chromosomes)) != len(chromosomes):
        raise ValueError("Provide at least one chromosome and list each chromosome once")
    if any(not IDENTIFIER.fullmatch(chromosome) for chromosome in chromosomes):
        raise ValueError("Chromosome names must be valid single-contig tabix queries")


class GcsTokens:
    """Share short-lived VM credentials across concurrent tabix reads."""

    def __init__(self):
        self.lock = Lock()
        self.token = None
        self.refresh_at = 0
        self.retry_refresh_at = float("-inf")

    def get(self, rejected):
        with self.lock:
            now = time.monotonic()
            if now < self.refresh_at and (
                self.token != rejected or now < self.retry_refresh_at + 2
            ):
                return self.token
            try:
                data = subprocess.check_output(
                    ["curl", "--noproxy", "*", "--fail", "--silent", "--max-time", "5",
                     "-H", "Metadata-Flavor: Google", METADATA_URL],
                    stderr=subprocess.DEVNULL, timeout=10,
                )
                credentials = json.loads(data)
                token, lifetime = credentials["access_token"], int(credentials["expires_in"])
                if not isinstance(token, str) or not re.fullmatch(r"\S+", token) or lifetime < 1:
                    raise ValueError("Invalid VM credentials")
            except (OSError, subprocess.SubprocessError, KeyError, TypeError, ValueError) as error:
                raise ValueError("Cannot get GCS credentials from the task VM metadata server") from error
            if self.token is not None and rejected == self.token:
                self.retry_refresh_at = now
            self.token = token
            self.refresh_at = now + lifetime - min(240, lifetime // 2)
            return token


def contig_key(contig):
    name = contig.removeprefix("chr")
    if name in ("M", "MT", "NC_012920", "NC_012920.1"):
        return "MT"
    accession = re.fullmatch(r"NC_0000(0[1-9]|1[0-9]|2[0-4])(?:\.[0-9]+)?", name)
    if accession:
        chromosome = int(accession[1])
        return {23: "X", 24: "Y"}.get(chromosome, str(chromosome))
    return name


class ContigMismatch(ValueError):
    pass


def run_tabix(arguments, work, env, stdout=subprocess.PIPE):
    # Keep stderr private. A diagnostic can include the input object path.
    with TemporaryFile(dir=work) as diagnostics:
        result = subprocess.run(["tabix", *arguments], cwd=work, env=env, stdout=stdout,
                                stderr=diagnostics, timeout=TABIX_TIMEOUT_SECONDS)
        diagnostics.seek(0)
        message = diagnostics.read(TABIX_DIAGNOSTIC_LIMIT + 1).lower()
    if b"the index file is older than the data file" in message:
        raise ValueError("Tabix index is older than the combined BED")
    if b"eof marker is absent" in message or b"no bgzf eof marker" in message:
        raise ValueError("Tabix reports a missing BGZF EOF marker")
    if len(message) > TABIX_DIAGNOSTIC_LIMIT or b"[e::" in message:
        raise ValueError("Tabix reported a read error")
    result.check_returncode()
    return result.stdout


def fetch_slice(source, chromosome, output, work, env):
    raw = work / "slice.bed"
    indexed_source = f"{source}##idx##{source}.tbi"
    with raw.open("wb") as handle:
        run_tabix(["-h", indexed_source, chromosome], work, env, stdout=handle)
    with raw.open("rb") as handle:
        has_calls = any(line.strip() and not line.startswith(b"#") for line in handle)
    if not has_calls:
        contigs = run_tabix(["-l", indexed_source], work, env).decode().splitlines()
        if chromosome in contigs:
            raise ValueError(f"The tabix index lists {chromosome} but the query returned no calls")
        if any(contig_key(name) == contig_key(chromosome) for name in contigs):
            raise ContigMismatch(f"Contig naming mismatch for {chromosome}. Use the exact input contig name")
    with raw.open("rb") as handle, output.open("wb") as destination:
        with gzip.GzipFile(filename="", fileobj=destination, mode="wb", compresslevel=1, mtime=0) as staged:
            shutil.copyfileobj(handle, staged, length=1024 * 1024)
    return has_calls


def stage_sample(identifier, source, chromosome, output, scratch, tokens, billing_project):
    env = os.environ.copy()
    env.pop("GCS_OAUTH_TOKEN", None)
    env.pop("GCS_REQUESTER_PAYS_PROJECT", None)
    if billing_project:
        env["GCS_REQUESTER_PAYS_PROJECT"] = billing_project
    remote = source.startswith("gs://")
    attempts = 3 if remote else 1
    token = None
    for attempt in range(attempts):
        try:
            if remote:
                token = tokens.get(token)
                env["GCS_OAUTH_TOKEN"] = token
            with TemporaryDirectory(prefix="indexed-", dir=scratch) as directory:
                return fetch_slice(source, chromosome, output, Path(directory), env)
        except ContigMismatch as error:
            raise ValueError(f"Donor {identifier}. {error}") from error
        except (OSError, subprocess.SubprocessError, ValueError) as error:
            if attempt + 1 == attempts:
                detail = f" {error}." if isinstance(error, ValueError) else ""
                raise ValueError(
                    f"Indexed read failed for donor {identifier} on {chromosome}.{detail} "
                    "Check the combined BED, its colocated .tbi index, and input access"
                ) from error
            time.sleep(attempt + 1)


def summarize(args, samples):
    validate_chromosomes([args.chromosome])
    if args.workers < 1:
        raise ValueError("Workers must be positive")
    with TemporaryDirectory(prefix="cpg-statistics-", dir=Path.cwd()) as directory:
        scratch = Path(directory)
        slices = [scratch / f"donor-{number}.bed.gz" for number in range(1, len(samples) + 1)]
        tokens = GcsTokens()
        print(f"Staging {len(samples)} indexed combined BEDs for {args.chromosome}", flush=True)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs = [
                pool.submit(stage_sample, identifier, source, args.chromosome, output,
                            scratch, tokens, args.billing_project)
                for (identifier, source), output in zip(samples, slices)
            ]
            with_calls = 0
            try:
                for completed, job in enumerate(as_completed(jobs), 1):
                    with_calls += job.result()
                    if completed % 250 == 0 or completed == len(samples):
                        print(f"Staged {completed}/{len(samples)} donor BEDs. Donors with calls {with_calls}", flush=True)
            except BaseException:
                for job in jobs:
                    job.cancel()
                raise

        slice_list = scratch / "slices.txt"
        slice_list.write_text("".join(f"{path}\n" for path in slices), encoding="utf-8")
        subprocess.run(
            ["cpg_statistics_reduce", "--slices-list", str(slice_list),
             "--chromosome", args.chromosome, "--read-cutoffs", ",".join(map(str, args.read_cutoffs)),
             "--methylation-min-reads", str(args.methylation_min_reads), "--output-dir", args.output_dir],
            check=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    preflight = commands.add_parser("validate")
    preflight.add_argument("--chromosomes-file", required=True)
    stats = commands.add_parser("summarize")
    stats.add_argument("--chromosome", required=True)
    stats.add_argument("--workers", type=int, required=True)
    stats.add_argument("--output-dir", required=True)
    stats.add_argument("--billing-project")
    for command in (preflight, stats):
        command.add_argument("--manifest", required=True)
        command.add_argument("--read-cutoffs", type=read_cutoffs, required=True)
        command.add_argument("--methylation-min-reads", type=depth, required=True)

    args = parser.parse_args()
    try:
        samples = read_manifest(args.manifest)
        if args.command == "validate":
            chromosomes = local_file(args.chromosomes_file, "chromosome list")
            validate_chromosomes(chromosomes.read_text(encoding="utf-8").splitlines())
            Path("donor_count.txt").write_text(f"{len(samples)}\n", encoding="utf-8")
            print(f"Validated {len(samples)} donors", flush=True)
        else:
            summarize(args, samples)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(1, f"CpG statistics error. {error}\n")


if __name__ == "__main__":
    main()
