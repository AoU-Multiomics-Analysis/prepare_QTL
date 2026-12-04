version 1.0

import "MethBat_jointseg_merge_files.wdl" as aggregation alias RuntimeAttr as MergeRuntimeAttr

workflow MethBat_profile_segments {
    meta {
        description: "Profile every fitted combined methylation segment from a completed MethBat run. Profile chromosome and sample batches, then summarize donors across batches."
    }

    input {
        File manifest_file
        File combined_methyl_bedgraph
        String prefix
        Array[String] chromosomes = []
        Int samples_per_batch = 250

        String? gcs_billing_project
        Boolean allow_full_file_fallback = false
        Int profile_threads = 4
        Int profile_mem_gb = 16
        Int profile_disk_gb = 50
        Int gather_disk_gb = 150
        Int preemptible_tries = 3
        String docker_image = "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
        String? weighted_profile_image
        Int min_combined_depth = 4
        Int min_haplotype_depth = 4
        Int min_profile_cpgs = 1
    }

    parameter_meta {
        manifest_file: "The same sample manifest used for joint segmentation, with sample IDs and pb-CpG-tools BED prefixes."
        combined_methyl_bedgraph: "Fitted combined methylation bedGraph from a completed joint segmentation. A merged, gzip-compressed bedGraph is accepted."
        chromosomes: "An empty array profiles all chromosomes present in the bedGraph."
        samples_per_batch: "Number of donors in each profiling task for one chromosome."
        allow_full_file_fallback: "Stream and filter a complete sample BED if the indexed chromosome query fails."
        weighted_profile_image: "Supply a MethBat image with methbat_weighted_profile to enable read-weighted combined and haplotype estimates with one methylated and one unmethylated pseudocount per qualifying CpG."
        min_combined_depth: "Minimum reads at each CpG for weighted combined methylation."
        min_haplotype_depth: "Minimum reads on each haplotype at the same CpG for weighted ASM."
        min_profile_cpgs: "Minimum qualifying CpGs per donor and segment for each weighted estimate. ASM uses CpGs that pass the depth cutoff on both haplotypes."
    }

    call PrepareProfileInputs {
        input:
            manifest_file = manifest_file,
            combined_methyl_bedgraph = combined_methyl_bedgraph,
            chromosomes = chromosomes,
            samples_per_batch = samples_per_batch,
            docker_image = docker_image
    }

    scatter (chromosome_index in range(length(PrepareProfileInputs.region_files))) {
        File regions = PrepareProfileInputs.region_files[chromosome_index]
        String chromosome = PrepareProfileInputs.selected_chromosomes[chromosome_index]

        scatter (sample_batch in PrepareProfileInputs.sample_batches) {
            call ProfileSegmentBatch {
                input:
                    regions = regions,
                    sample_batch = sample_batch,
                    gcs_billing_project = gcs_billing_project,
                    allow_full_file_fallback = allow_full_file_fallback,
                    threads = profile_threads,
                    mem_gb = profile_mem_gb,
                    disk_gb = profile_disk_gb,
                    preemptible_tries = preemptible_tries,
                    use_weighted_profile = defined(weighted_profile_image),
                    min_combined_depth = min_combined_depth,
                    min_haplotype_depth = min_haplotype_depth,
                    min_profile_cpgs = min_profile_cpgs,
                    docker_image = select_first([weighted_profile_image, docker_image])
            }
        }

        call GatherSegmentProfiles {
            input:
                regions = regions,
                sample_batches = PrepareProfileInputs.sample_batches,
                profiles = ProfileSegmentBatch.profile_table,
                prefix = prefix + "." + chromosome,
                disk_gb = gather_disk_gb,
                preemptible_tries = preemptible_tries,
                use_weighted_profile = defined(weighted_profile_image),
                docker_image = docker_image
        }
    }

    MergeRuntimeAttr summary_runtime = object {
        docker: docker_image,
        preemptible_tries: preemptible_tries
    }

    call aggregation.MergeChromosomeTables as MergeRegionSummaries {
        input:
            files = GatherSegmentProfiles.region_summary,
            output_name = prefix + ".region_summary.tsv",
            table_type = "summary",
            runtime_attr_override = summary_runtime
    }

    output {
        Array[String] profiled_chromosomes = PrepareProfileInputs.selected_chromosomes
        Array[File] fitted_regions_by_chromosome = PrepareProfileInputs.region_files
        Array[Array[File]] chromosome_profile_tables = ProfileSegmentBatch.profile_table
        Array[File] chromosome_profile_beds = GatherSegmentProfiles.profile_bed
        Array[File] chromosome_asm_profile_beds = GatherSegmentProfiles.asm_profile_bed
        Array[File] chromosome_region_summaries = GatherSegmentProfiles.region_summary
        File region_summary = MergeRegionSummaries.merged_gz
    }
}

task PrepareProfileInputs {
    input {
        File manifest_file
        File combined_methyl_bedgraph
        Array[String] chromosomes
        Int samples_per_batch
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=prepare_profile_inputs
        printf 'stage=%s start_time=%s dimensions=samples_per_batch:%s outputs=chromosomes.list,regions-*.tsv,samples-*.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{samples_per_batch}"
        python3 - \
            --bedgraph-list '~{write_lines([combined_methyl_bedgraph])}' \
            --manifest-list '~{write_lines([manifest_file])}' \
            --chromosomes-list '~{write_lines(chromosomes)}' \
            --chromosome-count "~{length(chromosomes)}" \
            --samples-per-batch "~{samples_per_batch}" <<'PYTHON_PREPARE'
import argparse
import gzip
from pathlib import Path


REGION_HEADER = "chrom\tstart\tend\tregion_id\tfitted_combined_methyl\n"
SAMPLE_HEADER = "identifier\tfilename\tlabels\n"


def open_local(path):
    if str(path).startswith("gs://"):
        raise ValueError(f"localization error: unresolved cloud URI {path}")
    try:
        with open(path, "rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        opener = gzip.open if compressed else open
        return opener(path, "rt", encoding="utf-8")
    except OSError as error:
        raise ValueError(f"localization error: cannot read {path}: {error.strerror}") from error


def read_list(path):
    with open_local(path) as handle:
        return handle.read().splitlines()


def read_input_path(list_path):
    entries = read_list(list_path)
    if len(entries) != 1 or not entries[0]:
        raise ValueError(f"{list_path}: expected exactly one localized input filename")
    return entries[0]


def read_regions(handle, path):
    previous_end = {}
    for line_number, line in enumerate(handle, 1):
        if not line.strip() or line.startswith("#"):
            continue
        columns = line.rstrip("\r\n").split("\t")
        where = f"{path}:{line_number}"
        if len(columns) != 4:
            raise ValueError(f"{where}: expected chromosome, start, end, and fitted methylation")
        chrom, start, end, score = columns
        if not chrom or any(char.isspace() for char in chrom):
            raise ValueError(f"{where}: invalid chromosome {chrom!r}")
        try:
            start, end = int(start), int(end)
            methylation = float(score)
        except ValueError as error:
            raise ValueError(f"{where}: invalid coordinate or fitted methylation score") from error
        if not 0 <= start < end:
            raise ValueError(f"{where}: expected a nonnegative start and a greater end")
        if not 0.0 <= methylation <= 1.0:
            raise ValueError(f"{where}: fitted methylation must be between 0 and 1")
        if start < previous_end.get(chrom, 0):
            raise ValueError(f"{where}: intervals on {chrom} overlap or are out of order")
        previous_end[chrom] = end
        yield chrom, start, end, methylation


def split_regions(path, chromosomes):
    requested = {chrom: index for index, chrom in enumerate(chromosomes)}
    files = {}
    counts = {}
    current_chrom = None
    output = None
    try:
        with open_local(path) as handle:
            for chrom, start, end, methylation in read_regions(handle, path):
                if requested and chrom not in requested:
                    continue
                if chrom != current_chrom:
                    if output is not None:
                        output.close()
                    if chrom not in files:
                        index = requested[chrom] if requested else len(files)
                        files[chrom] = f"regions-{index:05d}.tsv"
                        counts[chrom] = 0
                        output = open(files[chrom], "w", encoding="utf-8")
                        output.write(REGION_HEADER)
                    else:
                        output = open(files[chrom], "a", encoding="utf-8")
                    current_chrom = chrom
                region_id = f"{chrom}:{start}-{end}"
                output.write(f"{chrom}\t{start}\t{end}\t{region_id}\t{methylation}\n")
                counts[chrom] += 1
    finally:
        if output is not None:
            output.close()
    missing = requested.keys() - files.keys()
    if missing:
        raise ValueError(f"{path}: no fitted intervals for {', '.join(sorted(missing))}")
    if not files:
        raise ValueError(f"{path}: no fitted intervals")
    order = chromosomes or list(files)
    for chrom in order:
        print(f"Prepared {counts[chrom]:,} fitted intervals on {chrom}", flush=True)
    return order


def read_samples(handle, path):
    seen = set()
    first = True
    for line_number, line in enumerate(handle, 1):
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if first:
            first = False
            if fields in (["identifier", "filename"], ["identifier", "filename", "labels"]):
                continue
        if len(fields) not in (2, 3) or not fields[0].strip() or not fields[1].strip():
            raise ValueError(f"{path}:{line_number}: expected identifier, filename, and optional labels")
        if fields[0] in seen:
            raise ValueError(f"{path}:{line_number}: duplicate identifier {fields[0]!r}")
        seen.add(fields[0])
        yield fields + [""] * (3 - len(fields))


def split_sample_batches(path, samples_per_batch):
    output = None
    n_samples = 0
    batch_count = 0
    try:
        with open_local(path) as handle:
            for fields in read_samples(handle, path):
                if n_samples % samples_per_batch == 0:
                    if output is not None:
                        output.close()
                    filename = f"samples-{batch_count:05d}.tsv"
                    batch_count += 1
                    output = open(filename, "w", encoding="utf-8")
                    output.write(SAMPLE_HEADER)
                output.write("\t".join(fields) + "\n")
                n_samples += 1
    finally:
        if output is not None:
            output.close()
    if not batch_count:
        raise ValueError(f"{path}: sample manifest has no samples")
    print(f"Prepared {n_samples:,} samples in {batch_count:,} batches", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bedgraph-list", required=True)
    parser.add_argument("--manifest-list", required=True)
    parser.add_argument("--chromosomes-list", required=True)
    parser.add_argument("--chromosome-count", required=True, type=int)
    parser.add_argument("--samples-per-batch", required=True, type=int)
    args = parser.parse_args()
    try:
        if args.samples_per_batch < 1:
            raise ValueError("--samples-per-batch must be positive")
        # Cromwell writes a newline for write_lines([]). Use the typed count
        # to distinguish omitted chromosome selection from an explicit blank.
        chromosomes = read_list(args.chromosomes_list) if args.chromosome_count else []
        if (len(chromosomes) != args.chromosome_count
                or any(not chrom or any(char.isspace() for char in chrom) for chrom in chromosomes)
                or len(set(chromosomes)) != len(chromosomes)):
            raise ValueError("--chromosomes-list must contain unique, nonempty chromosome names")
        manifest = read_input_path(args.manifest_list)
        bedgraph = read_input_path(args.bedgraph_list)
        split_sample_batches(manifest, args.samples_per_batch)
        selected_chromosomes = split_regions(bedgraph, chromosomes)
        Path("chromosomes.list").write_text("\n".join(selected_chromosomes) + "\n", encoding="utf-8")
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR {error}\n")


if __name__ == "__main__":
    main()
PYTHON_PREPARE
        printf 'stage=%s completion_time=%s dimensions=complete outputs=chromosomes.list,regions-*.tsv,samples-*.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    output {
        # Zero-padded filenames give glob the same order as the chromosome and sample lists.
        Array[File] region_files = glob("regions-*.tsv")
        Array[File] sample_batches = glob("samples-*.tsv")
        Array[String] selected_chromosomes = read_lines("chromosomes.list")
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "4 GiB"
        disks: "local-disk 20 SSD"
    }
}

task ProfileSegmentBatch {
    input {
        File regions
        File sample_batch
        String? gcs_billing_project
        Boolean allow_full_file_fallback
        Int threads
        Int mem_gb
        Int disk_gb
        Int preemptible_tries
        String docker_image
        Boolean use_weighted_profile = false
        Int min_combined_depth = 4
        Int min_haplotype_depth = 4
        Int min_profile_cpgs = 1
    }

    command <<<
        set -euo pipefail
        stage=profile_segment_batch
        printf 'stage=%s start_time=%s dimensions=workers:%s outputs=profile_batch.tsv.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{threads}"
        python3 - \
            --regions-list '~{write_lines([regions])}' \
            --samples-list '~{write_lines([sample_batch])}' \
            --billing-project-list '~{write_lines([select_first([gcs_billing_project, ""])])}' \
            --output profile_batch.tsv.gz \
            --threads "~{threads}" \
            --min-combined-depth "~{min_combined_depth}" \
            --min-haplotype-depth "~{min_haplotype_depth}" \
            --min-profile-cpgs "~{min_profile_cpgs}" \
            ~{true="--use-weighted-profile" false="" use_weighted_profile} \
            ~{true="--allow-full-file-fallback" false="" allow_full_file_fallback} <<'PYTHON_BATCH'
"""Quantify one chromosome's fitted segments for a batch of samples."""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
from math import isfinite
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from threading import Lock
import time
import urllib.request

FIELDS = (
    "sample_id", "region_id", "summary_label", "mean_combined_methyl",
    "mean_hap1_methyl", "mean_hap2_methyl", "mean_meth_delta",
    "median_total_coverage", "num_phased_cpgs", "num_partial_cpgs",
    "num_unphased_cpgs", "asm_fishers_pvalue",
)
WEIGHTED_FIELDS = (
    "sample_id", "region_id", "combined_weighted_raw_pp", "combined_weighted_pp",
    "n_combined_cpgs", "combined_methylated_reads", "combined_unmethylated_reads",
    "combined_median_depth", "hap1_weighted_raw_pp", "hap1_weighted_pp",
    "hap2_weighted_raw_pp", "hap2_weighted_pp", "asm_delta_pp", "asm_abs_delta_pp",
    "n_asm_cpgs", "hap1_methylated_reads", "hap1_unmethylated_reads",
    "hap2_methylated_reads", "hap2_unmethylated_reads", "asm_fishers_pvalue",
)
REGION_FIELDS = ("chrom", "start", "end", "region_id", "fitted_combined_methyl")
NO_DATA = ("NoData", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, "NA")
ROUTINE_LOG = re.compile(r"^\[\S+\s+(?:INFO|DEBUG|TRACE)\s+methbat(?:::.*?)?\]")
METADATA_TOKEN = "http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token"


def log(message):
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{timestamp}] {message}", flush=True)


def file_list_value(path, *, allow_empty=False):
    lines = Path(path).read_text().splitlines()
    if len(lines) != 1 or (not lines[0] and not allow_empty):
        raise ValueError(f"Expected one entry in {path}")
    return lines[0]


def localized_input_path(path_list):
    path = file_list_value(path_list)
    if path.startswith("gs://") or not Path(path).is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {path}")
    return path


def read_regions(source, target):
    region_ids = []
    chrom = None
    previous_end = 0
    with open(source, newline="") as handle, target.open("w", newline="") as output:
        rows = csv.DictReader(handle, delimiter="\t")
        if not set(REGION_FIELDS).issubset(rows.fieldnames or ()):
            raise ValueError(f"Missing profile region columns in {source}")
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "start", "end", "cpg_label"))
        for row in rows:
            chromosome, start, end, region_id, _ = (row[name] for name in REGION_FIELDS)
            start, end = int(start), int(end)
            if chrom is None:
                chrom = chromosome
            if not chrom or chromosome != chrom or not previous_end <= start < end:
                raise ValueError(f"Unexpected, overlapping or unsorted profile region {chromosome}:{start}-{end}")
            if region_id != f"{chrom}:{start}-{end}":
                raise ValueError(f"Unexpected identifier {region_id} for {chrom}:{start}-{end}")
            previous_end = end
            region_ids.append(region_id)
            writer.writerow((chrom, start, end, region_id))
    if not region_ids:
        raise ValueError(f"No fitted methylation intervals in {source}")
    return chrom, region_ids


def read_samples(source):
    with open(source, newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not {"identifier", "filename"}.issubset(rows.fieldnames or ()):
            raise ValueError(f"Missing sample manifest columns in {source}")
        samples = [(row["identifier"], row["filename"]) for row in rows]
    identifiers = {identifier for identifier, _ in samples}
    if (not samples or len(identifiers) != len(samples)
            or any(not identifier or not filename for identifier, filename in samples)):
        raise ValueError(f"Expected at least one sample and unique identifiers in {source}")
    return samples


class GcsToken:
    """Share a short-lived access token across workers without writing it to disk."""

    def __init__(self):
        self.lock = Lock()
        self.token = ""
        self.refresh_at = 0
        self.checked_at = 0
        self.metadata = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    def fetch(self, now):
        try:
            request = urllib.request.Request(METADATA_TOKEN, headers={"Metadata-Flavor": "Google"})
            with self.metadata.open(request, timeout=5) as response:
                metadata = json.load(response)
            token = metadata["access_token"]
            refresh_at = now + int(metadata["expires_in"]) - 240
            if isinstance(token, str) and token and refresh_at > now:
                return token, refresh_at
        except (OSError, ValueError, TypeError, KeyError):
            pass

        for args in (["application-default", "print-access-token"], ["print-access-token"]):
            try:
                token = subprocess.check_output(
                    ["gcloud", "auth", *args], stderr=subprocess.DEVNULL, text=True, timeout=10,
                ).strip()
            except (OSError, subprocess.SubprocessError):
                continue
            if token:
                return token, now + 60
        return "", now + 10

    def get(self, retried_token=None):
        with self.lock:
            now = time.time()
            if now >= self.refresh_at or (
                self.token and self.token == retried_token and now - self.checked_at >= 2
            ):
                self.token, self.refresh_at = self.fetch(now)
                self.checked_at = now
            return self.token


def index_slice(source, chrom, target, env, directory):
    """Replace the slice only after both tabix and bgzip exit successfully."""
    with target.open("wb") as output, subprocess.Popen(
        ["tabix", "-h", source, chrom], stdout=subprocess.PIPE, env=env, cwd=directory,
    ) as reader:
        with reader.stdout as pipe:
            compressed = subprocess.run(["bgzip", "-l", "1", "-c"], stdin=pipe, stdout=output)
        return reader.wait() == 0 and compressed.returncode == 0


def stream_slice(source, chrom, target, billing):
    remote = source.startswith("gs://")
    command = ["gsutil", "-u", billing, "cat", source] if billing else ["gsutil", "cat", source]
    reader = subprocess.Popen(command, stdout=subprocess.PIPE) if remote else None
    try:
        with (reader.stdout if reader is not None else open(source, "rb")) as raw:
            with gzip.GzipFile(fileobj=raw) as rows, target.open("wb") as output:
                with subprocess.Popen(["bgzip", "-l", "1", "-c"], stdin=subprocess.PIPE, stdout=output) as writer:
                    chromosome = chrom.encode()
                    with writer.stdin as pipe:
                        for row in rows:
                            if row.startswith(b"#") or row.split(b"\t", 1)[0] == chromosome:
                                pipe.write(row)
                    if writer.wait():
                        raise RuntimeError(f"Could not compress the chromosome slice from {source}")
        if reader is not None and reader.wait():
            raise RuntimeError(f"Could not stream {source}")
    finally:
        if reader is not None and reader.poll() is None:
            reader.terminate()
            reader.wait()


def stage_track(source, chrom, target, billing, token_cache, allow_fallback, *, build_index):
    remote = source.startswith("gs://")
    if not remote:
        source = str(Path(source).resolve(strict=True))
    env = os.environ.copy()
    if remote and billing:
        env["GCS_REQUESTER_PAYS_PROJECT"] = billing
    token = None
    with TemporaryDirectory(prefix="tabix-", dir=target.parent) as work:
        for attempt in range(3 if remote else 1):
            if remote:
                token = token_cache.get(token)
                if token:
                    env["GCS_OAUTH_TOKEN"] = token
                else:
                    env.pop("GCS_OAUTH_TOKEN", None)
            if index_slice(source, chrom, target, env, work):
                break
            if remote and attempt < 2:
                time.sleep(2 * (attempt + 1))
        else:
            if not allow_fallback:
                raise RuntimeError(f"Indexed read failed for {source}. Check the BED, its index, and access.")
            log(f"WARN streaming the whole file {source} after indexed reads failed")
            stream_slice(source, chrom, target, billing)
    if build_index:
        subprocess.run(["tabix", "-p", "bed", str(target)], check=True)


def number(row, key):
    value = row[key].strip()
    if value.upper() in ("", "NA", "NAN"):
        return None
    parsed = float(value)
    if not isfinite(parsed):
        raise ValueError(f"Nonfinite value in profile field {key}")
    return parsed


def read_measurements(path, identifier, region_ids):
    result = {}
    with path.open(newline="") as handle:
        rows = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        if not {"chrom", "start", "end", *FIELDS[2:]}.issubset(rows.fieldnames or ()):
            raise ValueError(f"Missing columns in the MethBat profile for sample {identifier}")
        for row in rows:
            region_id = f"{row['chrom']}:{int(row['start'])}-{int(row['end'])}"
            if region_id not in region_ids or region_id in result:
                raise ValueError(f"Unexpected or repeated region {region_id} for sample {identifier}")
            label = row["summary_label"]
            if label == "NoData":
                result[region_id] = NO_DATA
                continue
            combined, hap1, hap2, delta, coverage = (number(row, field) for field in FIELDS[3:8])
            counts = tuple(int(row[field]) for field in FIELDS[8:11])
            if any(value is not None and not 0 <= value <= 1 for value in (combined, hap1, hap2)):
                raise ValueError(f"Expected MethBat v0.17 methylation fractions for {identifier}, {region_id}")
            if (delta is not None and not -1 <= delta <= 1
                    or any(count < 0 for count in counts) or coverage is not None and coverage < 0):
                raise ValueError(f"Invalid haplotype delta, CpG count or coverage for {identifier}, {region_id}")
            if not any(counts):
                result[region_id] = NO_DATA
                continue
            paired = counts[0] > 0 and hap1 is not None and hap2 is not None
            pvalue = number(row, "asm_fishers_pvalue") if paired else None
            if pvalue is not None and not 0 <= pvalue <= 1:
                raise ValueError(f"Invalid ASM p-value for {identifier}, {region_id}")
            result[region_id] = tuple(
                "NA" if value is None else value
                for value in (label, combined, hap1, hap2, delta if paired else None, coverage, *counts, pvalue)
            )
    return result


def weighted_measurements(kernel_args, source_regions, pileup, output, identifier, region_ids):
    with output.open("w") as handle:
        subprocess.run(
            ["methbat_weighted_profile", "--regions", source_regions,
             "--combined", f"{pileup}.combined.bed.gz", "--hap1", f"{pileup}.hap1.bed.gz",
             "--hap2", f"{pileup}.hap2.bed.gz", *kernel_args],
            stdout=handle, check=True,
        )
    result = {}
    with output.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if tuple(next(rows, [])) != WEIGHTED_FIELDS[1:]:
            raise ValueError(f"Unexpected weighted profile columns for sample {identifier}")
        for row in rows:
            if len(row) != len(WEIGHTED_FIELDS) - 1 or row[0] not in region_ids or row[0] in result:
                raise ValueError(f"Unexpected weighted profile row for sample {identifier}")
            result[row[0]] = row[1:]
    if len(result) != len(region_ids):
        raise ValueError(f"Missing weighted profile rows for sample {identifier}")
    return result


def profile_sample(sample, native_regions, source_regions, region_ids, chrom, work, billing,
                   token_cache, allow_fallback, kernel_args):
    identifier, source_prefix = sample
    with TemporaryDirectory(prefix="sample-", dir=work) as directory:
        directory = Path(directory)
        pileup = directory / "pileup"
        for kind in ("combined", "hap1", "hap2"):
            track = Path(f"{pileup}.{kind}.bed.gz")
            stage_track(f"{source_prefix}.{kind}.bed.gz", chrom, track, billing, token_cache,
                        allow_fallback, build_index=kernel_args is None)
            if kind == "combined" and kernel_args is None:
                with gzip.open(track, "rb") as handle:
                    if not any(line.strip() and not line.startswith(b"#") for line in handle):
                        return {}
        output = directory / "profile.tsv"
        if kernel_args is not None:
            return weighted_measurements(kernel_args, source_regions, pileup, output, identifier, region_ids)
        profile = subprocess.run(
            ["methbat", "profile", "--input-prefix", str(pileup), "--input-regions",
             str(native_regions), "--output-region-profile", str(output)],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, errors="replace",
        )
        for line in profile.stderr.splitlines(keepends=True):
            if profile.returncode or not ROUTINE_LOG.match(line):
                print(line, end="", file=sys.stderr, flush=True)
        if profile.returncode:
            raise RuntimeError(f"MethBat profile failed for sample {identifier}: exit {profile.returncode}")
        return read_measurements(output, identifier, region_ids)


def write_sorted(unsorted, output, scratch, fields):
    env = dict(os.environ, LC_ALL="C")
    with gzip.open(output, "wt", encoding="utf-8", newline="", compresslevel=1) as handle:
        handle.write("\t".join(fields) + "\n")
        with subprocess.Popen(
            ["sort", "-s", "-t", "\t", "-k1,1n", "-S", "64M", "-T", str(scratch), str(unsorted)],
            env=env, text=True, stdout=subprocess.PIPE,
        ) as sorter:
            with sorter.stdout as rows:
                for row in rows:
                    handle.write(row.split("\t", 1)[1])
            if sorter.wait():
                raise RuntimeError("Could not sort the batch profile by region")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions-list", required=True)
    parser.add_argument("--samples-list", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--billing-project-list", required=True)
    parser.add_argument("--allow-full-file-fallback", action="store_true")
    parser.add_argument("--use-weighted-profile", action="store_true")
    parser.add_argument("--min-combined-depth", required=True, type=int)
    parser.add_argument("--min-haplotype-depth", required=True, type=int)
    parser.add_argument("--min-profile-cpgs", required=True, type=int)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    kernel_args = None
    if args.use_weighted_profile:
        if min(args.min_combined_depth, args.min_haplotype_depth, args.min_profile_cpgs) < 1:
            parser.error("Weighted depth and CpG cutoffs must be positive")
        if shutil.which("methbat_weighted_profile") is None:
            parser.error("weighted_profile_image must contain methbat_weighted_profile")
        kernel_args = [
            "--min-combined-depth", str(args.min_combined_depth),
            "--min-haplotype-depth", str(args.min_haplotype_depth),
            "--min-cpgs", str(args.min_profile_cpgs),
        ]

    samples = read_samples(localized_input_path(args.samples_list))
    regions_path = localized_input_path(args.regions_list)
    billing = file_list_value(args.billing_project_list, allow_empty=True)
    with TemporaryDirectory(prefix="profile-batch-", dir=".") as directory:
        work = Path(directory).resolve()
        native_regions = work / "regions.tsv"
        chrom, region_order = read_regions(regions_path, native_regions)
        region_ids = set(region_order)
        token_cache = GcsToken()
        workers = min(len(samples), args.threads)
        method = "read-weighted methylation and ASM" if args.use_weighted_profile else "MethBat"
        log(f"Profiling {len(samples)} samples at {len(region_order)} fitted intervals on {chrom} "
            f"with {workers} workers using {method}")
        if args.use_weighted_profile:
            log(f"Depth cutoffs: combined={args.min_combined_depth}, each haplotype="
                f"{args.min_haplotype_depth}, minimum qualifying CpGs={args.min_profile_cpgs}")

        def quantify(sample):
            return profile_sample(sample, native_regions, regions_path, region_ids, chrom, work,
                                  billing, token_cache, args.allow_full_file_fallback, kernel_args)

        unsorted = work / "profile.unsorted.tsv"
        with unsorted.open("w", newline="") as handle, ThreadPoolExecutor(max_workers=workers) as pool:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for start in range(0, len(samples), workers):
                batch = samples[start:start + workers]
                for (identifier, _), results in zip(batch, pool.map(quantify, batch)):
                    for index, region_id in enumerate(region_order):
                        writer.writerow((index, identifier, region_id, *results.get(region_id, NO_DATA)))
                processed = min(start + workers, len(samples))
                if processed == len(samples) or processed // 50 > start // 50:
                    log(f"Samples profiled on {chrom}: {processed}/{len(samples)}")
        write_sorted(unsorted, args.output, work, WEIGHTED_FIELDS if args.use_weighted_profile else FIELDS)
    log(f"Wrote fitted-region profiles to {args.output}")


if __name__ == "__main__":
    main()
PYTHON_BATCH
        printf 'stage=%s completion_time=%s dimensions=complete outputs=profile_batch.tsv.gz\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    output {
        File profile_table = "profile_batch.tsv.gz"
    }

    runtime {
        docker: docker_image
        cpu: threads
        memory: mem_gb + " GiB"
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: preemptible_tries
    }
}

task GatherSegmentProfiles {
    input {
        File regions
        Array[File] sample_batches
        Array[File] profiles
        String prefix
        Int disk_gb
        Int preemptible_tries
        String docker_image
        Boolean use_weighted_profile = false
    }

    command <<<
        set -euo pipefail
        IFS= read -r run_prefix < '~{write_lines([prefix])}'
        stage=gather_segment_profiles
        output_suffixes=profile.bed.gz,asm_profile.bed.gz,region_summary.tsv.gz
        printf 'stage=%s start_time=%s dimensions=batches:%s outputs=%s prefix=%s\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(profiles)}" "$output_suffixes" "$run_prefix"
        python3 - \
            --regions-list '~{write_lines([regions])}' \
            --profiles-list '~{write_lines(profiles)}' \
            --samples-list '~{write_lines(sample_batches)}' \
            --prefix "${run_prefix}" \
            ~{true="--use-weighted-profile" false="" use_weighted_profile} <<'PYTHON_GATHER'
import argparse
import csv
from contextlib import ExitStack
from dataclasses import dataclass
import gzip
from math import isfinite
import os
from pathlib import Path
import resource
from statistics import fmean, stdev
from tempfile import TemporaryDirectory


PROFILE_HEADER = (
    "sample_id", "region_id", "summary_label", "mean_combined_methyl",
    "mean_hap1_methyl", "mean_hap2_methyl", "mean_meth_delta", "median_total_coverage",
    "num_phased_cpgs", "num_partial_cpgs", "num_unphased_cpgs", "asm_fishers_pvalue",
)
WEIGHTED_PROFILE_HEADER = (
    "sample_id", "region_id", "combined_weighted_raw_pp", "combined_weighted_pp",
    "n_combined_cpgs", "combined_methylated_reads", "combined_unmethylated_reads",
    "combined_median_depth", "hap1_weighted_raw_pp", "hap1_weighted_pp", "hap2_weighted_raw_pp",
    "hap2_weighted_pp", "asm_delta_pp", "asm_abs_delta_pp", "n_asm_cpgs",
    "hap1_methylated_reads", "hap1_unmethylated_reads", "hap2_methylated_reads",
    "hap2_unmethylated_reads", "asm_fishers_pvalue",
)
REGION_HEADER = ("chrom", "start", "end", "region_id", "fitted_combined_methyl")
SUMMARY_HEADER = (
    "region_id", "chrom", "start", "end", "length_bp", "fitted_methylation_label", "n_samples_expected",
    "n_combined_observed", "n_no_data", "n_combined_na", "fraction_combined_na", "n_with_coverage",
    "mean_sample_median_coverage", "median_sample_median_coverage", "p10_sample_median_coverage",
    "median_observed_cpgs", "mean_combined_methyl", "median_combined_methyl", "sd_combined_methyl",
    "iqr_combined_methyl", "cv_combined_methyl", "n_haplotype_delta", "mean_abs_haplotype_delta",
    "fitted_combined_methyl",
)
WEIGHTED_SUMMARY_FIELDS = (
    "median_matched_asm_cpgs", "median_hap1_total_reads_per_donor",
    "median_hap2_total_reads_per_donor",
)


@dataclass(frozen=True)
class Shard:
    path: Path
    samples: tuple
    temporary: bool = False


def read_paths(path):
    paths = Path(path).read_text(encoding="utf-8").splitlines()
    if not paths:
        raise ValueError(f"Expected input paths in {path}")
    for value in paths:
        if value.startswith("gs://") or not Path(value).is_file() or not os.access(value, os.R_OK):
            raise ValueError(f"localization error: cannot read {value}")
    return [Path(value) for value in paths]


def table(handle, header, *, quoting=csv.QUOTE_MINIMAL):
    reader = csv.reader(handle, delimiter="\t", quoting=quoting)
    if tuple(next(reader, [])) != header:
        raise ValueError(f"Unexpected TSV header in {handle.name}")
    return reader


def read_shards(profile_list, sample_list):
    profiles, manifests = read_paths(profile_list), read_paths(sample_list)
    if len(profiles) != len(manifests):
        raise ValueError("Profile shard and sample batch counts differ")
    shards, seen = [], set()
    for profile, manifest in zip(profiles, manifests):
        ids = []
        with manifest.open(encoding="utf-8", newline="") as handle:
            for sample, _, _ in table(handle, ("identifier", "filename", "labels"), quoting=csv.QUOTE_NONE):
                if not sample.strip() or any(ch in sample for ch in "\t\n\r") or sample in seen:
                    raise ValueError(f"Invalid or repeated sample {sample!r} in {manifest}")
                ids.append(sample)
                seen.add(sample)
        if not ids:
            raise ValueError(f"No samples in {manifest}")
        shards.append(Shard(profile, tuple(ids)))
    return shards


def read_regions(path):
    chromosome, previous_end = None, 0
    with path.open(encoding="utf-8", newline="") as handle:
        for chrom, start, end, region_id, fitted in table(handle, REGION_HEADER):
            start, end, fitted = int(start), int(end), float(fitted)
            if (not chrom or chromosome not in (None, chrom) or start < previous_end
                    or end <= start or region_id != f"{chrom}:{start}-{end}"
                    or not 0 <= fitted <= 1):
                raise ValueError(f"Unexpected fitted region {region_id!r} in {path}")
            chromosome, previous_end = chrom, end
            yield chrom, start, end, region_id, fitted


def region_rows(shards, region_id, header):
    for shard, reader in shards:
        for sample in shard.samples:
            row = next(reader, [])
            if len(row) != len(header) or row[0] != sample or row[1] != region_id:
                raise ValueError(
                    f"Expected sample {sample!r} and region {region_id!r} in {shard.path}"
                )
            yield row


def stream_regions(regions, shards, header):
    with ExitStack() as stack:
        readers = []
        for shard in shards:
            handle = stack.enter_context(gzip.open(shard.path, "rt", encoding="utf-8", newline=""))
            readers.append((shard, table(handle, header)))
        for region in read_regions(regions):
            yield region, region_rows(readers, region[3], header)
        for shard, reader in readers:
            if next(reader, None) is not None:
                raise ValueError(f"Unexpected trailing profile rows in {shard.path}")


def writer(handle):
    return csv.writer(handle, delimiter="\t", lineterminator="\n")


def consolidate(regions, shards, scratch, header):
    soft_limit, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
    fan_in = 256 if soft_limit == resource.RLIM_INFINITY else max(2, min(256, soft_limit - 16))
    level = 0
    while len(shards) > fan_in:
        merged = []
        for start in range(0, len(shards), fan_in):
            group = shards[start:start + fan_in]
            if len(group) == 1:
                merged.append(group[0])
                continue
            target = scratch / f"group-{level}-{start}.tsv.gz"
            with gzip.open(target, "wt", encoding="utf-8", newline="", compresslevel=1) as handle:
                output = writer(handle)
                output.writerow(header)
                for _, rows in stream_regions(regions, group, header):
                    output.writerows(rows)
            merged.append(Shard(target, tuple(sample for shard in group for sample in shard.samples), True))
            for shard in group:
                if shard.temporary:
                    shard.path.unlink()
        shards = merged
        level += 1
    return shards


def number(raw, low, high):
    if raw.upper() in ("", "NA", "NAN"):
        return None
    value = float(raw)
    if not isfinite(value) or not low <= value <= high:
        raise ValueError(f"Invalid profile value {raw!r}, expected {low} to {high}")
    return value


def metrics(row):
    methyl = number(row[3], 0, 1)
    coverage = number(row[7], 0, float("inf"))
    delta = number(row[6], -1, 1)
    phased, partial, unphased = map(int, row[8:11])
    if min(phased, partial, unphased) < 0:
        raise ValueError(f"Negative CpG count for {row[0]} at {row[1]}")
    return methyl, coverage, phased + partial + unphased, delta, row[2] == "NoData"


def weighted_metrics(row):
    try:
        methyl = number(row[3], 0, 100)
        coverage = number(row[7], 0, float("inf"))
        delta = number(row[13], 0, 100)
        cpgs, combined_methyl, combined_unmethyl = map(int, row[4:7])
        asm_cpgs, hap1_methyl, hap1_unmethyl, hap2_methyl, hap2_unmethyl = map(int, row[14:19])
        if min(cpgs, combined_methyl, combined_unmethyl, asm_cpgs,
               hap1_methyl, hap1_unmethyl, hap2_methyl, hap2_unmethyl) < 0:
            raise ValueError("Negative CpG or read count")
        combined_reads = combined_methyl + combined_unmethyl
        hap1_reads = hap1_methyl + hap1_unmethyl
        hap2_reads = hap2_methyl + hap2_unmethyl
        if methyl is not None and not (cpgs and combined_reads):
            raise ValueError("Combined estimate lacks CpG or read support")
        if delta is not None and not (asm_cpgs and hap1_reads and hap2_reads):
            raise ValueError("ASM estimate lacks matched CpG or haplotype read support")
    except ValueError as error:
        raise ValueError(f"Invalid weighted values for {row[0]} at {row[1]}: {error}") from error
    methyl = None if methyl is None else methyl / 100
    delta = None if delta is None else delta / 100
    summary_metrics = (methyl, coverage, cpgs, delta, methyl is None and delta is None)
    return summary_metrics, asm_cpgs, hap1_reads, hap2_reads


def quantile(values, fraction):
    if not values:
        return None
    position = fraction * (len(values) - 1)
    lower = int(position)
    upper = min(lower + 1, len(values) - 1)
    return values[lower] + (position - lower) * (values[upper] - values[lower])


def field(value):
    return "NA" if value is None else value


def summarize(group):
    methyl, coverage, cpgs, delta, no_data = zip(*group)
    valid_methyl = sorted(value for value in methyl if value is not None)
    valid_coverage = sorted(value for value in coverage if value is not None)
    valid_cpgs = sorted(count for count in cpgs if count > 0)
    valid_deltas = [abs(value) for value in delta if value is not None]
    mean = fmean(valid_methyl) if valid_methyl else None
    sd = stdev(valid_methyl) if len(valid_methyl) > 1 else None
    cv = sd / mean if sd is not None and mean else None
    n_na = len(group) - len(valid_methyl)
    iqr = quantile(valid_methyl, .75) - quantile(valid_methyl, .25) if valid_methyl else None
    return (
        len(group), len(valid_methyl), sum(no_data), n_na, n_na / len(group),
        len(valid_coverage), fmean(valid_coverage) if valid_coverage else None,
        quantile(valid_coverage, .50), quantile(valid_coverage, .10), quantile(valid_cpgs, .50),
        mean, quantile(valid_methyl, .50), sd, iqr, cv,
        len(valid_deltas), fmean(valid_deltas) if valid_deltas else None,
    )


def gather(regions, shards, prefix, use_weighted_profile=False):
    header = WEIGHTED_PROFILE_HEADER if use_weighted_profile else PROFILE_HEADER
    suffixes = (".profile.bed.gz", ".asm_profile.bed.gz", ".region_summary.tsv.gz")
    samples = tuple(sample for shard in shards for sample in shard.samples)
    print(f"Gathering {len(shards)} batches for {len(samples)} samples", flush=True)
    count = 0
    with TemporaryDirectory(prefix="profile-gather-", dir=Path(prefix).parent) as directory:
        scratch = Path(directory)
        shards = consolidate(regions, shards, scratch, header)
        outputs = [scratch / f"gathered{suffix}" for suffix in suffixes]
        with ExitStack() as stack:
            bed, asm, summary = [
                writer(stack.enter_context(gzip.open(path, "wt", encoding="utf-8",
                                                    newline="", compresslevel=1)))
                for path in outputs
            ]
            bed_header = ("#chr", "start", "end", "phenotype_id", *samples)
            bed.writerow(bed_header)
            asm.writerow(bed_header)
            summary_fields = WEIGHTED_SUMMARY_FIELDS if use_weighted_profile else ()
            summary.writerow((*SUMMARY_HEADER, *summary_fields))
            for (chrom, start, end, region_id, fitted), rows in stream_regions(regions, shards, header):
                extra = ()
                if use_weighted_profile:
                    group, *support = zip(*(weighted_metrics(row) for row in rows))
                    extra = tuple(quantile(sorted(value for value in values if value > 0), .50)
                                  for values in support)
                else:
                    group = [metrics(row) for row in rows]
                region = (chrom, start, end, region_id)
                bed.writerow((*region, *(field(row[0]) for row in group)))
                asm.writerow((*region, *(abs(row[3]) if row[3] is not None else "NA" for row in group)))
                label = "Methylated" if fitted >= .8 else "Unmethylated" if fitted <= .2 else "Intermediate"
                summary.writerow((region_id, chrom, start, end, end - start, label,
                                  *map(field, summarize(group)), fitted, *map(field, extra)))
                count += 1
                if count % 10000 == 0:
                    print(f"Gathered {count} fitted regions", flush=True)
        for path, suffix in zip(outputs, suffixes):
            path.replace(prefix + suffix)
    print(f"Wrote profiles and summaries for {count} fitted regions", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Gather per-sample MethBat profiles by fitted region")
    parser.add_argument("--regions-list", required=True)
    parser.add_argument("--profiles-list", required=True)
    parser.add_argument("--samples-list", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--use-weighted-profile", action="store_true")
    args = parser.parse_args()
    regions, = read_paths(args.regions_list)
    shards = read_shards(args.profiles_list, args.samples_list)
    gather(regions, shards, args.prefix, args.use_weighted_profile)


if __name__ == "__main__":
    main()
PYTHON_GATHER
        printf 'stage=%s completion_time=%s dimensions=complete outputs=%s prefix=%s\n' \
            "$stage" "$(date -u +%FT%TZ)" "$output_suffixes" "$run_prefix"
    >>>

    output {
        File profile_bed = prefix + ".profile.bed.gz"
        File asm_profile_bed = prefix + ".asm_profile.bed.gz"
        File region_summary = prefix + ".region_summary.tsv.gz"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "8 GiB"
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: preemptible_tries
    }
}
