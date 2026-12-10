version 1.0

workflow MethBat_profile_chromosome {
    meta {
        description: "Profile fitted MethBat segments on one chromosome with equal CpG weights and calculate donor moments for cohort filtering."
    }

    input {
        File manifest_file
        File combined_methyl_bedgraph
        File segmentation_cpg_mask
        String chromosome
        String prefix
        String? unversioned_bedgraph_score_units
        Int samples_per_batch = 250
        Int min_shared_cpg_coverage_percent = 80
        Int min_combined_depth = 4
        Int min_haplotype_depth = 4

        String? gcs_billing_project
        Boolean allow_full_file_fallback = false
        Int profile_threads = 4
        Int profile_mem_gb = 16
        Int profile_disk_gb = 50
        Int gather_disk_gb = 150
        Int preemptible_tries = 3
        String docker_image = "us.gcr.io/broad-dsp-lrma/hangsuunc/methylationanalysis:v2"
        String weighted_profile_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
    }

    parameter_meta {
        manifest_file: "Sample manifest used for joint segmentation. Use identical file contents for all chromosomes in the cohort."
        combined_methyl_bedgraph: "Fitted combined methylation bedGraph from joint segmentation. Supply the chromosome file or a merged file. Gzip files are accepted. Scores must be fractions from 0 to 1."
        segmentation_cpg_mask: "Final segmentation CpG mask for the selected chromosome."
        chromosome: "Chromosome name as it appears in the bedGraph and CpG mask."
        prefix: "Output prefix for this chromosome. Include the chromosome name to distinguish outputs in Terra."
        unversioned_bedgraph_score_units: "Set to fraction for an older bedGraph with scores from zero to one and no score-unit or MethBat version metadata."
        gcs_billing_project: "Billing project for indexed reads from Requester Pays buckets."
        weighted_profile_image: "Runtime with methbat_weighted_profile version 3 or later."
    }

    # Use the same fixed minimum for estimation and profile metadata.
    Int min_profile_cpgs = 1

    call PrepareProfileInputs {
        input:
            manifest_file = manifest_file,
            combined_methyl_bedgraph = combined_methyl_bedgraph,
            unversioned_bedgraph_score_units = unversioned_bedgraph_score_units,
            chromosome = chromosome,
            samples_per_batch = samples_per_batch,
            segmentation_cpg_mask = segmentation_cpg_mask,
            min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
            docker_image = docker_image
    }

    scatter (sample_batch in PrepareProfileInputs.sample_batches) {
        call ProfileSegmentBatch {
            input:
                regions = PrepareProfileInputs.regions,
                sample_batch = sample_batch,
                shared_cpg_mask = PrepareProfileInputs.shared_mask,
                shared_cpg_counts = PrepareProfileInputs.shared_counts,
                min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
                gcs_billing_project = gcs_billing_project,
                allow_full_file_fallback = allow_full_file_fallback,
                threads = profile_threads,
                mem_gb = profile_mem_gb,
                disk_gb = profile_disk_gb,
                preemptible_tries = preemptible_tries,
                docker_image = weighted_profile_image,
                min_combined_depth = min_combined_depth,
                min_haplotype_depth = min_haplotype_depth,
                min_profile_cpgs = min_profile_cpgs
        }
    }

    call GatherSegmentProfiles {
        input:
            regions = PrepareProfileInputs.regions,
            sample_batches = PrepareProfileInputs.sample_batches,
            profiles = ProfileSegmentBatch.profile_table,
            shared_cpg_counts = PrepareProfileInputs.shared_counts,
            prefix = prefix,
            disk_gb = gather_disk_gb,
            preemptible_tries = preemptible_tries,
            docker_image = docker_image
    }

    call WriteProfileMetadata {
        input:
            manifest_file = manifest_file,
            chromosome = chromosome,
            donor_count = PrepareProfileInputs.donor_count,
            min_combined_depth = min_combined_depth,
            min_haplotype_depth = min_haplotype_depth,
            min_profile_cpgs = min_profile_cpgs,
            min_shared_cpg_coverage_percent = min_shared_cpg_coverage_percent,
            weighted_profile_image = weighted_profile_image,
            docker_image = docker_image
    }

    output {
        String profiled_chromosome = chromosome
        Int donor_count = PrepareProfileInputs.donor_count
        File profile_bed = GatherSegmentProfiles.profile_bed
        File asm_profile_bed = GatherSegmentProfiles.asm_profile_bed
        File region_summary = GatherSegmentProfiles.region_summary
        File variability_moments = GatherSegmentProfiles.variability_moments
        File profile_metadata = WriteProfileMetadata.profile_metadata
    }
}

task WriteProfileMetadata {
    input {
        File manifest_file
        String chromosome
        Int donor_count
        Int min_combined_depth
        Int min_haplotype_depth
        Int min_profile_cpgs
        Int min_shared_cpg_coverage_percent
        String weighted_profile_image
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=write_profile_metadata
        printf 'stage=%s start_time=%s dimensions=donors:%s outputs=profile_metadata.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
        python3 - \
            --manifest-list '~{write_lines([manifest_file])}' \
            --chromosome-list '~{write_lines([chromosome])}' \
            --image-list '~{write_lines([weighted_profile_image])}' \
            --donor-count "~{donor_count}" \
            --min-combined-depth "~{min_combined_depth}" \
            --min-haplotype-depth "~{min_haplotype_depth}" \
            --min-profile-cpgs "~{min_profile_cpgs}" \
            --min-shared-cpg-coverage-percent "~{min_shared_cpg_coverage_percent}" <<'PYTHON_METADATA'
import argparse
import csv
import hashlib
from pathlib import Path


def read_value(path):
    if path.startswith("gs://"):
        raise ValueError(f"localization error: cannot read {path}")
    values = Path(path).read_text(encoding="utf-8").splitlines()
    if len(values) != 1 or not values[0] or "\t" in values[0]:
        raise ValueError(f"{path}: expected one nonempty value without tabs")
    return values[0]


parser = argparse.ArgumentParser()
parser.add_argument("--manifest-list", required=True)
parser.add_argument("--chromosome-list", required=True)
parser.add_argument("--image-list", required=True)
parser.add_argument("--donor-count", required=True, type=int)
parser.add_argument("--min-combined-depth", required=True, type=int)
parser.add_argument("--min-haplotype-depth", required=True, type=int)
parser.add_argument("--min-profile-cpgs", required=True, type=int)
parser.add_argument("--min-shared-cpg-coverage-percent", required=True, type=int)
args = parser.parse_args()

try:
    manifest = read_value(args.manifest_list)
    if manifest.startswith("gs://") or not Path(manifest).is_file():
        raise ValueError(f"localization error: cannot read donor manifest {manifest}")
    digest = hashlib.sha256()
    with Path(manifest).open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    header = (
        "chromosome", "manifest_sha256", "donor_count", "min_combined_depth",
        "min_haplotype_depth", "min_profile_cpgs", "min_shared_cpg_coverage_percent",
        "weighted_profile_image", "moments_scale",
    )
    row = (
        read_value(args.chromosome_list), digest.hexdigest(), args.donor_count,
        args.min_combined_depth, args.min_haplotype_depth, args.min_profile_cpgs,
        args.min_shared_cpg_coverage_percent, read_value(args.image_list), "signed_log2_odds",
    )
    with Path("profile_metadata.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerow(row)
except (OSError, ValueError) as error:
    parser.exit(1, f"ERROR {error}\n")
PYTHON_METADATA
        printf 'stage=%s completion_time=%s dimensions=donors:%s outputs=profile_metadata.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
    >>>

    output {
        File profile_metadata = "profile_metadata.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 SSD"
    }
}

task PrepareProfileInputs {
    input {
        File manifest_file
        File combined_methyl_bedgraph
        String? unversioned_bedgraph_score_units
        String chromosome
        Int samples_per_batch
        String docker_image
        File segmentation_cpg_mask
        Int min_shared_cpg_coverage_percent = 80
    }

    command <<<
        set -euo pipefail
        stage=prepare_profile_inputs
        printf 'stage=%s start_time=%s dimensions=samples_per_batch:%s outputs=donor-count.txt,regions-00000.tsv,samples-*.tsv,shared-mask-00000.bed.gz,shared-counts-00000.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{samples_per_batch}"
        score_args=()
        if ~{true="true" false="false" defined(unversioned_bedgraph_score_units)}; then
            IFS= read -r score_units < '~{write_lines(select_all([unversioned_bedgraph_score_units]))}'
            score_args+=(--unversioned-bedgraph-score-units "$score_units")
        fi
        python3 - \
            --bedgraph-list '~{write_lines([combined_methyl_bedgraph])}' \
            --manifest-list '~{write_lines([manifest_file])}' \
            --chromosome-list '~{write_lines([chromosome])}' \
            --segmentation-cpg-mask-list '~{write_lines([segmentation_cpg_mask])}' \
            --samples-per-batch "~{samples_per_batch}" \
            --min-shared-cpg-coverage-percent "~{min_shared_cpg_coverage_percent}" \
            "${score_args[@]}" <<'PYTHON_PREPARE'
import argparse
import gzip
import os
from pathlib import Path
import re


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


def read_entry(list_path, label):
    with open_local(list_path) as handle:
        entries = handle.read().splitlines()
    if len(entries) != 1 or not entries[0]:
        raise ValueError(f"{list_path}: expected exactly one nonempty {label}")
    return entries[0]


def read_input_path(list_path):
    path = read_entry(list_path, "localized filename")
    if path.startswith("gs://") or not Path(path).is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {path}")
    return path


def score_metadata(line):
    fields = re.split(r"\s*[:=]\s*|\s+", line.lstrip("#").strip(), maxsplit=1)
    return fields[0], fields[1] if len(fields) == 2 else ""


def require_fractional_bedgraph(header, path, unversioned_units):
    units = set()
    for line in header:
        key, value = score_metadata(line)
        if key == "score_units":
            if value not in {"fraction", "percent"}:
                raise ValueError(f"{path}: expected score_units=fraction or score_units=percent")
            units.add(value)
        elif key == "methbat_version":
            version = re.fullmatch(r"(?:methbat\s+)?v?(\d+)\.(\d+)\.\d+(?:[-+][\w.+-]+)?", value)
            if version and version[1] == "1":
                units.add("percent")
            elif version and version.groups() == ("0", "17"):
                units.add("fraction")
            else:
                raise ValueError(f"{path}: unsupported MethBat version for bedGraph score units: {value!r}")
    if len(units) > 1:
        raise ValueError(f"{path}: conflicting bedGraph score units in metadata")
    if not units and unversioned_units is None:
        raise ValueError(f"{path}: missing bedGraph score units, set unversioned_bedgraph_score_units to fraction")
    if units == {"percent"}:
        raise ValueError(f"{path}: expected fractional bedGraph scores, found percent")


def read_regions(handle, path, unversioned_units):
    previous_end = {}
    header = []
    for line_number, line in enumerate(handle, 1):
        if not line.strip():
            continue
        if line.startswith("#"):
            if not previous_end:
                header.append(line)
            elif score_metadata(line)[0] in {"score_units", "methbat_version"}:
                raise ValueError(f"{path}:{line_number}: bedGraph score metadata after data rows")
            continue
        if not previous_end:
            require_fractional_bedgraph(header, path, unversioned_units)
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


def write_regions(path, chromosome, unversioned_units):
    count = 0
    with open_local(path) as handle, open("regions-00000.tsv", "w", encoding="utf-8") as output:
        output.write(REGION_HEADER)
        for chrom, start, end, methylation in read_regions(handle, path, unversioned_units):
            if chrom != chromosome:
                continue
            region_id = f"{chrom}:{start}-{end}"
            output.write(f"{chrom}\t{start}\t{end}\t{region_id}\t{methylation}\n")
            count += 1
    if not count:
        raise ValueError(f"{path}: no fitted intervals for {chromosome}")
    print(f"Prepared {count:,} fitted intervals on {chromosome}", flush=True)


def prepare_mask(path, chromosome, donor_count):
    expected_metadata = {"min_sample_percent": 90, "donor_count": donor_count}
    seen_metadata = set()
    previous = {}
    marker = None
    count = 0
    with open_local(path) as handle, gzip.open(
        "shared-mask-00000.bed.gz", "wt", encoding="utf-8", compresslevel=1,
    ) as output:
        output.write(f"#chromosome={chromosome}\n#chrom\tstart\tend\n")
        for line_number, line in enumerate(handle, 1):
            row = line.rstrip("\r\n")
            where = f"{path}:{line_number}"
            if row.startswith("#"):
                key, separator, value = row[1:].partition("=")
                if separator and key in expected_metadata:
                    if value != str(expected_metadata[key]):
                        raise ValueError(f"{where}: {key} is {value}, expected {expected_metadata[key]}")
                    seen_metadata.add(key)
                if key == "chromosome" and separator:
                    if marker is not None or previous:
                        raise ValueError(f"{where}: expected one chromosome marker before the BED rows")
                    if not value or any(char.isspace() for char in value):
                        raise ValueError(f"{where}: invalid mask chromosome {value!r}")
                    marker = value
                continue
            if not row:
                continue
            fields = row.split("\t", 3)
            try:
                chrom = fields[0]
                start, end = int(fields[1]), int(fields[2])
            except (IndexError, ValueError) as error:
                raise ValueError(f"{where}: expected BED chromosome, start and end") from error
            if not chrom or any(char.isspace() for char in chrom):
                raise ValueError(f"{where}: invalid mask chromosome {chrom!r}")
            if marker is not None and marker != chrom:
                raise ValueError(f"{where}: BED chromosome {chrom} differs from mask marker {marker}")
            if start <= previous.get(chrom, -1) or end != start + 1:
                raise ValueError(f"{where}: CpG mask sites must be sorted, unique, and one base long")
            previous[chrom] = start
            if chrom == chromosome:
                output.write(f"{chrom}\t{start}\t{end}\n")
                count += 1
    if marker is None and not previous:
        raise ValueError(f"{path}: an empty CpG mask requires a #chromosome= marker")
    missing_metadata = expected_metadata.keys() - seen_metadata
    if missing_metadata:
        raise ValueError(f"{path}: missing segmentation mask metadata: {', '.join(sorted(missing_metadata))}")
    if marker != chromosome and chromosome not in previous:
        raise ValueError(f"segmentation_cpg_mask missing a mask for {chromosome}")
    print(f"Prepared {count:,} CpG sites on {chromosome} from {path}", flush=True)


def write_shared_counts():
    with gzip.open("shared-mask-00000.bed.gz", "rt", encoding="utf-8") as mask, \
            open("regions-00000.tsv", encoding="utf-8") as regions, \
            open("shared-counts-00000.tsv", "w", encoding="utf-8") as output:
        sites = (int(row.split("\t")[1]) for row in mask if not row.startswith("#"))
        position = next(sites, None)
        next(regions)  # Header
        output.write("region_id\tn_shared_cpgs\n")
        for row in regions:
            _, start, end, region, _ = row.rstrip("\n").split("\t")
            start, end = int(start), int(end)
            count = 0
            while position is not None and position < end:
                count += start <= position
                position = next(sites, None)
            output.write(f"{region}\t{count}\n")


def read_samples(handle, path):
    identifiers = set()
    prefix_identifiers = {}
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
        identifier, prefix = fields[:2]
        if identifier in identifiers:
            raise ValueError(f"{path}:{line_number}: duplicate identifier {identifier!r}")
        if prefix in prefix_identifiers:
            raise ValueError(
                f"{path}:{line_number}: duplicate BED prefix {prefix!r} "
                f"for identifiers {prefix_identifiers[prefix]!r} and {identifier!r}"
            )
        identifiers.add(identifier)
        prefix_identifiers[prefix] = identifier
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
    return n_samples


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bedgraph-list", required=True)
    parser.add_argument("--unversioned-bedgraph-score-units", choices=("fraction",))
    parser.add_argument("--manifest-list", required=True)
    parser.add_argument("--chromosome-list", required=True)
    parser.add_argument("--segmentation-cpg-mask-list", required=True)
    parser.add_argument("--samples-per-batch", required=True, type=int)
    parser.add_argument("--min-shared-cpg-coverage-percent", required=True, type=int)
    args = parser.parse_args()
    try:
        if args.samples_per_batch < 1:
            raise ValueError("--samples-per-batch must be positive")
        if not 1 <= args.min_shared_cpg_coverage_percent <= 100:
            raise ValueError("min_shared_cpg_coverage_percent must be between 1 and 100")
        chromosome = read_entry(args.chromosome_list, "chromosome")
        if any(char.isspace() for char in chromosome):
            raise ValueError("--chromosome-list must contain a nonempty chromosome name without whitespace")
        manifest = read_input_path(args.manifest_list)
        bedgraph = read_input_path(args.bedgraph_list)
        mask = read_input_path(args.segmentation_cpg_mask_list)
        n_samples = split_sample_batches(manifest, args.samples_per_batch)
        write_regions(bedgraph, chromosome, args.unversioned_bedgraph_score_units)
        prepare_mask(mask, chromosome, n_samples)
        write_shared_counts()
        Path("donor-count.txt").write_text(f"{n_samples}\n", encoding="utf-8")
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR {error}\n")


if __name__ == "__main__":
    main()
PYTHON_PREPARE
        printf 'stage=%s completion_time=%s dimensions=complete outputs=donor-count.txt,regions-00000.tsv,samples-*.tsv,shared-mask-00000.bed.gz,shared-counts-00000.tsv\n' \
            "$stage" "$(date -u +%FT%TZ)"
    >>>

    output {
        File regions = "regions-00000.tsv"
        Array[File] sample_batches = glob("samples-*.tsv")
        Int donor_count = read_int("donor-count.txt")
        File shared_mask = "shared-mask-00000.bed.gz"
        File shared_counts = "shared-counts-00000.tsv"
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
        File shared_cpg_mask
        File shared_cpg_counts
        Int min_shared_cpg_coverage_percent = 80
        String? gcs_billing_project
        Boolean allow_full_file_fallback
        Int threads
        Int mem_gb
        Int disk_gb
        Int preemptible_tries
        String docker_image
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
            --min-shared-cpg-coverage-percent "~{min_shared_cpg_coverage_percent}" \
            --min-haplotype-depth "~{min_haplotype_depth}" \
            --min-profile-cpgs "~{min_profile_cpgs}" \
            --shared-mask-list '~{write_lines([shared_cpg_mask])}' \
            --shared-counts-list '~{write_lines([shared_cpg_counts])}' \
            ~{true="--allow-full-file-fallback" false="" allow_full_file_fallback} <<'PYTHON_BATCH'
"""Quantify one chromosome's fitted segments for a batch of samples."""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from threading import Lock
import time
import urllib.request

WEIGHTED_FIELDS = (
    "sample_id", "region_id", "combined_weighted_raw_pp",
    "n_combined_cpgs", "combined_methylated_reads", "combined_unmethylated_reads",
    "combined_median_depth", "hap1_weighted_raw_pp",
    "hap2_weighted_raw_pp", "asm_delta_pp", "asm_abs_delta_pp",
    "n_asm_cpgs", "hap1_methylated_reads", "hap1_unmethylated_reads",
    "hap2_methylated_reads", "hap2_unmethylated_reads", "asm_fishers_pvalue",
    "hap1_mean_depth_at_matched_cpgs", "hap2_mean_depth_at_matched_cpgs",
)
SHARED_FIELDS = WEIGHTED_FIELDS + ("combined_equal_raw_pp", "n_shared_cpgs")
REGION_FIELDS = ("chrom", "start", "end", "region_id", "fitted_combined_methyl")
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


def read_mask(path, chrom):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        if handle.readline().rstrip("\n") != f"#chromosome={chrom}":
            raise ValueError(f"{path}: expected a prepared CpG mask for {chrom}")
        return {int(row.split("\t")[1]) for row in handle if not row.startswith("#")}


def read_regions(source):
    region_ids = []
    chrom = None
    previous_end = 0
    with open(source, newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not set(REGION_FIELDS).issubset(rows.fieldnames or ()):
            raise ValueError(f"Missing profile region columns in {source}")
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


def contig_aliases(chrom):
    base = chrom[3:] if chrom.startswith("chr") else chrom
    if base in ("M", "MT"):
        return {"M", "MT", "chrM", "chrMT"} - {chrom}
    return {base, f"chr{base}"} - {chrom, ""}


def fail_contig_mismatch(source, chrom, alternate):
    raise ValueError(
        f"Expected contig {chrom} in {source}; found alternative contig {alternate}. "
        "Use one contig naming convention."
    )


def copy_chromosome_rows(rows, pipe, chrom, keep_positions, *, check_aliases=False):
    chromosome = chrom.encode()
    aliases = {alias.encode() for alias in contig_aliases(chrom)} if check_aliases else set()
    found = False
    alternate = None
    for row in rows:
        if row.startswith(b"#"):
            pipe.write(row)
        else:
            fields = row.split(b"\t", 2)
            if fields[0] == chromosome:
                found = True
                if int(fields[1]) in keep_positions:
                    pipe.write(row)
            elif fields[0] in aliases:
                alternate = fields[0].decode()
    return found, None if found else alternate


def index_slice(source, chrom, target, env, directory, keep_positions):
    """Return None on fetch failure, or whether the unmasked query returned rows."""
    with target.open("wb") as output, subprocess.Popen(
        ["tabix", "-h", source, chrom], stdout=subprocess.PIPE, env=env, cwd=directory,
    ) as reader:
        with reader.stdout as rows, subprocess.Popen(
            ["bgzip", "-l", "1", "-c"], stdin=subprocess.PIPE, stdout=output,
        ) as writer:
            with writer.stdin as compressed:
                found, _ = copy_chromosome_rows(rows, compressed, chrom, keep_positions)
            compression_status = writer.wait()
        if reader.wait() != 0 or compression_status != 0:
            return None
    return found


def stream_slice(source, chrom, target, billing, keep_positions):
    remote = source.startswith("gs://")
    command = ["gsutil", "-u", billing, "cat", source] if billing else ["gsutil", "cat", source]
    reader = subprocess.Popen(command, stdout=subprocess.PIPE) if remote else None
    try:
        with (reader.stdout if reader is not None else open(source, "rb")) as raw:
            with gzip.GzipFile(fileobj=raw) as rows, target.open("wb") as output:
                with subprocess.Popen(["bgzip", "-l", "1", "-c"], stdin=subprocess.PIPE, stdout=output) as writer:
                    with writer.stdin as pipe:
                        _, alternate = copy_chromosome_rows(rows, pipe, chrom, keep_positions, check_aliases=True)
                    if writer.wait():
                        raise RuntimeError(f"Could not compress the chromosome slice from {source}")
        if reader is not None and reader.wait():
            raise RuntimeError(f"Could not stream {source}")
        if alternate is not None:
            fail_contig_mismatch(source, chrom, alternate)
    finally:
        if reader is not None and reader.poll() is None:
            reader.terminate()
            reader.wait()


def stage_track(source, chrom, target, billing, token_cache, allow_fallback, keep_positions):
    remote = source.startswith("gs://")
    if not remote:
        source = str(Path(source).resolve(strict=True))
    env = os.environ.copy()
    if remote and billing:
        env["GCS_REQUESTER_PAYS_PROJECT"] = billing
    token = None
    with TemporaryDirectory(prefix="tabix-", dir=target.parent) as work:
        staged = Path(work) / target.name
        for attempt in range(3 if remote else 1):
            if remote:
                token = token_cache.get(token)
                if token:
                    env["GCS_OAUTH_TOKEN"] = token
                else:
                    env.pop("GCS_OAUTH_TOKEN", None)
            found = index_slice(source, chrom, staged, env, work, keep_positions)
            if found is False:
                listing = subprocess.run(["tabix", "-l", source], cwd=work, env=env, stdout=subprocess.PIPE, text=True)
                if listing.returncode == 0:
                    contigs = set(listing.stdout.splitlines())
                    alternates = contig_aliases(chrom) & contigs
                    if chrom not in contigs and alternates:
                        fail_contig_mismatch(source, chrom, min(alternates))
                else:
                    found = None
            if found is not None:
                break
            if remote and attempt < 2:
                time.sleep(2 * (attempt + 1))
        else:
            if not allow_fallback:
                raise RuntimeError(f"Indexed read failed for {source}. Check the BED, its index, and access.")
            log(f"WARN streaming the whole file {source} after indexed reads failed")
            stream_slice(source, chrom, staged, billing, keep_positions)
        staged.replace(target)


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
        if tuple(next(rows, [])) != SHARED_FIELDS[1:]:
            raise ValueError(f"Unexpected weighted profile columns for sample {identifier}")
        for row in rows:
            if len(row) != len(SHARED_FIELDS) - 1 or row[0] not in region_ids or row[0] in result:
                raise ValueError(f"Unexpected weighted profile row for sample {identifier}")
            result[row[0]] = row[1:]
    if len(result) != len(region_ids):
        raise ValueError(f"Missing weighted profile rows for sample {identifier}")
    return result


def profile_sample(sample, source_regions, region_ids, chrom, work, billing,
                   token_cache, allow_fallback, kernel_args, keep_positions):
    identifier, source_prefix = sample
    with TemporaryDirectory(prefix="sample-", dir=work) as directory:
        directory = Path(directory)
        pileup = directory / "pileup"
        for kind in ("combined", "hap1", "hap2"):
            track = Path(f"{pileup}.{kind}.bed.gz")
            stage_track(f"{source_prefix}.{kind}.bed.gz", chrom, track, billing, token_cache,
                        allow_fallback, keep_positions)
        return weighted_measurements(
            kernel_args, source_regions, pileup, directory / "profile.tsv", identifier, region_ids,
        )


def write_sorted(unsorted, output, scratch):
    env = dict(os.environ, LC_ALL="C")
    with gzip.open(output, "wt", encoding="utf-8", newline="", compresslevel=1) as handle:
        handle.write("\t".join(SHARED_FIELDS) + "\n")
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
    parser.add_argument("--min-combined-depth", required=True, type=int)
    parser.add_argument("--min-shared-cpg-coverage-percent", required=True, type=int)
    parser.add_argument("--min-haplotype-depth", required=True, type=int)
    parser.add_argument("--min-profile-cpgs", required=True, type=int)
    parser.add_argument("--shared-mask-list", required=True)
    parser.add_argument("--shared-counts-list", required=True)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    if not 1 <= args.min_shared_cpg_coverage_percent <= 100:
        parser.error("min_shared_cpg_coverage_percent must be between 1 and 100")
    if min(args.min_combined_depth, args.min_haplotype_depth, args.min_profile_cpgs) < 1:
        parser.error("Weighted depth and CpG cutoffs must be positive")
    if shutil.which("methbat_weighted_profile") is None:
        parser.error("weighted_profile_image must contain methbat_weighted_profile")
    version = subprocess.run(["methbat_weighted_profile", "--version"], capture_output=True, text=True)
    kernel_version = version.stdout.strip()
    match = re.fullmatch(r"methbat_weighted_profile (\d+)", kernel_version)
    if version.returncode or not match or int(match[1]) < 3:
        parser.error("weighted_profile_image must include methbat_weighted_profile version 3 or later "
                     "for raw methylation and matched-CpG ASM")
    kernel_args = [
        "--min-combined-depth", str(args.min_combined_depth),
        "--min-haplotype-depth", str(args.min_haplotype_depth),
        "--min-cpgs", str(args.min_profile_cpgs),
        "--shared-cpg-counts", localized_input_path(args.shared_counts_list),
        "--min-covered-cpg-percent", str(args.min_shared_cpg_coverage_percent),
    ]

    samples = read_samples(localized_input_path(args.samples_list))
    regions_path = localized_input_path(args.regions_list)
    mask = localized_input_path(args.shared_mask_list)
    billing = file_list_value(args.billing_project_list, allow_empty=True)
    with TemporaryDirectory(prefix="profile-batch-", dir=".") as directory:
        work = Path(directory).resolve()
        chrom, region_order = read_regions(regions_path)
        keep_positions = read_mask(mask, chrom)
        region_ids = set(region_order)
        token_cache = GcsToken()
        workers = min(len(samples), args.threads)
        log(f"Profiling {len(samples)} samples at {len(region_order)} fitted intervals on {chrom} "
            f"with {workers} workers using equal CpG weights for combined methylation and matched CpGs for ASM")
        log(f"Keeping {len(keep_positions):,} shared CpG sites on {chrom} on the combined and haplotype tracks. "
            f"Combined methylation requires coverage of {args.min_shared_cpg_coverage_percent}% of these sites per donor and region.")
        log(f"Using {kernel_version} with raw methylation estimates. "
            f"Depth cutoffs: combined={args.min_combined_depth}, each haplotype="
            f"{args.min_haplotype_depth}, minimum qualifying CpGs={args.min_profile_cpgs}")

        def quantify(sample):
            return profile_sample(sample, regions_path, region_ids, chrom, work, billing, token_cache,
                                  args.allow_full_file_fallback, kernel_args, keep_positions)

        unsorted = work / "profile.unsorted.tsv"
        with unsorted.open("w", newline="") as handle, ThreadPoolExecutor(max_workers=workers) as pool:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for start in range(0, len(samples), workers):
                batch = samples[start:start + workers]
                for (identifier, _), results in zip(batch, pool.map(quantify, batch)):
                    for index, region_id in enumerate(region_order):
                        writer.writerow((index, identifier, region_id, *results[region_id]))
                processed = min(start + workers, len(samples))
                if processed == len(samples) or processed // 50 > start // 50:
                    log(f"Samples profiled on {chrom}: {processed}/{len(samples)}")
        write_sorted(unsorted, args.output, work)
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
        File shared_cpg_counts
        String prefix
        Int disk_gb
        Int preemptible_tries
        String docker_image
    }

    command <<<
        set -euo pipefail
        IFS= read -r run_prefix < '~{write_lines([prefix])}'
        stage=gather_segment_profiles
        output_suffixes=profile.bed.gz,asm_profile.bed.gz,region_summary.tsv.gz,variability_moments.tsv
        printf 'stage=%s start_time=%s dimensions=batches:%s outputs=%s prefix=%s\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(profiles)}" "$output_suffixes" "$run_prefix"
        python3 - \
            --regions-list '~{write_lines([regions])}' \
            --profiles-list '~{write_lines(profiles)}' \
            --samples-list '~{write_lines(sample_batches)}' \
            --prefix "${run_prefix}" \
            --shared-counts-list '~{write_lines([shared_cpg_counts])}' <<'PYTHON_GATHER'
import argparse
import csv
from contextlib import ExitStack
from dataclasses import dataclass
import gzip
from math import fsum, isfinite, log2
import os
from pathlib import Path
import resource
from statistics import fmean, stdev
from tempfile import TemporaryDirectory


WEIGHTED_PROFILE_HEADER = (
    "sample_id", "region_id", "combined_weighted_raw_pp",
    "n_combined_cpgs", "combined_methylated_reads", "combined_unmethylated_reads",
    "combined_median_depth", "hap1_weighted_raw_pp", "hap2_weighted_raw_pp",
    "asm_delta_pp", "asm_abs_delta_pp", "n_asm_cpgs",
    "hap1_methylated_reads", "hap1_unmethylated_reads", "hap2_methylated_reads",
    "hap2_unmethylated_reads", "asm_fishers_pvalue",
    "hap1_mean_depth_at_matched_cpgs", "hap2_mean_depth_at_matched_cpgs",
)
SHARED_PROFILE_HEADER = WEIGHTED_PROFILE_HEADER + ("combined_equal_raw_pp", "n_shared_cpgs")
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
    "median_hap2_total_reads_per_donor", "median_hap1_mean_depth_at_matched_cpgs",
    "median_hap2_mean_depth_at_matched_cpgs",
)
VARIABILITY_FIELDS = (
    "region_id", "chrom", "start", "end", "retained_cpgs", "n_observed",
    "signed_m_mean", "signed_m_variance",
)
VARIABILITY_SUFFIX = ".variability_moments.tsv"
MIN_LOGIT_METHYLATION_FRACTION = 0.005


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


def weighted_metrics(row, shared_count):
    try:
        methyl = number(row[19], 0, 100)
        coverage = number(row[6], 0, float("inf"))
        delta = number(row[10], 0, 100)
        cpgs, combined_methyl, combined_unmethyl = map(int, row[3:6])
        asm_cpgs, hap1_methyl, hap1_unmethyl, hap2_methyl, hap2_unmethyl = map(int, row[11:16])
        if min(cpgs, combined_methyl, combined_unmethyl, asm_cpgs,
               hap1_methyl, hap1_unmethyl, hap2_methyl, hap2_unmethyl) < 0:
            raise ValueError("Negative CpG or read count")
        combined_reads = combined_methyl + combined_unmethyl
        hap1_reads = hap1_methyl + hap1_unmethyl
        hap2_reads = hap2_methyl + hap2_unmethyl
        if methyl is not None and not (cpgs and combined_reads):
            raise ValueError("Combined estimate lacks CpG or read support")
        if int(row[20]) != shared_count or cpgs > shared_count:
            raise ValueError("Shared CpG count does not match the region's mask")
        if delta is not None and not (asm_cpgs and hap1_reads and hap2_reads):
            raise ValueError("ASM estimate lacks matched CpG or haplotype read support")
    except ValueError as error:
        raise ValueError(f"Invalid weighted values for {row[0]} at {row[1]}: {error}") from error
    methyl = None if methyl is None else methyl / 100
    delta = None if delta is None else delta / 100
    summary_metrics = (methyl, coverage, cpgs, delta, methyl is None and delta is None)
    signed_m = None
    if methyl is not None:
        # Use the same finite logit bound for every donor, regardless of read depth.
        clipped = max(MIN_LOGIT_METHYLATION_FRACTION,
                      min(1 - MIN_LOGIT_METHYLATION_FRACTION, methyl))
        signed_m = log2(clipped / (1 - clipped))
    hap1_depth = hap1_reads / asm_cpgs if asm_cpgs else 0
    hap2_depth = hap2_reads / asm_cpgs if asm_cpgs else 0
    return summary_metrics, signed_m, asm_cpgs, hap1_reads, hap2_reads, hap1_depth, hap2_depth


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


def gather(regions, shards, prefix, shared_counts):
    suffixes = (".profile.bed.gz", ".asm_profile.bed.gz", ".region_summary.tsv.gz")
    samples = tuple(sample for shard in shards for sample in shard.samples)
    print(f"Gathering {len(shards)} batches for {len(samples)} samples", flush=True)
    count = 0
    with TemporaryDirectory(prefix="profile-gather-", dir=Path(prefix).parent) as directory:
        scratch = Path(directory)
        shards = consolidate(regions, shards, scratch, SHARED_PROFILE_HEADER)
        outputs = [scratch / f"gathered{suffix}" for suffix in suffixes]
        variability_path = scratch / f"gathered{VARIABILITY_SUFFIX}"
        with ExitStack() as stack:
            bed, asm, summary = [
                writer(stack.enter_context(gzip.open(path, "wt", encoding="utf-8",
                                                    newline="", compresslevel=1)))
                for path in outputs
            ]
            bed_header = ("#chr", "start", "end", "phenotype_id", *samples)
            bed.writerow(bed_header)
            asm.writerow(bed_header)
            counts_handle = stack.enter_context(shared_counts.open(encoding="utf-8", newline=""))
            counts_reader = table(counts_handle, ("region_id", "n_shared_cpgs"))
            summary.writerow((*SUMMARY_HEADER, *WEIGHTED_SUMMARY_FIELDS, "n_shared_cpgs"))
            variability = writer(stack.enter_context(variability_path.open("w", encoding="utf-8", newline="")))
            variability.writerow(VARIABILITY_FIELDS)
            for (chrom, start, end, region_id, fitted), rows in stream_regions(regions, shards, SHARED_PROFILE_HEADER):
                counts_row = next(counts_reader, [])
                if len(counts_row) != 2 or counts_row[0] != region_id or not counts_row[1].isdecimal():
                    raise ValueError(f"{shared_counts}: invalid shared CpG count for {region_id}")
                shared_count = int(counts_row[1])
                group, signed_m_values, *support = zip(*(weighted_metrics(row, shared_count) for row in rows))
                extra = tuple(quantile(sorted(value for value in values if value > 0), .50)
                              for values in support) + (shared_count,)
                region = (chrom, start, end, region_id)
                bed.writerow((*region, *(field(row[0]) for row in group)))
                asm.writerow((*region, *(abs(row[3]) if row[3] is not None else "NA" for row in group)))
                label = "Methylated" if fitted >= .8 else "Unmethylated" if fitted <= .2 else "Intermediate"
                summary.writerow((region_id, chrom, start, end, end - start, label,
                                  *map(field, summarize(group)), fitted, *map(field, extra)))
                observed = [value for value in signed_m_values if value is not None]
                mean = fmean(observed) if observed else None
                var = fsum((value - mean) ** 2 for value in observed) / (len(observed) - 1) if len(observed) > 1 else None
                variability.writerow((region_id, chrom, start, end, shared_count, len(observed), field(mean), field(var)))
                count += 1
                if count % 10000 == 0:
                    print(f"Gathered {count} fitted regions", flush=True)
            if next(counts_reader, None) is not None:
                raise ValueError(f"{shared_counts}: unexpected trailing shared CpG counts")
        for path, suffix in zip(outputs, suffixes):
            path.replace(prefix + suffix)
        variability_path.replace(prefix + VARIABILITY_SUFFIX)
    print(f"Wrote profiles and summaries for {count} fitted regions", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Gather per-sample MethBat profiles by fitted region")
    parser.add_argument("--regions-list", required=True)
    parser.add_argument("--profiles-list", required=True)
    parser.add_argument("--samples-list", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--shared-counts-list", required=True)
    args = parser.parse_args()
    shared_counts, = read_paths(args.shared_counts_list)
    regions, = read_paths(args.regions_list)
    shards = read_shards(args.profiles_list, args.samples_list)
    gather(regions, shards, args.prefix, shared_counts)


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
        File variability_moments = prefix + ".variability_moments.tsv"
    }

    runtime {
        docker: docker_image
        cpu: 1
        memory: "8 GiB"
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: preemptible_tries
    }
}
