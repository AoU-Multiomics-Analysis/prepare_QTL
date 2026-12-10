version 1.0

import "MethBat_jointseg_merge_files.wdl" as aggregation alias RuntimeAttr as MergeRuntimeAttr

workflow MethBatAggregateProfiles {
    input {
        Array[File] profile_beds
        Array[File] region_summaries
        Array[File] variability_moments
        Array[File] profile_metadata
        Array[String] chromosomes
        String prefix
        Int min_donor_call_percent = 95
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
        Boolean legacy_bed_supplied = false
    }

    parameter_meta {
        chromosomes: "Expected chromosome labels in output order. Supply the files in each array in this same order."
        min_donor_call_percent: "Minimum percentage of the profiling cohort with a combined methylation estimate for a retained region."
        docker_image: "MethBat image with scrapper 1.8.0 and the variability fitter with fit-status support."
    }

    call ValidateMethBatProfileMetadata {
        input:
            profile_metadata = profile_metadata,
            chromosomes = chromosomes,
            profile_bed_count = length(profile_beds),
            region_summary_count = length(region_summaries),
            variability_moment_count = length(variability_moments),
            legacy_bed_supplied = legacy_bed_supplied,
            docker_image = docker_image
    }

    call FitMethBatVariability {
        input:
            chromosome_moments = variability_moments,
            chromosome_count = length(ValidateMethBatProfileMetadata.validated_chromosomes),
            donor_count = ValidateMethBatProfileMetadata.donor_count,
            min_donor_call_percent = min_donor_call_percent,
            docker_image = docker_image,
            preemptible_tries = 3
    }

    MergeRuntimeAttr merge_runtime = object { docker: docker_image, preemptible_tries: 3 }

    call aggregation.MergeChromosomeTables as MergeRegionSummaries {
        input:
            files = region_summaries,
            expected_chromosomes = ValidateMethBatProfileMetadata.validated_chromosomes,
            output_name = prefix + ".region_summary.tsv",
            table_type = "summary",
            runtime_attr_override = merge_runtime
    }

    call FilterMethBatCombinedProfiles {
        input:
            profile_beds = profile_beds,
            variability_moments = variability_moments,
            chromosomes = ValidateMethBatProfileMetadata.validated_chromosomes,
            donor_count = ValidateMethBatProfileMetadata.donor_count,
            fit_status = FitMethBatVariability.fit_status,
            retained_bed = FitMethBatVariability.retained_bed,
            prefix = prefix,
            docker_image = docker_image
    }

    output {
        File combined_bed = FilterMethBatCombinedProfiles.combined_bed
        File merged_region_summary = MergeRegionSummaries.merged_gz
        File variability_statistics = FitMethBatVariability.statistics
        String variability_fit_status = FitMethBatVariability.fit_status
        File? variable_regions_bed = FitMethBatVariability.retained_bed
    }
}

task FitMethBatVariability {
    input {
        Array[File] chromosome_moments
        Int chromosome_count
        Int donor_count
        Int min_donor_call_percent = 95
        String docker_image
        Int preemptible_tries
    }

    command <<<
        set -euo pipefail
        stage=fit_methbat_variability
        printf 'stage=%s start_time=%s dimensions=chromosomes:%s,donors:%s outputs=variability.tsv.gz,variability-fit-status.txt optional_outputs=variable_regions.bed.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{chromosome_count}" "~{donor_count}"
        if [[ ~{length(chromosome_moments)} -ne ~{chromosome_count} || ~{chromosome_count} -lt 1 ]]; then
            printf 'ERROR: expected one variability statistics file per chromosome\n' >&2
            exit 1
        fi
        Rscript --vanilla /opt/conda/bin/methbat_filter_variability.R \
            --stats-list '~{write_lines(chromosome_moments)}' \
            --output variability.tsv.gz \
            --fit-status variability-fit-status.txt \
            --retained-bed variable_regions.bed.gz \
            --donor-count "~{donor_count}" \
            --min-donor-call-percent "~{min_donor_call_percent}"
        read -r fit_status < variability-fit-status.txt
        printf 'stage=%s completion_time=%s dimensions=chromosomes:%s fit_status=%s outputs=variability.tsv.gz,variability-fit-status.txt optional_outputs=variable_regions.bed.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{chromosome_count}" "$fit_status"
    >>>

    output {
        File statistics = "variability.tsv.gz"
        String fit_status = read_string("variability-fit-status.txt")
        File? retained_bed = "variable_regions.bed.gz"
    }

    runtime {
        cpu: 1
        memory: "16 GB"
        disks: "local-disk 50 SSD"
        preemptible: preemptible_tries
        docker: docker_image
    }
}

task ValidateMethBatProfileMetadata {
    input {
        Array[File] profile_metadata
        Array[String] chromosomes
        Int profile_bed_count
        Int region_summary_count
        Int variability_moment_count
        Boolean legacy_bed_supplied = false
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=validate_methbat_profile_metadata
        printf 'stage=%s start_time=%s dimensions=chromosomes:%s outputs=donor-count.txt\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(chromosomes)}"
        python3 - \
            --metadata-list '~{write_lines(profile_metadata)}' \
            --chromosomes-list '~{write_lines(chromosomes)}' \
            --profile-bed-count ~{profile_bed_count} \
            --region-summary-count ~{region_summary_count} \
            --variability-moment-count ~{variability_moment_count} \
            ~{true="--legacy-bed-supplied" false="" legacy_bed_supplied} <<'PYTHON'
import argparse
import csv
import os
from pathlib import Path
import re

FIELDS = [
    "chromosome", "manifest_sha256", "donor_count", "min_combined_depth",
    "min_haplotype_depth", "min_profile_cpgs", "min_shared_cpg_coverage_percent",
    "weighted_profile_image",
]


def local_path(value):
    path = Path(value)
    if not value or value.startswith("gs://") or not path.is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {value!r}")
    return path


def read_metadata(filename, chromosome):
    path = local_path(filename)
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        if next(rows, None) != FIELDS:
            raise ValueError(f"{path}: unexpected profile metadata header")
        row = next(rows, [])
        if len(row) != len(FIELDS) or next(rows, None) is not None:
            raise ValueError(f"{path}: expected exactly one complete metadata row")
    if row[0] != chromosome:
        raise ValueError(f"{path}: expected metadata for {chromosome}, found {row[0]!r}")
    if not re.fullmatch(r"[0-9a-f]{64}", row[1]):
        raise ValueError(f"{path}: invalid manifest_sha256")
    if any(not re.fullmatch(r"[1-9][0-9]*", number) for number in row[2:7]):
        raise ValueError(f"{path}: expected positive integers for donor count, depths, CpG minimum and coverage")
    if int(row[6]) > 100:
        raise ValueError(f"{path}: shared CpG coverage must be at most 100 percent")
    if not row[7] or any(char.isspace() for char in row[7]):
        raise ValueError(f"{path}: missing or invalid weighted_profile_image")
    return row[1:]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata-list", required=True)
    parser.add_argument("--chromosomes-list", required=True)
    parser.add_argument("--profile-bed-count", type=int, required=True)
    parser.add_argument("--region-summary-count", type=int, required=True)
    parser.add_argument("--variability-moment-count", type=int, required=True)
    parser.add_argument("--legacy-bed-supplied", action="store_true")
    args = parser.parse_args()
    if args.legacy_bed_supplied:
        raise ValueError("Choose either an existing methylation BED or MethBat chromosome profile inputs")
    chromosomes = local_path(args.chromosomes_list).read_text(encoding="utf-8").splitlines()
    if (not chromosomes or len(set(chrom.casefold() for chrom in chromosomes)) != len(chromosomes)
            or any(not re.fullmatch(r"[A-Za-z0-9_.-]+", chrom) for chrom in chromosomes)):
        raise ValueError("Expected a nonempty list of unique chromosome labels")
    metadata_paths = local_path(args.metadata_list).read_text(encoding="utf-8").splitlines()
    if not (len(chromosomes) == len(metadata_paths) == args.profile_bed_count
            == args.region_summary_count == args.variability_moment_count):
        raise ValueError("Expected one profile BED, region summary, variability moments and metadata file per chromosome")
    reference = read_metadata(metadata_paths[0], chromosomes[0])
    for metadata, chromosome in zip(metadata_paths[1:], chromosomes[1:]):
        observed = read_metadata(metadata, chromosome)
        for name, actual, expected in zip(FIELDS[1:], observed, reference):
            if actual != expected:
                raise ValueError(f"{chromosome}: profile metadata mismatch for {name}")
    Path("donor-count.txt").write_text(reference[1] + "\n", encoding="utf-8")
    print(f"Validated profile metadata for {len(chromosomes)} chromosomes and {reference[1]} donors", flush=True)


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=chromosomes:%s,donors:%s outputs=donor-count.txt\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(chromosomes)}" "$(cat donor-count.txt)"
    >>>

    output {
        Int donor_count = read_int("donor-count.txt")
        Array[String] validated_chromosomes = chromosomes
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 HDD"
        docker: docker_image
    }
}

task FilterMethBatCombinedProfiles {
    input {
        Array[File] profile_beds
        Array[File] variability_moments
        Array[String] chromosomes
        Int donor_count
        String fit_status
        File? retained_bed
        String prefix
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=filter_methbat_combined_profiles
        dimensions="chromosomes:~{length(chromosomes)},donors:~{donor_count}"
        printf 'stage=%s start_time=%s dimensions=%s outputs=combined.profile.bed.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "$dimensions"
        python3 - \
            --profile-beds-list '~{write_lines(profile_beds)}' \
            --moments-list '~{write_lines(variability_moments)}' \
            --chromosomes-list '~{write_lines(chromosomes)}' \
            --donor-count ~{donor_count} \
            --fit-status-file '~{write_lines([fit_status])}' \
            --retained-bed-list '~{write_lines(select_all([retained_bed]))}' \
            --prefix-file '~{write_lines([prefix])}' <<'PYTHON'
import argparse
import csv
import gzip
from itertools import zip_longest
import os
from pathlib import Path
from tempfile import TemporaryDirectory

BED_HEADER = ["#chr", "start", "end", "phenotype_id"]
MOMENTS_HEADER = [
    "region_id", "chrom", "start", "end", "retained_cpgs", "n_observed",
    "transformed_mean", "transformed_variance",
]


def local_path(value):
    path = Path(value)
    if not value or value.startswith("gs://") or not path.is_file() or not os.access(path, os.R_OK):
        raise ValueError(f"localization error: cannot read {value!r}")
    return path


def read_list(filename):
    return local_path(filename).read_text(encoding="utf-8").splitlines()


def one_line(filename):
    lines = read_list(filename)
    if len(lines) != 1 or not lines[0]:
        raise ValueError(f"{filename}: expected one nonempty line")
    return lines[0]


def open_table(filename):
    path = local_path(filename)
    with path.open("rb") as handle:
        opener = gzip.open if handle.read(2) == b"\x1f\x8b" else open
    return opener(path, "rt", encoding="utf-8", newline="")


def region(fields, chromosome, where):
    chrom, start, end, region_id = fields
    if chrom != chromosome:
        raise ValueError(f"{where}: expected region on {chromosome}, found {chrom!r}")
    try:
        first, last = int(start), int(end)
    except ValueError as error:
        raise ValueError(f"{where}: invalid interval coordinates") from error
    if first < 0 or last <= first or region_id != f"{chrom}:{first}-{last}":
        raise ValueError(f"{where}: invalid coordinates or region ID {region_id!r}")
    return chrom, first, last, region_id


def read_retained(filename, chromosomes):
    retained = set()
    with open_table(filename) as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        if next(rows, None) != BED_HEADER:
            raise ValueError(f"{filename}: unexpected retained BED header")
        for row in rows:
            where = f"{filename}:{rows.line_num}"
            if len(row) != len(BED_HEADER) or row[0] not in chromosomes:
                raise ValueError(f"{where}: expected a retained interval on a requested chromosome")
            key = region(row, row[0], where)
            if key in retained:
                raise ValueError(f"{where}: duplicate retained region {key[3]}")
            retained.add(key)
    if len(retained) < 2:
        raise ValueError("Variability filtering must retain at least two regions before mQTL preparation")
    return retained


def filter_beds(beds, moments, chromosomes, donor_count, retained, destination):
    writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
    donor_header = None
    retained_count = len(retained)
    for chromosome, bed_file, moments_file in zip(chromosomes, beds, moments):
        with open_table(bed_file) as bed_handle, open_table(moments_file) as moments_handle:
            bed_rows = csv.reader(bed_handle, delimiter="\t", strict=True)
            moments_rows = csv.reader(moments_handle, delimiter="\t", strict=True)
            header = next(bed_rows, [])
            donors = header[4:]
            if (header[:4] != BED_HEADER or len(donors) != donor_count
                    or len(set(header)) != len(header) or any(not donor.strip() for donor in donors)):
                raise ValueError(f"{bed_file}: invalid profile BED header or donor count")
            if donor_header is None:
                donor_header = donors
                writer.writerow(header)
            elif donors != donor_header:
                raise ValueError(f"{bed_file}: profile BED donor headers differ in identity or order")
            if next(moments_rows, None) != MOMENTS_HEADER:
                raise ValueError(f"{moments_file}: unexpected variability moments header")
            previous_end = 0
            chromosome_total = 0
            chromosome_retained = 0
            for bed_row, moments_row in zip_longest(bed_rows, moments_rows):
                if bed_row is None or moments_row is None:
                    raise ValueError(f"{chromosome}: profile BED and variability moments have different row counts")
                if len(bed_row) != len(header) or len(moments_row) != len(MOMENTS_HEADER):
                    raise ValueError(f"{chromosome}: unexpected number of fields in profile BED or variability moments")
                bed_key = region(bed_row[:4], chromosome, f"{bed_file}:{bed_rows.line_num}")
                moments_key = region(moments_row[1:4] + moments_row[:1], chromosome,
                                     f"{moments_file}:{moments_rows.line_num}")
                if bed_key != moments_key:
                    raise ValueError(f"{chromosome}: profile BED region {bed_key[3]} differs from moments region {moments_key[3]}")
                if bed_key[1] < previous_end:
                    raise ValueError(f"{bed_file}:{bed_rows.line_num}: overlapping or out-of-order region {bed_key[3]}")
                previous_end = bed_key[2]
                chromosome_total += 1
                if bed_key in retained:
                    observed = sum(value.upper() not in {"", "NA", "NAN", "."} for value in bed_row[4:])
                    if observed != int(moments_row[5]):
                        raise ValueError(
                            f"{bed_key[3]}: observed donor count in profile BED ({observed}) "
                            f"differs from variability moments ({moments_row[5]})"
                        )
                    writer.writerow(bed_row)
                    retained.remove(bed_key)
                    chromosome_retained += 1
            if not chromosome_total:
                raise ValueError(f"{chromosome}: profile BED and variability moments contain no regions")
        print(f"{chromosome}: retained {chromosome_retained} of {chromosome_total} profiled regions", flush=True)
    if retained:
        missing = min(retained)[3]
        raise ValueError(f"{len(retained)} retained regions are missing from the profile BEDs, including {missing}")
    return retained_count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile-beds-list", required=True)
    parser.add_argument("--moments-list", required=True)
    parser.add_argument("--chromosomes-list", required=True)
    parser.add_argument("--donor-count", type=int, required=True)
    parser.add_argument("--fit-status-file", required=True)
    parser.add_argument("--retained-bed-list", required=True)
    parser.add_argument("--prefix-file", required=True)
    args = parser.parse_args()
    status = one_line(args.fit_status_file)
    if status != "fitted":
        raise ValueError(f"MethBat variability fit status is {status}; mQTL preparation requires a fitted trend")
    retained_file = one_line(args.retained_bed_list)
    prefix = one_line(args.prefix_file)
    if Path(prefix).name != prefix or prefix in {".", ".."}:
        raise ValueError("Output prefix must be a filename without a directory")
    beds = read_list(args.profile_beds_list)
    moments = read_list(args.moments_list)
    chromosomes = read_list(args.chromosomes_list)
    if not len(beds) == len(moments) == len(chromosomes) or not chromosomes:
        raise ValueError("Expected one profile BED and variability moments file per chromosome")
    retained = read_retained(retained_file, set(chromosomes))
    destination = Path(prefix + ".combined.profile.bed.gz")
    with TemporaryDirectory(prefix="filtered-methbat-", dir=".") as scratch:
        partial = Path(scratch) / destination.name
        with gzip.open(partial, "wt", encoding="utf-8", newline="", compresslevel=1) as handle:
            count = filter_beds(beds, moments, chromosomes, args.donor_count, retained, handle)
        partial.replace(destination)
    print(f"Wrote {count} retained regions for {args.donor_count} donors to {destination}", flush=True)


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=%s outputs=combined.profile.bed.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "$dimensions"
    >>>

    output {
        File combined_bed = prefix + ".combined.profile.bed.gz"
    }

    runtime {
        cpu: 1
        memory: "4 GiB"
        disks: "local-disk " + (ceil(size(profile_beds, "GB") * 3 + size(variability_moments, "GB")) + 20) + " SSD"
        docker: docker_image
    }
}
