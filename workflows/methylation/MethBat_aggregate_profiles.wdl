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
        File? sample_list
        Int min_donor_call_percent
        String docker_image = "ghcr.io/aou-multiomics-analysis/prepare_qtl@sha256:b5fc28fb07b1c007505a30194f160f2bedfee4f63966b554de1e296a1844e51f"
    }

    parameter_meta {
        chromosomes: "Expected chromosome labels in output order. Supply the files in each array in this same order."
        sample_list: "Optional TSV with sample IDs in the first column. Omit to use all donors in the profiles."
        min_donor_call_percent: "Minimum percentage of selected donors with a combined methylation estimate for a retained region, from 0 to 100 inclusive."
        docker_image: "Runtime with Python 3, R, scrapper 1.8.0, dplyr, and limma."
    }

    call ValidateMethBatProfileMetadata {
        input:
            profile_metadata = profile_metadata,
            chromosomes = chromosomes,
            profile_bed_count = length(profile_beds),
            region_summary_count = length(region_summaries),
            variability_moment_count = length(variability_moments),
            docker_image = docker_image
    }

    scatter (index in range(length(ValidateMethBatProfileMetadata.validated_chromosomes))) {
        if (ValidateMethBatProfileMetadata.legacy_moments[index]) {
            call RecomputeSignedMethBatMoments {
                input:
                    profile_bed = profile_beds[index],
                    legacy_moments = variability_moments[index],
                    chromosome = chromosomes[index],
                    donor_count = ValidateMethBatProfileMetadata.donor_count,
                    docker_image = docker_image
            }
        }
        File signed_moments = select_first([RecomputeSignedMethBatMoments.moments, variability_moments[index]])
    }

    call FitMethBatVariability {
        input:
            chromosome_moments = signed_moments,
            chromosome_count = length(ValidateMethBatProfileMetadata.validated_chromosomes),
            donor_count = ValidateMethBatProfileMetadata.donor_count,
            min_donor_call_percent = 0,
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
            variability_moments = signed_moments,
            chromosomes = ValidateMethBatProfileMetadata.validated_chromosomes,
            donor_count = ValidateMethBatProfileMetadata.donor_count,
            fit_status = FitMethBatVariability.fit_status,
            retained_bed = FitMethBatVariability.retained_bed,
            fit_statistics = FitMethBatVariability.statistics,
            sample_list = sample_list,
            min_donor_call_percent = min_donor_call_percent,
            prefix = prefix,
            docker_image = docker_image
    }

    output {
        File combined_bed = FilterMethBatCombinedProfiles.combined_bed
        File merged_region_summary = MergeRegionSummaries.merged_gz
        File variability_statistics = FilterMethBatCombinedProfiles.variability_statistics
        String variability_fit_status = FitMethBatVariability.fit_status
        File? variable_regions_bed = FilterMethBatCombinedProfiles.retained_regions_bed
    }
}

task ReadMethBatProfileManifest {
    input {
        File manifest_file
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=read_methbat_profile_manifest
        printf 'stage=%s start_time=%s dimensions=manifest:1 outputs=chromosome.list,profile_bed.list,region_summary.list,variability_moments.list,profile_metadata.list\n' \
            "$stage" "$(date -u +%FT%TZ)"
        python3 - --manifest-list '~{write_lines([manifest_file])}' <<'PYTHON'
import argparse
import csv
from pathlib import Path
import re
from urllib.parse import urlsplit


FILE_COLUMNS = ("profile_bed", "region_summary", "variability_moments", "profile_metadata")
REQUIRED_COLUMNS = ("chromosome", *FILE_COLUMNS)


def local_path(value):
    path = Path(value)
    if not value or value.startswith("gs://") or not path.is_file():
        raise ValueError(f"localization error: cannot read {value!r}")
    return path


def read_manifest(list_path):
    paths = local_path(list_path).read_text(encoding="utf-8").splitlines()
    if len(paths) != 1:
        raise ValueError("Expected one localized MethBat profile manifest")
    columns = {name: [] for name in REQUIRED_COLUMNS}
    seen_chromosomes = set()
    with local_path(paths[0]).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        header = next(rows, [])
        if len(set(header)) != len(header):
            raise ValueError("Duplicate column names in the MethBat profile manifest")
        if any(not name for name in header):
            raise ValueError("Blank column name in the MethBat profile manifest")
        missing = [name for name in REQUIRED_COLUMNS if name not in header]
        if missing:
            raise ValueError(f"MethBat profile manifest is missing columns {', '.join(missing)}")

        for row in rows:
            if not any(field.strip() for field in row):
                continue
            where = f"Manifest line {rows.line_num}"
            if len(row) != len(header):
                raise ValueError(f"{where}: expected {len(header)} fields, found {len(row)}")
            values = dict(zip(header, row))
            chromosome = values["chromosome"].strip()
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", chromosome):
                raise ValueError(f"{where}: missing or invalid chromosome {chromosome!r}")
            name = chromosome.casefold()
            if name in seen_chromosomes:
                raise ValueError(f"{where}: duplicate chromosome {chromosome}")
            seen_chromosomes.add(name)
            columns["chromosome"].append(chromosome)
            for column in FILE_COLUMNS:
                raw = values[column]
                path = raw.strip()
                uri = urlsplit(path) if path.startswith("gs://") else None
                valid_gcs = uri and uri.netloc and uri.path.strip("/") and not uri.query and not uri.fragment
                if any(char in raw for char in "\0\t\r\n") or not (valid_gcs or Path(path).is_absolute()):
                    raise ValueError(f"{where} ({chromosome}): {column} must contain a gs:// URI or absolute path")
                columns[column].append(path)

    if not seen_chromosomes:
        raise ValueError("MethBat profile manifest has no chromosome rows")
    for column in FILE_COLUMNS:
        if len(set(columns[column])) != len(columns[column]):
            raise ValueError(f"{column} contains the same file more than once")
    return columns


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest-list", required=True)
    args = parser.parse_args()
    for name, values in read_manifest(args.manifest_list).items():
        Path(f"{name}.list").write_text("\n".join(values) + "\n", encoding="utf-8")


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON

        printf 'stage=%s completion_time=%s dimensions=chromosomes:%s outputs=chromosome.list,profile_bed.list,region_summary.list,variability_moments.list,profile_metadata.list\n' \
            "$stage" "$(date -u +%FT%TZ)" "$(awk 'END { print NR }' chromosome.list)"
    >>>

    output {
        Array[String] chromosomes = read_lines("chromosome.list")
        Array[String] profile_beds = read_lines("profile_bed.list")
        Array[String] region_summaries = read_lines("region_summary.list")
        Array[String] variability_moments = read_lines("variability_moments.list")
        Array[String] profile_metadata = read_lines("profile_metadata.list")
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 HDD"
        docker: docker_image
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
        # Embed the fitter so the same descriptor supplies the signed-moment schema and the R code.
        Rscript --vanilla - \
            --stats-list '~{write_lines(chromosome_moments)}' \
            --output variability.tsv.gz \
            --fit-status variability-fit-status.txt \
            --retained-bed variable_regions.bed.gz \
            --donor-count "~{donor_count}" \
            --min-donor-call-percent "~{min_donor_call_percent}" <<'METHBAT_SIGNED_VARIABILITY_R'
#!/usr/bin/env Rscript

stats_types <- c(
    region_id = "character", chrom = "character", start = "integer",
    end = "integer", retained_cpgs = "integer", n_observed = "integer",
    signed_m_mean = "numeric", signed_m_variance = "numeric"
)
min_density <- 0.005
# Preserve one natural-log unit of smoothing width on the log2 M-value axis.
min_trend_width <- 1 / log(2)
spread_scale <- 1.4826
cutoff_multiplier <- 3

read_options <- function(args) {
    usage <- paste(
        "Usage: methbat_filter_variability.R --stats-list PATH --output PATH",
        "--retained-bed PATH --donor-count N --min-donor-call-percent P [--fit-status PATH]"
    )
    if (identical(args, "--help")) {
        cat(usage, "\n")
        quit(save = "no")
    }
    required <- c("--stats-list", "--output", "--retained-bed", "--donor-count",
                  "--min-donor-call-percent")
    if (!length(args) || length(args) %% 2L != 0L) {
        stop(usage, call. = FALSE)
    }
    positions <- seq.int(1L, length(args), by = 2L)
    keys <- args[positions]
    values <- args[positions + 1L]
    if (anyDuplicated(keys) || !all(required %in% keys) ||
        !all(keys %in% c(required, "--fit-status")) || any(!nzchar(values))) {
        stop(usage, call. = FALSE)
    }
    setNames(values, keys)
}

integer_option <- function(value, name, lower, upper = .Machine$integer.max) {
    number <- suppressWarnings(as.integer(value))
    if (!grepl("^[0-9]+$", value) || is.na(number) || number < lower || number > upper) {
        stop(name, " must be an integer between ", lower, " and ", upper, call. = FALSE)
    }
    number
}

require_variability_runtime <- function() {
    if (!requireNamespace("scrapper", quietly = TRUE) ||
        !requireNamespace("limma", quietly = TRUE)) {
        stop("scrapper and limma are required for variability fitting", call. = FALSE)
    }
    if (utils::packageVersion("scrapper") != "1.8.0") {
        stop("scrapper 1.8.0 is required for variability fitting", call. = FALSE)
    }
}

require_local_input <- function(path) {
    if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", path)) {
        stop("Input must be localized before use: ", path, call. = FALSE)
    }
    if (!file.exists(path) || dir.exists(path) || file.access(path, 4L) != 0L) {
        stop("Input is not a readable local file: ", path, call. = FALSE)
    }
    normalizePath(path, mustWork = TRUE)
}

read_stats <- function(path) {
    # gzfile reads both gzip-compressed and plain TSVs.
    input <- gzfile(path, "rt")
    on.exit(close(input))
    stats <- tryCatch(
        read.delim(
            input, colClasses = unname(stats_types), check.names = FALSE,
            row.names = NULL, quote = "", comment.char = "", fill = FALSE,
            na.strings = c("", "NA")
        ),
        error = function(error) {
            stop("Cannot read region statistics from ", path, ": ",
                 conditionMessage(error), call. = FALSE)
        }
    )
    if (!identical(names(stats), names(stats_types))) {
        stop("Expected signed log2 M-value region statistics in ", path, call. = FALSE)
    }
    id_columns <- c("region_id", "chrom", "start", "end", "retained_cpgs", "n_observed")
    if (anyNA(stats[id_columns]) ||
        any(!nzchar(stats$region_id) | !nzchar(stats$chrom) |
            stats$start < 0L | stats$end <= stats$start |
            stats$retained_cpgs < 0L | stats$n_observed < 0L) ||
        any(is.infinite(stats$signed_m_mean) | is.infinite(stats$signed_m_variance)) ||
        any(stats$signed_m_variance < 0, na.rm = TRUE)) {
        stop("Invalid region statistics in ", path, call. = FALSE)
    }
    stats
}

score_variability <- function(stats, donor_count, min_donor_call_percent) {
    required_donors <- ceiling(donor_count * as.double(min_donor_call_percent) / 100)
    stats <- stats |>
        dplyr::mutate(
            cpgs_per_kb = 1000 * retained_cpgs / (end - start),
            variability_score = dplyr::if_else(
                n_observed >= 2L & is.finite(signed_m_mean) & is.finite(signed_m_variance),
                signed_m_variance, NA_real_
            ),
            trend = NA_real_,
            cutoff = NA_real_,
            passed = 0L,
            status = dplyr::case_when(
                retained_cpgs / (end - start) <= min_density ~ "below_density",
                n_observed < 2L ~ "insufficient_observations",
                !is.finite(variability_score) ~ "undefined_score",
                .default = "insufficient_trend_data"
            ),
            variability_passed = 0L,
            donor_call_rate_passed = as.integer(n_observed >= required_donors)
        )
    eligible <- stats$status == "insufficient_trend_data"
    means <- stats$signed_m_mean[eligible]
    variances <- stats$variability_score[eligible]

    if (length(means) < 3L || length(unique(means)) < 2L || !any(variances > 0)) {
        message("WARNING: Too few informative regions for the scrapper variability trend")
        return(list(stats = stats, fit_status = "insufficient_trend_data"))
    }

    require_variability_runtime()
    fit <- tryCatch(
        scrapper::fitVarianceTrend(
            means, variances, mean.filter = FALSE,
            transform = TRUE, use.min.width = TRUE, min.width = min_trend_width,
            min.window.count = 200L, num.threads = 1L
        ),
        error = function(error) {
            stop("Cannot fit the scrapper variability trend: ",
                 conditionMessage(error), call. = FALSE)
        }
    )
    fitted_variance <- fit$fitted
    if (length(fitted_variance) != length(means) ||
        any(!is.finite(fitted_variance) | fitted_variance < 0)) {
        stop("The scrapper variability fit returned invalid values", call. = FALSE)
    }
    calibration <- fitted_variance > 0
    if (sum(calibration) < 3L || length(unique(means[calibration])) < 2L) {
        message("WARNING: Too few positive fitted variances to calibrate the scrapper trend")
        return(list(stats = stats, fit_status = "insufficient_calibration_data"))
    }

    # Give sparse parts of the signed M-value mean distribution more weight.
    calibration_means <- means[calibration]
    density <- stats::density(
        calibration_means, from = min(calibration_means), to = max(calibration_means)
    )
    weights <- 1 / stats::approx(density$x, density$y, xout = calibration_means)$y
    ratio_error <- abs(variances[calibration] / fitted_variance[calibration] - 1)
    spread <- spread_scale * limma::weighted.median(ratio_error, weights / mean(weights))
    if (length(spread) != 1L || !is.finite(spread) || spread < 0) {
        stop("The scrapper variability fit returned an invalid residual spread", call. = FALSE)
    }
    indices <- which(eligible)
    cutoff <- fitted_variance * (1 + cutoff_multiplier * spread / sqrt(stats$n_observed[indices]))
    if (any(!is.finite(cutoff))) {
        stop("The scrapper variability fit returned a nonfinite cutoff", call. = FALSE)
    }
    passes_variability <- variances > cutoff
    passes_call_rate <- stats$donor_call_rate_passed[indices] == 1L
    stats$trend[indices] <- fitted_variance
    stats$cutoff[indices] <- cutoff
    stats$variability_passed[indices] <- as.integer(passes_variability)
    stats$passed[indices] <- as.integer(passes_variability & passes_call_rate)
    stats$status[indices] <- dplyr::case_when(
        !passes_variability ~ "below_cutoff",
        !passes_call_rate ~ "below_donor_call_rate",
        .default = "passed"
    )
    list(stats = stats, fit_status = "fitted")
}

output_path <- function(path) {
    if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", path) || dir.exists(path)) {
        stop("Output must be a local file path: ", path, call. = FALSE)
    }
    file.path(normalizePath(dirname(path), mustWork = TRUE), basename(path))
}

write_output <- function(path, write_content, compressed = FALSE) {
    partial <- tempfile(".methbat-variability-", tmpdir = dirname(path))
    on.exit(unlink(partial, expand = FALSE))
    output <- if (compressed) gzfile(partial, "wt") else file(partial, "wt")
    tryCatch(write_content(output), finally = close(output))
    if (!file.rename(partial, path)) {
        stop("Cannot move the completed file to ", path, call. = FALSE)
    }
}

write_table <- function(data, path) {
    write_output(path, \(output) {
        write.table(data, output, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
    }, compressed = endsWith(path, ".gz"))
}

main <- function() {
    cli_args <- commandArgs(trailingOnly = TRUE)
    if (identical(cli_args, "--check-runtime") ||
        identical(cli_args, "--check-fit-status-runtime")) {
        require_variability_runtime()
        return(invisible(NULL))
    }
    args <- read_options(cli_args)
    donor_count <- integer_option(args[["--donor-count"]], "--donor-count", lower = 1L)
    call_percent <- integer_option(args[["--min-donor-call-percent"]],
                                   "--min-donor-call-percent", lower = 0L, upper = 100L)
    stats_list <- require_local_input(args[["--stats-list"]])
    listed_paths <- readLines(stats_list)
    if (!length(listed_paths) || any(!nzchar(listed_paths))) {
        stop("The statistics file list is empty or contains an empty line", call. = FALSE)
    }
    stats_paths <- vapply(listed_paths, require_local_input, character(1L), USE.NAMES = FALSE)
    if (anyDuplicated(stats_paths)) {
        stop("The statistics file list contains a duplicate file", call. = FALSE)
    }
    metrics_path <- output_path(args[["--output"]])
    bed_path <- output_path(args[["--retained-bed"]])
    status_path <- if ("--fit-status" %in% names(args)) {
        output_path(args[["--fit-status"]])
    }
    if (anyDuplicated(c(stats_list, stats_paths, metrics_path, bed_path, status_path))) {
        stop("The input and output files must be distinct", call. = FALSE)
    }

    message("Reading region statistics from ", length(stats_paths), " files")
    stats <- dplyr::bind_rows(lapply(stats_paths, read_stats))
    if (anyDuplicated(stats$region_id)) {
        stop("The region statistics contain a duplicate region ID", call. = FALSE)
    }
    if (any(stats$n_observed > donor_count)) {
        stop("A region's observed donor count exceeds the cohort donor count", call. = FALSE)
    }
    message("Scoring variability across ", nrow(stats), " regions with scrapper",
            "; minimum donor call rate: ", call_percent, "% of ", donor_count)
    scored <- score_variability(stats, donor_count, call_percent)
    write_table(scored$stats, metrics_path)
    if (is.null(status_path) || scored$fit_status == "fitted") {
        retained <- scored$stats |>
            dplyr::filter(passed == 1L) |>
            dplyr::arrange(chrom, start, end, region_id, .locale = "C") |>
            dplyr::select("#chr" = chrom, start, end, phenotype_id = region_id)
        write_table(retained, bed_path)
        message("Retained ", nrow(retained), " of ", nrow(scored$stats), " regions")
    } else if (unlink(bed_path, expand = FALSE) != 0L) {
        stop("Cannot remove the previous retained BED at ", bed_path, call. = FALSE)
    }
    if (!is.null(status_path)) {
        write_output(status_path, \(output) writeLines(scored$fit_status, output))
    }
}

main()
METHBAT_SIGNED_VARIABILITY_R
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
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=validate_methbat_profile_metadata
        printf 'stage=%s start_time=%s dimensions=chromosomes:%s outputs=donor-count.txt,legacy-moments.json\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(chromosomes)}"
        python3 - \
            --metadata-list '~{write_lines(profile_metadata)}' \
            --chromosomes-list '~{write_lines(chromosomes)}' \
            --profile-bed-count ~{profile_bed_count} \
            --region-summary-count ~{region_summary_count} \
            --variability-moment-count ~{variability_moment_count} <<'PYTHON'
import argparse
import csv
import json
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
        header = next(rows, None)
        if header not in (FIELDS, FIELDS + ["moments_scale"]):
            raise ValueError(f"{path}: unexpected profile metadata header")
        row = next(rows, [])
        if len(row) != len(header) or next(rows, None) is not None:
            raise ValueError(f"{path}: expected exactly one complete metadata row")
    is_legacy = header == FIELDS
    if not is_legacy and row[-1] != "signed_log2_odds":
        raise ValueError(f"{path}: unexpected moments_scale {row[-1]!r}")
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
    return row[1:len(FIELDS)], is_legacy


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata-list", required=True)
    parser.add_argument("--chromosomes-list", required=True)
    parser.add_argument("--profile-bed-count", type=int, required=True)
    parser.add_argument("--region-summary-count", type=int, required=True)
    parser.add_argument("--variability-moment-count", type=int, required=True)
    args = parser.parse_args()
    chromosomes = local_path(args.chromosomes_list).read_text(encoding="utf-8").splitlines()
    if (not chromosomes or len(set(chrom.casefold() for chrom in chromosomes)) != len(chromosomes)
            or any(not re.fullmatch(r"[A-Za-z0-9_.-]+", chrom) for chrom in chromosomes)):
        raise ValueError("Expected a nonempty list of unique chromosome labels")
    metadata_paths = local_path(args.metadata_list).read_text(encoding="utf-8").splitlines()
    if not (len(chromosomes) == len(metadata_paths) == args.profile_bed_count
            == args.region_summary_count == args.variability_moment_count):
        raise ValueError("Expected one profile BED, region summary, variability moments and metadata file per chromosome")
    reference, first_is_legacy = read_metadata(metadata_paths[0], chromosomes[0])
    legacy_flags = [first_is_legacy]
    for metadata, chromosome in zip(metadata_paths[1:], chromosomes[1:]):
        observed, is_legacy = read_metadata(metadata, chromosome)
        for name, actual, expected in zip(FIELDS[1:], observed, reference):
            if actual != expected:
                raise ValueError(f"{chromosome}: profile metadata mismatch for {name}")
        legacy_flags.append(is_legacy)
    Path("donor-count.txt").write_text(reference[1] + "\n", encoding="utf-8")
    Path("legacy-moments.json").write_text(json.dumps(legacy_flags) + "\n", encoding="utf-8")
    print(f"Validated metadata for {len(chromosomes)} chromosomes and {reference[1]} donors. "
          f"{sum(legacy_flags)} chromosomes need signed moments recomputed.", flush=True)


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=chromosomes:%s,donors:%s outputs=donor-count.txt,legacy-moments.json\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{length(chromosomes)}" "$(cat donor-count.txt)"
    >>>

    output {
        Int donor_count = read_int("donor-count.txt")
        Array[String] validated_chromosomes = chromosomes
        Array[Boolean] legacy_moments = read_json("legacy-moments.json")
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 10 HDD"
        docker: docker_image
    }
}

task RecomputeSignedMethBatMoments {
    input {
        File profile_bed
        File legacy_moments
        String chromosome
        Int donor_count
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=recompute_signed_methbat_moments
        printf 'stage=%s start_time=%s dimensions=donors:%s outputs=signed-variability-moments.tsv.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
        python3 - \
            --profile-bed-list '~{write_lines([profile_bed])}' \
            --legacy-moments-list '~{write_lines([legacy_moments])}' \
            --chromosome-list '~{write_lines([chromosome])}' \
            --donor-count "~{donor_count}" <<'PYTHON_LEGACY_MOMENTS'
import argparse
import csv
import gzip
from itertools import zip_longest
from math import fsum, isfinite, log2
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory

BED_HEADER = ["#chr", "start", "end", "phenotype_id"]
MOMENT_FIELDS = ["region_id", "chrom", "start", "end", "retained_cpgs", "n_observed"]
LEGACY_HEADER = MOMENT_FIELDS + ["transformed_mean", "transformed_variance"]
SIGNED_HEADER = MOMENT_FIELDS + ["signed_m_mean", "signed_m_variance"]
MIN_LOGIT_METHYLATION_FRACTION = 0.005


def local_path(value):
    path = Path(value)
    if not value or value.startswith("gs://") or not path.is_file():
        raise ValueError(f"localization error: cannot read {value!r}")
    return path


def one_line(filename):
    lines = local_path(filename).read_text(encoding="utf-8").splitlines()
    if len(lines) != 1 or not lines[0]:
        raise ValueError(f"{filename}: expected one nonempty line")
    return lines[0]


def open_table(filename):
    path = local_path(filename)
    with path.open("rb") as handle:
        opener = gzip.open if handle.read(2) == b"\x1f\x8b" else open
    return opener(path, "rt", encoding="utf-8", newline="")


def signed_m_values(row):
    for value in row:
        if value.upper() in {"", "NA", "NAN", "."}:
            continue
        beta = float(value)
        if not isfinite(beta) or not 0 <= beta <= 1:
            raise ValueError(f"invalid methylation beta value {value!r}")
        clipped = max(MIN_LOGIT_METHYLATION_FRACTION,
                      min(1 - MIN_LOGIT_METHYLATION_FRACTION, beta))
        yield log2(clipped / (1 - clipped))


def recompute_moments(bed, legacy, chromosome, donor_count, destination):
    with open_table(bed) as bed_handle, open_table(legacy) as legacy_handle, \
            gzip.open(destination, "wt", encoding="utf-8", newline="", compresslevel=1) as output:
        bed_rows = csv.reader(bed_handle, delimiter="\t", strict=True)
        legacy_rows = csv.reader(legacy_handle, delimiter="\t", strict=True)
        bed_header = next(bed_rows, [])
        if (bed_header[:4] != BED_HEADER or len(bed_header[4:]) != donor_count
                or len(set(bed_header)) != len(bed_header)
                or any(not donor.strip() for donor in bed_header[4:])):
            raise ValueError(f"{bed}: invalid profile BED header or donor count")
        if next(legacy_rows, None) != LEGACY_HEADER:
            raise ValueError(f"{legacy}: unexpected legacy variability moments header")
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(SIGNED_HEADER)
        previous_end = 0
        count = 0
        for bed_row, legacy_row in zip_longest(bed_rows, legacy_rows):
            if bed_row is None or legacy_row is None:
                raise ValueError(f"{chromosome}: profile BED and legacy moments have different row counts")
            where = f"{bed}:{bed_rows.line_num}"
            if len(bed_row) != len(bed_header) or len(legacy_row) != len(LEGACY_HEADER):
                raise ValueError(f"{where}: unexpected number of fields in profile BED or legacy moments")
            chrom, start, end, region_id = bed_row[:4]
            first, last = int(start), int(end)
            if (chrom != chromosome or first < previous_end or last <= first
                    or region_id != f"{chrom}:{first}-{last}"):
                raise ValueError(f"{where}: invalid, overlapping, or out-of-order region {region_id!r}")
            previous_end = last
            if [region_id, chrom, first, last] != [*legacy_row[:2], int(legacy_row[2]), int(legacy_row[3])]:
                raise ValueError(f"{chromosome}: profile BED region {region_id} differs from legacy moments region {legacy_row[0]}")
            retained_cpgs, expected = map(int, legacy_row[4:6])
            observed = list(signed_m_values(bed_row[4:]))
            n = len(observed)
            if retained_cpgs < 0 or expected != n:
                raise ValueError(f"{region_id}: invalid retained CpG count or observed donor count differs from legacy moments")
            mean = fmean(observed) if n else "NA"
            variance = fsum((value - mean) ** 2 for value in observed) / (n - 1) if n > 1 else "NA"
            writer.writerow([region_id, chrom, first, last, retained_cpgs, n, mean, variance])
            count += 1
        if not count:
            raise ValueError(f"{chromosome}: profile BED and legacy moments contain no regions")
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile-bed-list", required=True)
    parser.add_argument("--legacy-moments-list", required=True)
    parser.add_argument("--chromosome-list", required=True)
    parser.add_argument("--donor-count", type=int, required=True)
    args = parser.parse_args()
    chromosome = one_line(args.chromosome_list)
    destination = Path("signed-variability-moments.tsv.gz")
    with TemporaryDirectory(prefix="signed-moments-", dir=".") as scratch:
        partial = Path(scratch) / destination.name
        count = recompute_moments(one_line(args.profile_bed_list), one_line(args.legacy_moments_list),
                                  chromosome, args.donor_count, partial)
        partial.replace(destination)
    print(f"Recomputed signed moments for {count} regions on {chromosome}", flush=True)


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON_LEGACY_MOMENTS
        printf 'stage=%s completion_time=%s dimensions=donors:%s outputs=signed-variability-moments.tsv.gz\n' \
            "$stage" "$(date -u +%FT%TZ)" "~{donor_count}"
    >>>

    output {
        File moments = "signed-variability-moments.tsv.gz"
    }

    runtime {
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk " + (ceil(size(profile_bed, "GB") + size(legacy_moments, "GB")) + 20) + " SSD"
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
        File fit_statistics
        File? sample_list
        Int min_donor_call_percent
        String prefix
        String docker_image
    }

    command <<<
        set -euo pipefail
        stage=filter_methbat_combined_profiles
        dimensions="chromosomes:~{length(chromosomes)},donors:~{donor_count}"
        outputs=combined.profile.bed.gz,retained-regions.bed.gz,variability.tsv.gz
        printf 'stage=%s start_time=%s dimensions=%s outputs=%s\n' \
            "$stage" "$(date -u +%FT%TZ)" "$dimensions" "$outputs"
        sample_args=()
        if ~{true="true" false="false" defined(sample_list)}; then
            sample_args+=(--sample-list-file '~{write_lines(select_all([sample_list]))}')
        fi
        python3 - \
            --profile-beds-list '~{write_lines(profile_beds)}' \
            --moments-list '~{write_lines(variability_moments)}' \
            --chromosomes-list '~{write_lines(chromosomes)}' \
            --donor-count ~{donor_count} \
            --fit-status-file '~{write_lines([fit_status])}' \
            --retained-bed-list '~{write_lines(select_all([retained_bed]))}' \
            --fit-statistics-list '~{write_lines([fit_statistics])}' \
            --min-donor-call-percent ~{min_donor_call_percent} \
            "${sample_args[@]}" \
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
    "signed_m_mean", "signed_m_variance",
]
FIT_COLUMNS = {
    "region_id", "chrom", "start", "end", "passed", "status",
    "variability_passed", "donor_call_rate_passed",
}
ANALYSIS_COLUMNS = ["analysis_n_observed", "analysis_donor_count"]
MISSING_VALUES = {"", "NA", "NAN", "."}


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
    return opener(path, "rt", encoding="utf-8-sig", newline="")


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


def read_sample_ids(filename):
    with open_table(filename) as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        ids = [row[0].strip().removesuffix(".meth_region_stats") for row in rows if row]
    if ids and ids[0] in {"sample_id", "SampleID", "ID"}:
        ids = ids[1:]
    if len(ids) < 2:
        raise ValueError(f"{filename}: sample list must contain at least two IDs")
    if not all(ids):
        raise ValueError(f"{filename}: sample list contains an empty ID")
    if len(ids) != len(set(ids)):
        raise ValueError(f"{filename}: sample list contains duplicate IDs after suffix removal")
    return ids


def select_donor_columns(donors, sample_ids):
    donor_ids = [donor.removesuffix(".meth_region_stats") for donor in donors]
    if (not all(donor_ids) or len(set(BED_HEADER + donor_ids)) != len(BED_HEADER) + len(donor_ids)):
        raise ValueError("Profile BED has empty or duplicate column names after suffix removal")
    if len(donors) < 2:
        raise ValueError("The profile BED must contain at least two donors")
    donor_columns = {donor: index for index, donor in enumerate(donor_ids, start=len(BED_HEADER))}
    requested = donor_ids if sample_ids is None else sample_ids
    missing = [donor for donor in requested if donor not in donor_columns]
    if missing:
        raise ValueError(f"Profile BED is missing requested sample(s): {', '.join(missing)}")
    return [donor_columns[donor] for donor in requested]


def filter_beds(beds, moments, chromosomes, donor_count, retained, fit_file, sample_ids,
                min_call_percent, combined_output, retained_output, stats_output):
    bed_writer = csv.writer(combined_output, delimiter="\t", lineterminator="\n")
    retained_writer = csv.writer(retained_output, delimiter="\t", lineterminator="\n")
    retained_writer.writerow(BED_HEADER)
    donor_header = None
    total_retained = 0

    with open_table(fit_file) as fit_handle:
        fit_rows = csv.DictReader(fit_handle, delimiter="\t", strict=True)
        fit_fields = fit_rows.fieldnames or []
        if (not FIT_COLUMNS.issubset(fit_fields) or len(set(fit_fields)) != len(fit_fields)
                or set(ANALYSIS_COLUMNS).intersection(fit_fields)):
            raise ValueError(f"{fit_file}: unexpected variability fit statistics header")
        stats_writer = csv.DictWriter(stats_output, fieldnames=fit_fields + ANALYSIS_COLUMNS,
                                      delimiter="\t", lineterminator="\n")
        stats_writer.writeheader()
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
                    selected_columns = select_donor_columns(donors, sample_ids)
                    selected_count = len(selected_columns)
                    bed_writer.writerow(BED_HEADER + [header[column] for column in selected_columns])
                    print(f"Selected {selected_count} of {donor_count} profiled donors with a "
                          f"minimum call rate of {min_call_percent}%.", flush=True)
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
                        raise ValueError(f"{chromosome}: profile BED region {bed_key[3]} differs "
                                         f"from moments region {moments_key[3]}")
                    if bed_key[1] < previous_end:
                        raise ValueError(f"{bed_file}:{bed_rows.line_num}: overlapping or out-of-order region {bed_key[3]}")
                    previous_end = bed_key[2]
                    chromosome_total += 1

                    stats = next(fit_rows, None)
                    where = f"{fit_file}:{fit_rows.line_num}"
                    if stats is None:
                        raise ValueError(f"{fit_file}: missing variability fit statistics for {bed_key[3]}")
                    if None in stats or None in stats.values():
                        raise ValueError(f"{where}: unexpected number of fields in variability fit statistics")
                    stats_key = region([stats[field] for field in ("chrom", "start", "end", "region_id")],
                                       chromosome, where)
                    if stats_key != bed_key:
                        raise ValueError(f"{where}: fit statistics region {stats_key[3]} differs "
                                         f"from profile BED region {bed_key[3]}")
                    candidate = bed_key in retained
                    if stats["variability_passed"] != str(int(candidate)):
                        raise ValueError(f"{where}: variability pass flag differs from the retained BED for {bed_key[3]}")

                    stats.update(passed="0", donor_call_rate_passed="NA", analysis_n_observed="NA",
                                 analysis_donor_count=selected_count)
                    if candidate:
                        observed = sum(value.upper() not in MISSING_VALUES for value in bed_row[4:])
                        if observed != int(moments_row[5]):
                            raise ValueError(
                                f"{bed_key[3]}: observed donor count in profile BED ({observed}) "
                                f"differs from variability moments ({moments_row[5]})"
                            )
                        selected_values = [bed_row[column] for column in selected_columns]
                        selected_observed = sum(value.upper() not in MISSING_VALUES for value in selected_values)
                        passes_call_rate = 100 * selected_observed >= min_call_percent * selected_count
                        stats.update(passed=int(passes_call_rate), donor_call_rate_passed=int(passes_call_rate),
                                     analysis_n_observed=selected_observed,
                                     status="passed" if passes_call_rate else "below_donor_call_rate")
                        retained.remove(bed_key)
                        if passes_call_rate:
                            bed_writer.writerow(bed_row[:4] + selected_values)
                            retained_writer.writerow(bed_row[:4])
                            chromosome_retained += 1
                    stats_writer.writerow(stats)
                if not chromosome_total:
                    raise ValueError(f"{chromosome}: profile BED and variability moments contain no regions")
            total_retained += chromosome_retained
            print(f"{chromosome}: retained {chromosome_retained} of {chromosome_total} profiled regions", flush=True)
        if next(fit_rows, None) is not None:
            raise ValueError(f"{fit_file}: variability fit statistics contain regions absent from the profile BEDs")

    if retained:
        missing = min(retained)[3]
        raise ValueError(f"{len(retained)} retained regions are missing from the profile BEDs, including {missing}")
    if total_retained < 2:
        raise ValueError("Variability and donor call-rate filtering must retain at least two regions before mQTL preparation")
    return total_retained, selected_count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile-beds-list", required=True)
    parser.add_argument("--moments-list", required=True)
    parser.add_argument("--chromosomes-list", required=True)
    parser.add_argument("--donor-count", type=int, required=True)
    parser.add_argument("--fit-status-file", required=True)
    parser.add_argument("--retained-bed-list", required=True)
    parser.add_argument("--fit-statistics-list", required=True)
    parser.add_argument("--sample-list-file")
    parser.add_argument("--min-donor-call-percent", type=int, required=True)
    parser.add_argument("--prefix-file", required=True)
    args = parser.parse_args()
    if not 0 <= args.min_donor_call_percent <= 100:
        raise ValueError("Minimum donor call percent must be from 0 to 100")
    status = one_line(args.fit_status_file)
    if status != "fitted":
        raise ValueError(f"MethBat variability fit status is {status}; mQTL preparation requires a fitted trend")
    retained_file = one_line(args.retained_bed_list)
    fit_file = one_line(args.fit_statistics_list)
    sample_ids = read_sample_ids(one_line(args.sample_list_file)) if args.sample_list_file else None
    prefix = one_line(args.prefix_file)
    if Path(prefix).name != prefix or prefix in {".", ".."}:
        raise ValueError("Output prefix must be a filename without a directory")
    beds = read_list(args.profile_beds_list)
    moments = read_list(args.moments_list)
    chromosomes = read_list(args.chromosomes_list)
    if not len(beds) == len(moments) == len(chromosomes) or not chromosomes:
        raise ValueError("Expected one profile BED and variability moments file per chromosome")
    retained = read_retained(retained_file, set(chromosomes))
    destinations = [
        Path(prefix + ".combined.profile.bed.gz"),
        Path(prefix + ".retained-regions.bed.gz"),
        Path(prefix + ".variability.tsv.gz"),
    ]
    with TemporaryDirectory(prefix="filtered-methbat-", dir=".") as scratch:
        partials = [Path(scratch) / destination.name for destination in destinations]
        gzip_options = dict(encoding="utf-8", newline="", compresslevel=1)
        with (gzip.open(partials[0], "wt", **gzip_options) as combined_output,
              gzip.open(partials[1], "wt", **gzip_options) as retained_output,
              gzip.open(partials[2], "wt", **gzip_options) as stats_output):
            count, analysis_donor_count = filter_beds(
                beds, moments, chromosomes, args.donor_count, retained, fit_file, sample_ids,
                args.min_donor_call_percent, combined_output, retained_output, stats_output,
            )
        for partial, destination in zip(partials, destinations):
            partial.replace(destination)
    print(f"Wrote {count} retained regions for {analysis_donor_count} donors to {destinations[0]}", flush=True)


try:
    main()
except (OSError, ValueError, csv.Error) as error:
    raise SystemExit(f"ERROR: {error}")
PYTHON
        printf 'stage=%s completion_time=%s dimensions=%s outputs=%s\n' \
            "$stage" "$(date -u +%FT%TZ)" "$dimensions" "$outputs"
    >>>

    output {
        File combined_bed = prefix + ".combined.profile.bed.gz"
        File retained_regions_bed = prefix + ".retained-regions.bed.gz"
        File variability_statistics = prefix + ".variability.tsv.gz"
    }

    runtime {
        cpu: 1
        memory: "4 GiB"
        disks: "local-disk " + (ceil(size(profile_beds, "GB") * 3 + size(variability_moments, "GB") + size(fit_statistics, "GB")) + 20) + " SSD"
        docker: docker_image
    }
}
