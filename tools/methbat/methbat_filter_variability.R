#!/usr/bin/env Rscript

stats_types <- c(
    region_id = "character", chrom = "character", start = "integer",
    end = "integer", retained_cpgs = "integer", n_observed = "integer",
    transformed_mean = "numeric", transformed_variance = "numeric"
)
min_density <- 0.005
min_fit_mean <- 0.1
fit_ncells <- 10000

read_options <- function(args) {
    usage <- paste(
        "Usage: methbat_filter_variability.R --stats-list PATH --output PATH",
        "--retained-bed PATH"
    )
    if (identical(args, "--help")) {
        cat(usage, "\n")
        quit(save = "no")
    }
    if (length(args) != 6L) {
        stop(usage, call. = FALSE)
    }
    keys <- args[c(1L, 3L, 5L)]
    values <- args[c(2L, 4L, 6L)]
    if (!setequal(keys, c("--stats-list", "--output", "--retained-bed")) ||
        any(!nzchar(values))) {
        stop(usage, call. = FALSE)
    }
    setNames(values, keys)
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
        stop("Unexpected region statistics header in ", path, call. = FALSE)
    }
    id_columns <- c("region_id", "chrom", "start", "end", "retained_cpgs", "n_observed")
    if (anyNA(stats[id_columns]) ||
        any(!nzchar(stats$region_id) | !nzchar(stats$chrom) |
            stats$start < 0L | stats$end <= stats$start |
            stats$retained_cpgs < 0L | stats$n_observed < 0L) ||
        any(is.infinite(stats$transformed_mean) | is.infinite(stats$transformed_variance)) ||
        any(stats$transformed_mean < 0 | stats$transformed_variance < 0, na.rm = TRUE)) {
        stop("Invalid region statistics in ", path, call. = FALSE)
    }
    stats
}

score_variability <- function(stats) {
    stats <- stats |>
        dplyr::mutate(
            cpgs_per_kb = 1000 * retained_cpgs / (end - start),
            # The public MetaFORA filter uses variance divided by mean.
            variability_score = dplyr::if_else(
                n_observed >= 2L & transformed_mean > 0,
                transformed_variance / transformed_mean, NA_real_
            ),
            trend = NA_real_,
            cutoff = NA_real_,
            passed = 0L,
            status = dplyr::case_when(
                retained_cpgs / (end - start) <= min_density ~ "below_density",
                n_observed < 2L ~ "insufficient_observations",
                !is.finite(variability_score) ~ "undefined_score",
                .default = "insufficient_trend_data"
            )
        )
    eligible <- stats$status == "insufficient_trend_data"
    means <- stats$transformed_mean[eligible]
    scores <- stats$variability_score[eligible]

    # scran fits two coefficients to the rows within these limits.
    training <- means > min_fit_mean & scores < fit_ncells - 1e-8
    if (sum(training) < 3L || length(unique(means[training])) < 2L ||
        !any(scores[training] > 0)) {
        message("WARNING: Too few informative regions for the MetaFORA variability trend")
        return(stats)
    }

    if (!requireNamespace("scran", quietly = TRUE)) {
        stop("The scran package is required to fit the MetaFORA variability trend", call. = FALSE)
    }
    fit <- tryCatch(
        scran::fitTrendCV2(means, scores, min.mean = min_fit_mean, ncells = fit_ncells),
        error = function(error) {
            stop("Cannot fit the MetaFORA variability trend: ",
                 conditionMessage(error), call. = FALSE)
        }
    )
    trend <- fit$trend(means)
    if (length(trend) != length(means) || any(!is.finite(trend) | trend < 0) ||
        length(fit$std.dev) != 1L || !is.finite(fit$std.dev) || fit$std.dev < 0) {
        stop("The MetaFORA variability fit returned invalid values", call. = FALSE)
    }
    cutoff <- trend * (1 + 3 * fit$std.dev / sqrt(stats$n_observed[eligible]))
    if (any(!is.finite(cutoff))) {
        stop("The MetaFORA variability fit returned a nonfinite cutoff", call. = FALSE)
    }
    passed <- scores > cutoff
    stats$trend[eligible] <- trend
    stats$cutoff[eligible] <- cutoff
    stats$passed[eligible] <- as.integer(passed)
    stats$status[eligible] <- ifelse(passed, "passed", "below_cutoff")
    stats
}

output_path <- function(path) {
    if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", path) || dir.exists(path)) {
        stop("Output must be a local file path: ", path, call. = FALSE)
    }
    file.path(normalizePath(dirname(path), mustWork = TRUE), basename(path))
}

write_table <- function(data, path) {
    partial <- tempfile(".methbat-variability-", tmpdir = dirname(path))
    on.exit(unlink(partial))
    output <- if (endsWith(path, ".gz")) gzfile(partial, "wt") else file(partial, "wt")
    tryCatch(
        write.table(data, output, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"),
        finally = close(output)
    )
    if (!file.rename(partial, path)) {
        stop("Cannot move the completed file to ", path, call. = FALSE)
    }
}

main <- function() {
    args <- read_options(commandArgs(trailingOnly = TRUE))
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
    if (anyDuplicated(c(stats_list, stats_paths, metrics_path, bed_path))) {
        stop("The input and output files must be distinct", call. = FALSE)
    }

    message("Reading region statistics from ", length(stats_paths), " files")
    stats <- dplyr::bind_rows(lapply(stats_paths, read_stats))
    if (anyDuplicated(stats$region_id)) {
        stop("The region statistics contain a duplicate region ID", call. = FALSE)
    }
    message("Scoring variability across ", nrow(stats), " regions")
    stats <- score_variability(stats)
    retained <- stats |>
        dplyr::filter(passed == 1L) |>
        dplyr::arrange(chrom, start, end, region_id, .locale = "C") |>
        dplyr::select("#chr" = chrom, start, end, phenotype_id = region_id)
    write_table(retained, bed_path)
    write_table(stats, metrics_path)
    message("Retained ", nrow(retained), " of ", nrow(stats), " regions")
}

main()
