#!/usr/bin/env Rscript

stats_types <- c(
    region_id = "character", chrom = "character", start = "integer",
    end = "integer", retained_cpgs = "integer", n_observed = "integer",
    transformed_mean = "numeric", transformed_variance = "numeric"
)
min_density <- 0.005
min_fit_mean <- 0.1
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

score_variability <- function(stats, donor_count, min_donor_call_percent) {
    required_donors <- ceiling(donor_count * as.double(min_donor_call_percent) / 100)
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
            ),
            variability_passed = 0L,
            donor_call_rate_passed = as.integer(n_observed >= required_donors)
        )
    eligible <- stats$status == "insufficient_trend_data"
    means <- stats$transformed_mean[eligible]
    scores <- stats$variability_score[eligible]
    variances <- stats$transformed_variance[eligible]

    training <- means > min_fit_mean
    if (sum(training) < 3L || length(unique(means[training])) < 2L ||
        !any(scores[training] > 0)) {
        message("WARNING: Too few informative regions for the scrapper variability trend")
        return(list(stats = stats, fit_status = "insufficient_trend_data"))
    }

    require_variability_runtime()
    fit <- tryCatch(
        scrapper::fitVarianceTrend(
            means, variances, mean.filter = TRUE, min.mean = min_fit_mean,
            transform = TRUE, use.min.width = TRUE, min.width = 1,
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
    calibration <- training & fitted_variance > 0
    if (sum(calibration) < 3L || length(unique(means[calibration])) < 2L) {
        message("WARNING: Too few positive fitted variances to calibrate the scrapper trend")
        return(list(stats = stats, fit_status = "insufficient_calibration_data"))
    }

    # Keep the MethBat residual-ratio cutoff while changing the trend estimator.
    log_mean <- log(means[calibration])
    density <- stats::density(log_mean, from = min(log_mean), to = max(log_mean))
    weights <- 1 / stats::approx(density$x, density$y, xout = log_mean)$y
    ratio_error <- abs(variances[calibration] / fitted_variance[calibration] - 1)
    spread <- spread_scale * limma::weighted.median(ratio_error, weights / mean(weights))
    if (length(spread) != 1L || !is.finite(spread) || spread < 0) {
        stop("The scrapper variability fit returned an invalid residual spread", call. = FALSE)
    }
    indices <- which(eligible)
    trend <- fitted_variance / means
    cutoff <- trend * (1 + cutoff_multiplier * spread / sqrt(stats$n_observed[indices]))
    if (any(!is.finite(cutoff))) {
        stop("The scrapper variability fit returned a nonfinite cutoff", call. = FALSE)
    }
    passes_variability <- scores > cutoff
    passes_call_rate <- stats$donor_call_rate_passed[indices] == 1L
    stats$trend[indices] <- trend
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
