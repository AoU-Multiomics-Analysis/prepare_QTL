#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L ||
    (length(args) == 2L && args[[2L]] != "--require-scrapper")) {
    stop("Usage: test_methbat_filter_variability.R SCRIPT [--require-scrapper]", call. = FALSE)
}
script <- normalizePath(args[[1L]], mustWork = TRUE)
work <- tempfile("methbat-variability-test-")
dir.create(work)

columns <- c(
    "region_id", "chrom", "start", "end", "retained_cpgs", "n_observed",
    "signed_m_mean", "signed_m_variance"
)

write_shard <- function(path, rows) {
    output <- if (endsWith(path, ".gz")) gzfile(path, "wt") else file(path, "wt")
    on.exit(close(output))
    write.table(rows, output, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
read_output <- function(path) {
    input <- gzfile(path, "rt")
    on.exit(close(input))
    read.delim(input, check.names = FALSE, comment.char = "")
}
read_output_lines <- function(path) {
    input <- gzfile(path, "rt")
    on.exit(close(input))
    readLines(input)
}
run_cli <- function(args) {
    system2(file.path(R.home("bin"), "Rscript"), shQuote(c("--vanilla", script, args)),
            stdout = TRUE, stderr = TRUE)
}
run_filter <- function(list_file, metrics, bed, donor_count = 12L, min_call_percent = 95L,
                       fit_status = NULL) {
    options <- c("--stats-list", list_file, "--output", metrics, "--retained-bed", bed,
                 "--donor-count", donor_count, "--min-donor-call-percent", min_call_percent)
    run_cli(c(options, if (!is.null(fit_status)) c("--fit-status", fit_status)))
}

# A strict five-CpG-per-kilobase comparison, missing donor estimates,
# and eligible regions with too little data for a mean-variance trend.
shard_one <- data.frame(
    region_id = c("chr1:0-1000", "chr1:100000000-100001000"),
    chrom = "chr1", start = c(0L, 100000000L), end = c(1000L, 100001000L),
    retained_cpgs = c(5L, 6L), n_observed = c(8L, 1L),
    signed_m_mean = c(-2, 0.5), signed_m_variance = c(4, NA_real_)
)
shard_two <- data.frame(
    region_id = c("chr2:10-110", "chr2:110-210"),
    chrom = "chr2", start = c(10L, 110L), end = c(110L, 210L),
    retained_cpgs = c(4L, 4L), n_observed = c(0L, 12L),
    signed_m_mean = c(NA_real_, 0), signed_m_variance = c(NA_real_, 0)
)
shard_three <- data.frame(
    region_id = c("chr3:1-101", "chr3:101-201"), chrom = "chr3",
    start = c(1L, 101L), end = c(101L, 201L),
    retained_cpgs = 4L, n_observed = 12L,
    signed_m_mean = c(2, NA_real_), signed_m_variance = c(4, 2)
)
stopifnot(identical(names(shard_one), columns))
inputs <- file.path(work, c("chr1 states.tsv", "chr2.tsv.gz", "chr3.tsv"))
for (i in seq_along(inputs)) {
    write_shard(inputs[[i]], list(shard_one, shard_two, shard_three)[[i]])
}
list_file <- file.path(work, "stats.list")
writeLines(inputs, list_file)
metrics <- file.path(work, "stats.tsv.gz")
bed <- file.path(work, "selected[1].bed.gz")
fit_status <- file.path(work, "fit status.txt")
result <- run_filter(list_file, metrics, bed)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
output <- read_output(metrics)
stopifnot(
    setequal(names(output), c(columns, "cpgs_per_kb", "variability_score", "trend",
                              "cutoff", "variability_passed", "donor_call_rate_passed",
                              "passed", "status")),
    identical(output$status, c("below_density", "insufficient_observations",
                               "insufficient_observations", "insufficient_trend_data",
                               "insufficient_trend_data", "undefined_score")),
    identical(output$cpgs_per_kb, c(5L, 6L, 40L, 40L, 40L, 40L)),
    identical(output$variability_score, c(4L, NA_integer_, NA_integer_, 0L, 4L, NA_integer_)),
    all(is.na(output$trend)),
    identical(output$donor_call_rate_passed, c(0L, 0L, 0L, 1L, 1L, 1L)),
    all(output$variability_passed == 0),
    all(output$passed == 0),
    identical(read_output_lines(bed), "#chr\tstart\tend\tphenotype_id"),
    any(grepl("100000000\t100001000", read_output_lines(metrics), fixed = TRUE))
)

# A successful no-fit run removes only the specified BED from a previous run.
other_bed <- file.path(work, "selected1.bed.gz")
writeLines("other file", other_bed)
result <- run_filter(list_file, metrics, bed, fit_status = fit_status)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
stopifnot(
    identical(readLines(fit_status), "insufficient_trend_data"),
    identical(read_output(metrics), output),
    !file.exists(bed),
    identical(readLines(other_bed), "other file")
)

result <- suppressWarnings(run_filter(list_file, metrics, bed, fit_status = metrics))
stopifnot(!is.null(attr(result, "status")), any(grepl("distinct", result)))

writeLines("gs://unlocalized-test-bucket/chr1.tsv.gz", list_file)
result <- suppressWarnings(run_filter(list_file, metrics, bed))
stopifnot(!is.null(attr(result, "status")), any(grepl("localiz", result, ignore.case = TRUE)))
writeLines(c(inputs[[1]], inputs[[1]]), list_file)
result <- suppressWarnings(run_filter(list_file, metrics, bed))
stopifnot(!is.null(attr(result, "status")), any(grepl("duplicate", result, ignore.case = TRUE)))

writeLines(inputs, list_file)
result <- suppressWarnings(run_filter(list_file, metrics, bed, donor_count = 11L))
stopifnot(!is.null(attr(result, "status")), any(grepl("donor.count|n_observed", result, ignore.case = TRUE)))
result <- suppressWarnings(run_filter(list_file, metrics, bed, min_call_percent = 101L))
stopifnot(!is.null(attr(result, "status")), any(grepl("call.percent", result, ignore.case = TRUE)))

if (length(args) != 2L) {
    cat("Passed variability CLI tests for density, missing values, compression, and localization.\n")
    quit(save = "no")
}
for (flag in c("--check-runtime", "--check-fit-status-runtime")) {
    runtime_check <- run_cli(flag)
    if (!is.null(attr(runtime_check, "status"))) stop(paste(runtime_check, collapse = "\n"))
}

# Three outliers with negative means have the same variance and different donor counts.
# The zero-mean region enters the trend and residual calibration along with both signs.
n <- 400L
means <- seq(-4, 4, length.out = n)
variances <- (0.25 + 0.15 * means^2 / 16) * (1 + 0.12 * sin(seq_len(n)))
base <- seq.int(100000000L, by = 1000L, length.out = n + 4L)
chromosome <- c(rep(c("chr2", "chr1"), each = n / 2L), "chr2", "chr2", "chr1", "chr1")
input <- data.frame(
    region_id = paste0(chromosome, ":", base, "-", base + 1000L), chrom = chromosome,
    start = base, end = base + 1000L, retained_cpgs = 6L,
    n_observed = c(rep(200L, n), 20L, 189L, 190L, 200L),
    signed_m_mean = c(means, -1.1, -1.1, -1.1, 0)
)
input$signed_m_variance <- c(variances, 7.7, 7.7, 7.7, 0.3)
input <- input[order(input$chrom, decreasing = TRUE), ]
input_paths <- file.path(work, c("large_chr2.tsv.gz", "large_chr1.tsv"))
write_shard(input_paths[[1L]], input[input$chrom == "chr2", ])
write_shard(input_paths[[2L]], input[input$chrom == "chr1", ])
writeLines(input_paths, list_file)
# Fit the reference trend to the same serialized precision as the CLI.
input <- do.call(rbind, lapply(input_paths, read_output))
result <- run_filter(list_file, metrics, bed, donor_count = 200L, fit_status = fit_status)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
output <- read_output(metrics)
fit <- scrapper::fitVarianceTrend(
    input$signed_m_mean, input$signed_m_variance,
    mean.filter = FALSE, transform = TRUE, use.min.width = TRUE, min.width = 1 / log(2),
    min.window.count = 200L, num.threads = 1L
)
expected_trend <- fit$fitted
training <- fit$fitted > 0
training_means <- input$signed_m_mean[training]
density <- stats::density(training_means, from = min(training_means), to = max(training_means))
weights <- 1 / stats::approx(density$x, density$y, xout = training_means)$y
weights <- weights / mean(weights)
relative_residuals <- abs(input$signed_m_variance[training] / fit$fitted[training] - 1)
spread <- 1.4826 * limma::weighted.median(relative_residuals, weights)
expected_cutoff <- expected_trend * (1 + 3 * spread / sqrt(input$n_observed))
expected_variable <- output$variability_score > expected_cutoff
expected_call <- input$n_observed >= 190L
outliers <- output[output$signed_m_variance == 7.7, ]
outliers <- outliers[order(outliers$n_observed), ]
stopifnot(
    identical(readLines(fit_status), "fitted"),
    isTRUE(all.equal(output$trend, expected_trend, tolerance = 1e-10)),
    identical(output$variability_score, output$signed_m_variance),
    all(is.finite(output$trend[input$signed_m_mean <= 0])),
    isTRUE(all.equal(output$cutoff, expected_cutoff, tolerance = 1e-10)),
    all(output$variability_passed == as.integer(expected_variable)),
    all(output$donor_call_rate_passed == as.integer(expected_call)),
    all(output$passed == as.integer(expected_variable & expected_call)),
    identical(outliers$n_observed, c(20L, 189L, 190L)),
    all(outliers$variability_passed == 1L),
    identical(outliers$passed, c(0L, 0L, 1L)),
    identical(outliers$status, c("below_donor_call_rate", "below_donor_call_rate", "passed")),
    all(diff(outliers$cutoff) < 0)
)
expected_bed <- input[output$passed == 1L, c("chrom", "start", "end", "region_id")]
expected_bed <- expected_bed[order(expected_bed$chrom, expected_bed$start), ]
names(expected_bed) <- c("#chr", "start", "end", "phenotype_id")
stopifnot(isTRUE(all.equal(read_output(bed), expected_bed, check.attributes = FALSE)))

# Round the required number of donors up when 95% is fractional. Changing
# cohort size alone does not change the variability fit or its cutoff.
result <- run_filter(list_file, metrics, bed, donor_count = 201L)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
recounted <- read_output(metrics)
stopifnot(
    identical(recounted$region_id, output$region_id),
    identical(recounted$cutoff, output$cutoff),
    identical(recounted$variability_passed, output$variability_passed),
    all(recounted$donor_call_rate_passed == as.integer(input$n_observed >= 191L)),
    all(recounted$passed[recounted$signed_m_variance == 7.7] == 0L)
)

result <- run_filter(list_file, metrics, bed, donor_count = 200L, min_call_percent = 0L)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
ungated <- read_output(metrics)
stopifnot(
    identical(ungated$cutoff, output$cutoff),
    all(ungated$donor_call_rate_passed == 1L),
    identical(ungated$passed, output$variability_passed)
)
# A flat part of the curve can have zero fitted variance even if a single
# region varies. The positive part of the curve still calibrates the spread.
flat <- input[seq_len(700L) %% nrow(input) + 1L, ]
flat$start <- seq.int(0L, by = 1000L, length.out = nrow(flat))
flat$end <- flat$start + 1000L
flat$region_id <- paste0(flat$chrom, ":", flat$start, "-", flat$end)
flat$n_observed <- 200L
flat$signed_m_mean <- c(seq(0.2, 0.9, length.out = 350L),
                           seq(2, 4, length.out = 350L))
flat$signed_m_variance <- rep(c(0, 1), each = 350L)
flat$signed_m_variance[100L] <- 5
write_shard(input_paths[[1L]], flat)
writeLines(input_paths[[1L]], list_file)
result <- run_filter(list_file, metrics, bed, donor_count = 200L)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
flat_output <- read_output(metrics)
stopifnot(
    all(flat_output$cutoff[c(99L, 100L)] == 0),
    identical(flat_output$variability_passed[c(99L, 100L)], c(0L, 1L))
)

# With two observed donors per row, the spread places all scores below the
# cutoff. The donor call rate also passes, so it does not explain the empty BED.
no_pass <- input[seq_len(n), ]
no_pass$signed_m_mean <- means
no_pass$signed_m_variance <- variances
no_pass$n_observed <- 2L
write_shard(input_paths[[1L]], no_pass)
result <- run_filter(list_file, metrics, bed, donor_count = 2L, fit_status = fit_status)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
no_pass_output <- read_output(metrics)
stopifnot(
    identical(readLines(fit_status), "fitted"),
    all(is.finite(no_pass_output$trend)),
    all(no_pass_output$status == "below_cutoff"),
    all(no_pass_output$donor_call_rate_passed == 1L),
    identical(read_output_lines(bed), "#chr\tstart\tend\tphenotype_id")
)

# One positive observed variance is enough to try a fit. The robust fit to
# these data returns zero for every row, so there is no calibration set.
no_pass$signed_m_variance <- 0
no_pass$signed_m_variance[100L] <- 5
write_shard(input_paths[[1L]], no_pass)
result <- run_filter(list_file, metrics, bed, donor_count = 2L, fit_status = fit_status)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
no_calibration_output <- read_output(metrics)
stopifnot(
    identical(readLines(fit_status), "insufficient_calibration_data"),
    identical(no_calibration_output$region_id, no_pass$region_id),
    all(is.na(no_calibration_output$cutoff)),
    all(no_calibration_output$passed == 0L),
    !file.exists(bed)
)

cat("Passed the scrapper trend, donor call rate, retained BED, and fit status tests.\n")
