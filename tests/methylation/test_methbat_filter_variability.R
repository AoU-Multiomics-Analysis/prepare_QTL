#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L ||
    (length(args) == 2L && args[[2L]] != "--require-scran")) {
    stop("Usage: test_methbat_filter_variability.R SCRIPT [--require-scran]", call. = FALSE)
}
script <- normalizePath(args[[1L]], mustWork = TRUE)
work <- tempfile("methbat-variability-test-")
dir.create(work)

columns <- c(
    "region_id", "chrom", "start", "end", "retained_cpgs", "n_observed",
    "transformed_mean", "transformed_variance"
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
run_filter <- function(list_file, metrics, bed) {
    system2(file.path(R.home("bin"), "Rscript"),
            shQuote(c("--vanilla", script, "--stats-list", list_file, "--output", metrics,
                      "--retained-bed", bed)), stdout = TRUE, stderr = TRUE)
}

# A strict five-CpG-per-kilobase comparison, a missing donor group, an
# undefined transformed score, and one row that has too little trend data.
shard_one <- data.frame(
    region_id = c("chr1:0-1000", "chr1:100000000-100001000"),
    chrom = "chr1", start = c(0L, 100000000L), end = c(1000L, 100001000L),
    retained_cpgs = c(5L, 6L), n_observed = c(8L, 1L),
    transformed_mean = c(2, 0.5), transformed_variance = c(4, NA_real_)
)
shard_two <- data.frame(
    region_id = c("chr2:10-110", "chr2:110-210"),
    chrom = "chr2", start = c(10L, 110L), end = c(110L, 210L),
    retained_cpgs = c(4L, 4L), n_observed = c(0L, 12L),
    transformed_mean = c(NA_real_, 0), transformed_variance = c(NA_real_, 0)
)
shard_three <- data.frame(
    region_id = "chr3:1-101", chrom = "chr3", start = 1L, end = 101L,
    retained_cpgs = 4L, n_observed = 12L, transformed_mean = 2, transformed_variance = 4
)
stopifnot(identical(names(shard_one), columns))
inputs <- file.path(work, c("chr1 states.tsv", "chr2.tsv.gz", "chr3.tsv"))
for (i in seq_along(inputs)) {
    write_shard(inputs[[i]], list(shard_one, shard_two, shard_three)[[i]])
}
list_file <- file.path(work, "stats.list")
writeLines(inputs, list_file)
metrics <- file.path(work, "stats.tsv.gz")
bed <- file.path(work, "selected.bed.gz")
result <- run_filter(list_file, metrics, bed)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
output <- read_output(metrics)
stopifnot(
    identical(names(output), c(columns, "cpgs_per_kb", "variability_score", "trend",
                               "cutoff", "passed", "status")),
    identical(output$status, c("below_density", "insufficient_observations",
                               "insufficient_observations", "undefined_score", "insufficient_trend_data")),
    identical(output$cpgs_per_kb, c(5L, 6L, 40L, 40L, 40L)),
    identical(output$variability_score, c(2L, NA_integer_, NA_integer_, NA_integer_, 2L)),
    all(is.na(output$trend)),
    all(output$passed == 0),
    identical(read_output_lines(bed), "#chr\tstart\tend\tphenotype_id"),
    any(grepl("100000000\t100001000", read_output_lines(metrics), fixed = TRUE))
)

writeLines("gs://unlocalized-test-bucket/chr1.tsv.gz", list_file)
result <- suppressWarnings(run_filter(list_file, metrics, bed))
stopifnot(!is.null(attr(result, "status")), any(grepl("localiz", result, ignore.case = TRUE)))
writeLines(c(inputs[[1]], inputs[[1]]), list_file)
result <- suppressWarnings(run_filter(list_file, metrics, bed))
stopifnot(!is.null(attr(result, "status")), any(grepl("duplicate", result, ignore.case = TRUE)))

if (length(args) != 2L) {
    cat("Passed variability CLI tests for density, missing values, compression, and localization.\n")
    quit(save = "no")
}
suppressPackageStartupMessages(library(scran))

# Many smooth-trend rows and two clear outliers. The outliers have identical
# transformed moments with different observed donor counts.
n <- 400L
means <- seq(0.2, 4, length.out = n)
scores <- (0.25 + 0.7 / means) * (1 + 0.12 * sin(seq_len(n)))
base <- seq.int(100000000L, by = 1000L, length.out = n + 2L)
chromosome <- c(rep(c("chr2", "chr1"), each = n / 2L), "chr2", "chr1")
input <- data.frame(
    region_id = paste0(chromosome, ":", base, "-", base + 1000L), chrom = chromosome,
    start = base, end = base + 1000L, retained_cpgs = 6L,
    n_observed = c(rep(200L, n), 20L, 200L), transformed_mean = c(means, 1.1, 1.1)
)
input$transformed_variance <- c(scores * means, 7.7, 7.7)
input <- input[order(input$chrom, decreasing = TRUE), ]
input_paths <- file.path(work, c("large_chr2.tsv.gz", "large_chr1.tsv"))
write_shard(input_paths[[1L]], input[input$chrom == "chr2", ])
write_shard(input_paths[[2L]], input[input$chrom == "chr1", ])
writeLines(input_paths, list_file)
# Fit the reference trend to the same serialized precision as the CLI.
input <- do.call(rbind, lapply(input_paths, read_output))
result <- run_filter(list_file, metrics, bed)
if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"))
output <- read_output(metrics)
fit <- scran::fitTrendCV2(input$transformed_mean,
                         input$transformed_variance / input$transformed_mean,
                         min.mean = 0.1, ncells = 10000)
expected_trend <- fit$trend(input$transformed_mean)
expected_cutoff <- expected_trend * (1 + 3 * fit$std.dev / sqrt(input$n_observed))
outliers <- output$n_observed == 20L | output$transformed_variance == 7.7
outlier_cutoffs <- output$cutoff[outliers]
stopifnot(
    isTRUE(all.equal(output$trend, expected_trend, tolerance = 1e-10)),
    isTRUE(all.equal(output$cutoff, expected_cutoff, tolerance = 1e-10)),
    all(output$passed == as.integer(output$variability_score > expected_cutoff)),
    sum(outliers) == 2L,
    all(output$passed[outliers] == 1L),
    outlier_cutoffs[[1L]] > outlier_cutoffs[[2L]]
)
expected_bed <- input[output$passed == 1L, c("chrom", "start", "end", "region_id")]
expected_bed <- expected_bed[order(expected_bed$chrom, expected_bed$start), ]
names(expected_bed) <- c("#chr", "start", "end", "phenotype_id")
stopifnot(isTRUE(all.equal(read_output(bed), expected_bed, check.attributes = FALSE)))
cat("Passed the real scran trend and retained BED tests.\n")
