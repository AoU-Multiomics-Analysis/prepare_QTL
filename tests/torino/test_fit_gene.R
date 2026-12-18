library(testthat)
source("../../tools/torino/fit_gene.R")

# Two sample batches and a masked base. IDs must stay literal.
fixture <- function() {
  path <- tempfile(fileext = ".csv.gz")
  writeLines(c("Sample_ID,chr1:1,chr1:3,chr1:4", "NA,2,2,0", "001.20,1,1,1"), gz <- gzfile(path, "wt"))
  close(gz)
  writeLines(c("100.10,0,4,6", "A.1,4,0,0"), gz <- gzfile(path, "at"))
  close(gz)
  order <- tempfile()
  writeLines(c("NA", "001.20", "100.10", "A.1"), order)
  list(matrix = path, sample_order = order, gene_id = "ENSG.2", chromosome = "1",
       window_start = 1L, window_end = 5L, n_positions = 3L, n_samples = 4L, n_eligible = 3L, filtered_counts = 21,
       min_counts = 4L, k = 2L, seed = 1L, out_dir = tempdir())
}

test_that("the threshold applies to all masked rows, including later gzip members", {
  gene <- read_gene(fixture())
  expect_identical(gene$samples, c("NA", "001.20", "100.10", "A.1"))
  expect_equal(gene$counts, matrix(c(2,2,0, 0,4,6, 4,0,0), nrow = 3, byrow = TRUE,
    dimnames = list(c("NA", "100.10", "A.1"), c("chr1:1", "chr1:3", "chr1:4"))))
  expect_identical(gene$coords_all, colnames(gene$counts))
  expect_equal(gene$bin_map, tibble::tibble(first_index = 1:3, last_index = 1:3))
  expect_equal(gene$dropped_counts, c("NA" = 0, "100.10" = 0, "A.1" = 0))
})

test_that("adaptive bin widths include the upper cutoff in each range", {
  sizes <- c(14999L, 15000L, 15001L, 59999L, 60000L, 60001L, 999999L, 1000000L, 1000001L)
  expect_identical(vapply(sizes, adaptive_bin_width, integer(1)), c(1L, 1L, 3L, 3L, 3L, 9L, 9L, 9L, 30L))
})

test_that("binning matches Torino after masking, including gaps and a partial final group", {
  x <- fixture()
  coords <- paste0("chr1:", c(1L, 3:15003))
  raw <- matrix(0, nrow = 4, ncol = length(coords), dimnames = list(readLines(x$sample_order), coords))
  raw[1, c(1, 3, 15002)] <- c(2, 1, 1)  # Eligible at 4, then 3 after dropping the tail.
  raw[2, 1:3] <- 1
  raw[3, c(1:4, 15001, 15002)] <- 1:6
  raw[4, 15000] <- 4
  con <- gzfile(x$matrix, "wt")
  writeLines(paste(c("Sample_ID", coords), collapse = ","), con)
  for (id in rownames(raw)) writeLines(paste(c(id, raw[id, ]), collapse = ","), con)
  close(con)
  gene <- read_gene(modifyList(x, list(n_positions = ncol(raw), window_end = 15004L,
                                       filtered_counts = sum(raw))))
  starts <- seq.int(1L, 14998L, by = 3L)
  expect_identical(gene$bin_width, 3L)
  expect_identical(gene$coords_all, coords)
  expect_equal(gene$bin_map, tibble::tibble(first_index = starts, last_index = starts + 2L))
  expect_identical(colnames(gene$counts), coords[starts])
  expect_equal(gene$dropped_counts, c("NA" = 1, "100.10" = 11, "A.1" = 0))
  expect_equal(rowSums(gene$counts), c("NA" = 3, "100.10" = 10, "A.1" = 4))

  expected <- torino::prepare_counts(raw, min_counts = x$min_counts, n = 3L)
  colnames(expected)[c(1L, ncol(expected))] <- c("boundary_left", "boundary_right")
  expect_equal(prepare_gene_counts(gene), expected)
})

test_that("a mismatched Step 3 order, count threshold or report stops the fit", {
  x <- fixture()
  expect_error(read_gene(modifyList(x, list(min_counts = 3L))), "eligible")
  expect_error(read_gene(modifyList(x, list(filtered_counts = 19))), "filtered_counts")
  expect_error(read_gene(modifyList(x, list(chromosome = "2"))), "coordinate")
  expect_error(read_gene(modifyList(x, list(window_end = 4L))), "coordinate")
  expect_error(read_gene(modifyList(x, list(window_start = 2L))), "coordinate")
  expect_error(read_gene(modifyList(x, list(n_positions = 4L))), "position")
  expect_error(read_gene(modifyList(x, list(matrix = "gs://unresolved/input"))), "localization")
  writeLines(c("A.1", "001.20", "100.10", "NA"), x$sample_order)
  expect_error(read_gene(x), "order")
})

test_that("invalid counts, coordinates and missing rows cannot enter the model", {
  x <- fixture()
  bad <- function(header, row) {
    con <- gzfile(x$matrix, "wt")
    writeLines(c(header, row), con)
    close(con)
    read_gene(x)
  }
  h <- "Sample_ID,chr1:1,chr1:3,chr1:4"
  expect_error(bad(h, "NA,0,-1,5"), "count")
  expect_error(bad(h, "NA,0,1,5,"), "count")
  expect_error(bad(h, "NA,0,1,5"), "row")
  expect_error(bad("Sample_ID,chr1:1,chr1:4,chr1:4", "NA,2,2,0"), "coordinate")
})


test_that("usage stays in manifest order and failed fits cannot become output", {
  x <- fixture()
  gene <- read_gene(x)
  ids <- c("NA", "100.10", "A.1")
  coords <- c("boundary_left", "chr1:1", "chr1:3", "chr1:4", "boundary_right")
  labels <- c("factor_1", "factor_2")
  fit <- list(samples = ids, coords = coords, elbo = -42,
              EL = matrix(c(.1, .3, .5, .9, .7, .5), 3, dimnames = list(ids, labels)),
              EF_smooth = matrix(.2, 5, 2, dimnames = list(coords, labels)))
  usage <- checked_usage(fit, gene, x$k)
  expect_identical(usage$Sample_ID, gene$samples)
  expect_equal(usage$factor_1, c(.1, NA, .3, .5))
  expect_error(checked_usage(NULL, gene, x$k), "fit")
  expect_error(checked_usage(fit, gene, 3L), "fit")
  mismatch <- fit
  mismatch$EL <- mismatch$EL[3:1, ]
  expect_error(checked_usage(mismatch, gene, x$k), "fit")
  mismatch <- fit
  mismatch$EL[1, 1] <- 0.8
  expect_error(checked_usage(mismatch, gene, x$k), "fit")
  fit$EF_smooth[1, 1] <- Inf
  expect_error(checked_usage(fit, gene, x$k), "fit")
  fit$EF_smooth[1, 1] <- -.2
  expect_error(checked_usage(fit, gene, x$k), "fit")
})
