# The image includes the solver and its runtime dependencies. Use only these packages.
source(file.path(Sys.getenv("TORINO_HOME", "/opt/torino"), "fit_gene.R"))

# Include both exact cutoffs that the original study script skipped.
sizes <- c(15000L, 15001L, 59999L, 60000L, 60001L, 999999L, 1000000L, 1000001L)
stopifnot(identical(vapply(sizes, adaptive_bin_width, integer(1)), c(1L, 3L, 3L, 3L, 9L, 9L, 9L, 30L)))

# A masked gap in the first bin and four leftover positions at the end.
set.seed(23)
ids <- paste0("S", 1:31)
coords <- paste0("chr21:", c(0:3, 6:60008))
x <- list(matrix = tempfile(fileext = ".csv.gz"), sample_order = tempfile(), gene_id = "WIDE.1",
          chromosome = "chr21", window_start = 0L, window_end = 60009L, n_positions = length(coords),
          n_samples = length(ids), n_eligible = 30L, min_counts = 100L, k = 2L, seed = 1L,
          filtered_counts = 0, out_dir = tempdir())
writeLines(ids, x$sample_order)
out <- gzfile(x$matrix, "wt")
writeLines(paste(c("Sample_ID", coords), collapse = ","), out)
profile <- rep(c(2, 1, 5), each = 20001L)
for (i in seq_along(ids)) {
  w <- (i - 1) / 30
  counts <- c(rpois(length(profile), w * profile + (1 - w) * rev(profile)), 1:4)
  if (i == 5L) counts[] <- 0L
  x$filtered_counts <- x$filtered_counts + sum(counts)
  writeLines(paste(c(ids[i], counts), collapse = ","), out)
}
close(out)

fit_gene(x)
obj <- readRDS(file.path(x$out_dir, "WIDE.1.rds"))
starts <- seq.int(1L, 60003L, by = 9L)
fit <- obj$torino_K2
stopifnot(identical(obj$coords_all, coords), obj$bin_width == 9L,
          identical(obj$bin_map$first_index, starts), identical(obj$bin_map$last_index, starts + 8L),
          obj$dropped_positions == 4L, identical(names(obj$dropped_counts), ids[-5]),
          all(obj$dropped_counts == 10), identical(fit$samples, ids[-5]),
          identical(fit$coords, c("boundary_left", coords[starts], "boundary_right")),
          identical(dim(fit$EF_smooth), c(6669L, 2L)))
message("Passed adaptive binning for 60,007 retained positions and 6,667 complete bins.")
