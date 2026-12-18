#!/usr/bin/env Rscript

# Use Torino's auto rule on the retained columns. It also bins matrices with
# exactly 60,000 and 1,000,000 columns, which the study script skipped.
adaptive_bin_width <- function(n_positions) {
  as.integer(torino::choose_merge_n(n_positions))
}

# Step 3 emits plain comma-separated fields. Read one sample at a time so that
# wide genes do not require one readr column object per genomic position.
read_gene <- function(opt) {
  paths <- c(opt$sample_order, opt$matrix)
  if (any(grepl("://", paths, fixed = TRUE) | file.access(paths, 4) != 0 | dir.exists(paths))) {
    stop("File localization failed. Supply readable local files.")
  }
  samples <- readLines(opt$sample_order)
  if (length(samples) != opt$n_samples || anyDuplicated(samples) ||
      !all(grepl("^[A-Za-z0-9_][A-Za-z0-9_.-]*$", samples))) stop("Invalid sample order")

  con <- gzfile(opt$matrix, "rt")
  on.exit(close(con))
  header <- readLines(con, n = 1L)
  if (!length(header) || endsWith(header, ",")) stop("Missing position labels")
  fields <- strsplit(header, ",", fixed = TRUE)[[1]]
  coords <- fields[-1L]
  if (fields[1] != "Sample_ID" || length(coords) != opt$n_positions) stop("Invalid position count")
  prefix <- paste0(if (startsWith(opt$chromosome, "chr")) "" else "chr", opt$chromosome, ":")
  positions <- substring(coords, nchar(prefix) + 1L)
  if (!all(startsWith(coords, prefix) & grepl("^[0-9]+$", positions)) ||
      any(diff(as.numeric(positions)) <= 0) ||
      as.numeric(positions[1L]) < opt$window_start ||
      as.numeric(positions[opt$n_positions]) >= opt$window_end) {
    stop("Invalid or unordered genomic coordinates")
  }

  # Group consecutive retained columns. The genomic labels may have gaps.
  width <- adaptive_bin_width(length(coords))
  n_bins <- length(coords) %/% width
  last <- seq_len(n_bins) * width
  bin_map <- tibble::tibble(first_index = last - width + 1L, last_index = last)
  counts <- matrix(0, nrow = opt$n_eligible, ncol = n_bins)
  dropped_counts <- numeric(opt$n_eligible)
  eligible <- logical(length(samples))
  total <- 0
  kept <- 0L
  for (i in seq_along(samples)) {
    line <- readLines(con, n = 1L)
    if (!length(line)) stop("Missing matrix row ", i)
    row <- strsplit(line, ",", fixed = TRUE)[[1]]
    if (!identical(row[1], samples[i])) stop("Sample order mismatch at row ", i)
    cells <- row[-1L]
    if (length(cells) != opt$n_positions || endsWith(line, ",") ||
        !all(grepl("^[0-9]+$", cells))) stop("Invalid count at row ", i)
    values <- as.numeric(cells)
    depth <- sum(values)
    if (!is.finite(depth) || depth > .Machine$integer.max) stop("Count exceeds Torino library size limit")
    total <- total + depth
    if (depth >= opt$min_counts) {
      kept <- kept + 1L
      if (kept > opt$n_eligible) stop("More eligible samples than expected. Check min_counts.")
      eligible[i] <- TRUE
      # As in Torino, apply min_counts before dropping a partial final bin.
      # Sum one sample at a time to avoid storing the full unbinned matrix.
      if (width == 1L) {
        counts[kept, ] <- values
      } else {
        bins <- colSums(matrix(values[seq_len(n_bins * width)], nrow = width))
        counts[kept, ] <- bins
        dropped_counts[kept] <- depth - sum(bins)
      }
    }
  }
  if (length(readLines(con, n = 1L))) stop("Unexpected extra matrix row")
  if (kept != opt$n_eligible) stop("Fewer eligible samples than expected. Check min_counts.")
  if (total != opt$filtered_counts) stop("Matrix total differs from filtered_counts")
  dimnames(counts) <- list(samples[eligible], coords[bin_map$first_index])
  names(dropped_counts) <- samples[eligible]
  list(samples = samples, counts = counts, coords_all = coords, bin_width = width,
       bin_map = bin_map, dropped_counts = dropped_counts)
}

prepare_gene_counts <- function(gene) {
  # Eligibility and binning are complete. Only add Torino's seeded boundary columns.
  prepared <- torino::prepare_counts(gene$counts, min_counts = 0L, n = 1L)
  colnames(prepared) <- c("boundary_left", colnames(gene$counts), "boundary_right")
  if (any(rowSums(prepared) > .Machine$integer.max)) stop("Library size overflow")
  prepared
}

# Torino returns NULL on some solver errors. Verify both axes before export.
checked_usage <- function(fit, gene, k) {
  ids <- rownames(gene$counts)
  coords <- c("boundary_left", colnames(gene$counts), "boundary_right")
  valid <- function(x, rows) {
    is.matrix(x) && is.numeric(x) && identical(rownames(x), rows) &&
      identical(colnames(x), paste0("factor_", seq_len(k))) &&
      all(is.finite(x)) && all(x >= 0)
  }
  if (is.null(fit) || !identical(fit$samples, ids) || !identical(fit$coords, coords) ||
      !valid(fit$EL, ids) || !valid(fit$EF_smooth, coords) ||
      any(abs(rowSums(fit$EL) - 1) > 1e-7) ||
      !length(fit$elbo) || any(!is.finite(fit$elbo))) {
    stop("Invalid or missing Torino fit")
  }
  tibble::tibble(Sample_ID = gene$samples) |>
    dplyr::left_join(tibble::as_tibble(fit$EL, rownames = "Sample_ID"), by = "Sample_ID")
}

fit_gene <- function(opt) {
  gene <- read_gene(opt)
  prepared <- prepare_gene_counts(gene)
  n_bins <- ncol(gene$counts)
  dropped_positions <- opt$n_positions %% gene$bin_width
  message("Fitting ", opt$gene_id, " with ", nrow(prepared), " samples, K=", opt$k,
          ", bin width=", gene$bin_width, ", bins=", n_bins)
  reached_limit <- FALSE
  start <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(
    torino::torino_factorization(prepared, K = opt$k, seed = opt$seed),
    message = function(m) {
      if (grepl("Reached maximum iterations", conditionMessage(m), fixed = TRUE)) {
        reached_limit <<- TRUE
      }
    }
  )
  solver_seconds <- proc.time()[["elapsed"]] - start
  usage <- checked_usage(fit, gene, opt$k)
  result <- list(
    gene = opt$gene_id, coords_all = gene$coords_all, sample_order = gene$samples,
    k = opt$k, seed = opt$seed, min_counts = opt$min_counts,
    bin_width = gene$bin_width, bin_map = gene$bin_map,
    dropped_positions = dropped_positions, dropped_counts = gene$dropped_counts,
    iteration_limit = reached_limit, torino_version = as.character(packageVersion("torino"))
  )
  result[[paste0("torino_K", opt$k)]] <- fit
  prefix <- file.path(opt$out_dir, opt$gene_id)
  saveRDS(result, paste0(prefix, ".rds"))
  readr::write_tsv(usage, paste0(prefix, ".usage.tsv"), na = "NA")
  # One R process handles one gene. Its elapsed time includes package loading and output.
  message(sprintf(
    paste("stage=FactorizeGenes gene_id=%s n_samples=%d n_eligible=%d n_positions=%d",
          "bin_width=%d n_bins=%d dropped_positions=%d dropped_counts=%.0f",
          "k=%d seed=%d solver_seconds=%.3f gene_seconds=%.3f iteration_limit=%s"),
    opt$gene_id, opt$n_samples, opt$n_eligible, opt$n_positions,
    gene$bin_width, n_bins, dropped_positions, sum(gene$dropped_counts),
    opt$k, opt$seed, solver_seconds, proc.time()[["elapsed"]], reached_limit
  ))
}

if (sys.nframe() == 0L) {
  strings <- c("matrix", "sample-order", "gene-id", "chromosome", "out-dir")
  ints <- c("window-start", "window-end", "n-positions", "n-samples", "n-eligible", "min-counts", "k", "seed")
  options <- c(
    lapply(strings, function(name) optparse::make_option(paste0("--", name), type = "character")),
    lapply(ints, function(name) optparse::make_option(paste0("--", name), type = "integer")),
    list(optparse::make_option("--filtered-counts", type = "double"))
  )
  opt <- optparse::parse_args(optparse::OptionParser(option_list = options),
                             convert_hyphens_to_underscores = TRUE)
  required <- chartr("-", "_", c(strings, ints, "filtered-counts"))
  if (!all(required %in% names(opt)) || anyNA(unlist(opt[required])) ||
      !grepl("^[A-Za-z0-9_][A-Za-z0-9_.-]*$", opt$gene_id) ||
      min(opt$n_positions, opt$n_samples, opt$n_eligible, opt$min_counts, opt$k) < 1 ||
      opt$n_eligible > opt$n_samples || opt$seed < 0) stop("Invalid gene fit arguments")
  fit_gene(opt)
}
