#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L || !(arguments %in% c("pca", "merge"))) {
    stop("Use test_phenotype_pc_donor_ids.R pca or merge", call. = FALSE)
}

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo_root <- normalizePath(file.path(dirname(script_file), ".."))
script_dir <- file.path(repo_root, "scripts", "common")
work_dir <- tempfile("phenotype-pc-donor-ids-")
dir.create(work_dir)

assert_equal <- function(actual, expected, message) {
    if (!identical(actual, expected)) stop(message, call. = FALSE)
}

run_script <- function(script, arguments, expected_error = NULL) {
    output <- suppressWarnings(system2(
        "Rscript", c(shQuote(script), shQuote(arguments)),
        stdout = TRUE, stderr = TRUE
    ))
    status <- attr(output, "status")
    if (!is.null(expected_error) && !is.null(status) &&
        any(grepl(expected_error, output, fixed = TRUE))) {
        return(invisible(NULL))
    }
    if (!is.null(status) || !is.null(expected_error)) {
        writeLines(output, stderr())
        stop(basename(script), " did not produce the expected exit status or error", call. = FALSE)
    }
}

check_pca <- function() {
    calculate_pcs <- Sys.getenv(
        "CALCULATE_PCS_SCRIPT", file.path(script_dir, "calculate_PCs.R")
    )
    sample_ids <- c("donorX1", "donorXX1", "X27", "00027", "27", "..1", "...", "ID", paste0("donor", 9:20))
    region <- seq_len(30L)
    values <- outer(region, seq_along(sample_ids), function(r, s) r * s + sin(r + s))
    colnames(values) <- sample_ids
    bed <- data.frame(
        "#chr" = "chr1", start = region - 1L, end = region, phenotype_id = paste0("r", region),
        values, check.names = FALSE
    )
    bed_path <- file.path(work_dir, "phenotypes.bed")
    prefix <- file.path(work_dir, "results")
    readr::write_tsv(bed, bed_path)
    run_pca <- function(path, output, expected_error = NULL) {
        run_script(calculate_pcs, c(
            "--bed_file", path, "--output_prefix", output, "--output_suffix", ".scaled"
        ), expected_error)
    }
    run_pca(bed_path, prefix)
    read_pcs <- function(suffix) {
        readr::read_tsv(
            paste0(prefix, "_phenotype_PCs.scaled", suffix, ".tsv"),
            col_types = readr::cols(ID = readr::col_character())
        )
    }
    selected <- read_pcs("")
    complete <- read_pcs(".all")
    assert_equal(selected$ID, sample_ids, "Selected PC output changed the BED sample IDs")
    assert_equal(complete$ID, sample_ids, "Complete PC output changed the BED sample IDs")
    if (is.null(selected$PC1)) stop("Selected output must contain PC1", call. = FALSE)
    assert_equal(selected$PC1, complete$PC1, "Selected and complete output disagree for PC1")
    reference <- stats::prcomp(t(values))$x[, 1]
    orientation <- sign(sum(reference * complete$PC1))
    if (!isTRUE(all.equal(orientation * complete$PC1, unname(reference), tolerance = 1e-9))) {
        stop("PC1 scores do not match the BED samples", call. = FALSE)
    }

    invalid_path <- file.path(work_dir, "invalid.bed")
    invalid_prefix <- file.path(work_dir, "invalid")
    data_lines <- readLines(bed_path)[-1L]
    for (invalid_name in c(sample_ids[1L], "")) {
        header <- names(bed)
        header[6L] <- invalid_name
        writeLines(c(paste(header, collapse = "\t"), data_lines), invalid_path)
        run_pca(invalid_path, invalid_prefix, "BED column names must be nonempty and unique")
        if (file.exists(paste0(invalid_prefix, "_phenotype_PCs.scaled.tsv"))) {
            stop("Invalid BED header produced a selected PC output", call. = FALSE)
        }
    }
}

check_merge <- function() {
    merge_covariates <- Sys.getenv(
        "MERGE_COVARIATES_SCRIPT", file.path(script_dir, "MergeCovariates.R")
    )
    additional_path <- file.path(work_dir, "additional.tsv")
    molecular_path <- file.path(work_dir, "pc.tsv")
    prefix <- file.path(work_dir, "merged")
    for (ids in list(c("00027", "27", "00028"), c("ID", "..1", "..."))) {
        age <- c(27, 37, 28)
        pc <- c(0.25, -0.5, 0.125)
        readr::write_tsv(data.frame(sample_id = rev(ids), age = rev(age)), additional_path)
        readr::write_tsv(data.frame(ID = ids, PC1 = pc), molecular_path)
        run_script(merge_covariates, c(
            "--GenotypePCs", additional_path, "--MolecularPCs", molecular_path,
            "--OutputPrefix", prefix
        ))
        merged <- readr::read_tsv(
            paste0(prefix, "_QTL_covariates.tsv"), name_repair = "minimal", show_col_types = FALSE
        )
        merged_ids <- names(merged)[-1L]
        assert_equal(sort(merged_ids), sort(ids), "Covariate merge changed the sample IDs")
        assert_equal(merged[[1L]], c("age", "PC1"), "Unexpected covariate output rows")
        for (index in seq_along(ids)) {
            merged_column <- match(ids[[index]], merged_ids) + 1L
            assert_equal(merged[[merged_column]], c(age[[index]], pc[[index]]),
                         paste("Covariates changed for", ids[[index]]))
        }
    }
}

tryCatch({
    switch(arguments, pca = check_pca(), merge = check_merge())
    message("Sample ID checks passed for ", arguments)
}, finally = unlink(work_dir, recursive = TRUE))
