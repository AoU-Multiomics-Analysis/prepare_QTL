source(file.path("..", "..", "scripts", "common", "PCOutputUtils.R"))

testthat::test_that("full output retains every rotated PC and selected is a prefix", {
    sample_ids <- c("donorX1", "donorXX1", "X27", "00027")
    rotated <- data.frame(
        PC1 = 1:4, PC2 = 5:8, PC3 = 9:12,
        row.names = sample_ids
    )
    outputs <- format_pca_outputs(rotated, n_pcs = 2)

    testthat::expect_identical(names(outputs$all), c("ID", "PC1", "PC2", "PC3"))
    testthat::expect_identical(outputs$all$ID, sample_ids)
    testthat::expect_identical(outputs$selected$ID, sample_ids)
    testthat::expect_identical(outputs$selected$PC1, rotated$PC1)
    testthat::expect_identical(names(outputs$selected), c("ID", "PC1", "PC2"))
    testthat::expect_equal(outputs$selected[, -1], outputs$all[, c("PC1", "PC2")])
})

testthat::test_that("writer creates selected and all files", {
    sample_ids <- c("00027", "27")
    rotated <- data.frame(PC1 = c(1, 2), PC2 = c(3, 4), row.names = sample_ids)
    selected_path <- tempfile(fileext = ".tsv")
    all_path <- tempfile(fileext = ".all.tsv")
    write_pca_outputs(rotated, n_pcs = 1, selected_path, all_path)

    testthat::expect_true(file.exists(selected_path))
    testthat::expect_true(file.exists(all_path))
    types <- readr::cols(ID = readr::col_character())
    selected <- readr::read_tsv(selected_path, col_types = types)
    all <- readr::read_tsv(all_path, col_types = types)
    testthat::expect_identical(names(selected), c("ID", "PC1"))
    testthat::expect_identical(names(all), c("ID", "PC1", "PC2"))
    testthat::expect_identical(selected$ID, sample_ids)
    testthat::expect_identical(all$ID, sample_ids)
})
