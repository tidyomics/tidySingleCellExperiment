test_that("aggregate_cells reports duplicate feature names", {
    data(pbmc_small)
    duplicate_names <- pbmc_small
    rownames(duplicate_names)[2] <- rownames(duplicate_names)[1]
    expect_error(
        aggregate_cells(duplicate_names, groups, assays="counts"),
        "duplicated feature names"
    )
    expect_s4_class(
        aggregate_cells(pbmc_small, groups, assays="counts"),
        "SummarizedExperiment"
    )
})
