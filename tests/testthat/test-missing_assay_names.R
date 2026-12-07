test_that("get_safe_assay_names handles named, unnamed, partially named, and empty assays", {
    get_safe_assay_names <- tidySingleCellExperiment:::get_safe_assay_names
    data(pbmc_small)

    # Named assays pass through without warning
    expect_silent(nms <- get_safe_assay_names(pbmc_small))
    expect_equal(nms, assayNames(pbmc_small))

    # All unnamed assays get deterministic fallback names with warning
    sce_unnamed <- SingleCellExperiment::SingleCellExperiment(
        assays = list(as.matrix(assay(pbmc_small, 1))),
        colData = colData(pbmc_small)
    )
    expect_warning(nms_unnamed <- get_safe_assay_names(sce_unnamed), "unnamed")
    expect_equal(nms_unnamed, "assay1")

    # Partially unnamed assays keep existing names and fill missing ones
    sce_partial <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            counts = as.matrix(assay(pbmc_small, 1)),
            as.matrix(assay(pbmc_small, 1)) * 2
        ),
        colData = colData(pbmc_small)
    )
    expect_warning(nms_partial <- get_safe_assay_names(sce_partial), "unnamed")
    expect_equal(nms_partial, c("counts", "assay2"))

    # Fallback name collision never renames an existing user-provided assay name
    sce_collision <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            as.matrix(assay(pbmc_small, 1)),
            assay1 = as.matrix(assay(pbmc_small, 1)) * 2
        ),
        colData = colData(pbmc_small)
    )
    expect_warning(nms_collision <- get_safe_assay_names(sce_collision), "unnamed")
    expect_equal(nms_collision, c("assay1_1", "assay1"))

    # Zero-assay SCE returns character(0) without warning
    sce_empty <- SingleCellExperiment::SingleCellExperiment(colData = colData(pbmc_small))
    expect_silent(nms_empty <- get_safe_assay_names(sce_empty))
    expect_equal(nms_empty, character(0))
})

test_that("join_features works in wide and long shapes with unnamed assays", {
    data(pbmc_small)
    sce_unnamed <- SingleCellExperiment::SingleCellExperiment(
        assays = list(as.matrix(assay(pbmc_small, 1))),
        colData = colData(pbmc_small)
    )
    feats <- rownames(sce_unnamed)[1:2]

    # Wide shape falls back to last assay index
    expect_warning(
        res_wide <- join_features(sce_unnamed, features = feats, shape = "wide"),
        "unnamed"
    )
    expect_s4_class(res_wide, "SingleCellExperiment")
    expect_true(all(feats %in% colnames(colData(res_wide))))

    # Long shape assigns fallback assay names instead of throwing an error
    expect_warning(
        res_long <- join_features(sce_unnamed, features = feats, shape = "long"),
        "unnamed"
    )
    expect_s3_class(res_long, "tbl_df")
    expect_true(".abundance_assay1" %in% colnames(res_long))

    # Zero-assay SCE gives a clear error
    sce_empty <- SingleCellExperiment::SingleCellExperiment(colData = colData(pbmc_small))
    expect_error(
        join_features(sce_empty, features = feats, shape = "long"),
        "no assays"
    )
})

test_that("aggregate_cells and print handle unnamed and partially named assays", {
    data(pbmc_small)
    sce_unnamed <- SingleCellExperiment::SingleCellExperiment(
        assays = list(as.matrix(assay(pbmc_small, 1))),
        colData = colData(pbmc_small)
    )

    expect_warning(
        agg <- aggregate_cells(sce_unnamed, .sample = groups),
        "unnamed"
    )
    expect_s4_class(agg, "SummarizedExperiment")
    expect_equal(assayNames(agg), "assay1")
    expect_equal(ncol(agg), length(unique(sce_unnamed$groups)))

    # Multiple assays with one unnamed
    sce_partial <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            counts = as.matrix(assay(pbmc_small, 1)),
            as.matrix(assay(pbmc_small, 1)) * 2
        ),
        colData = colData(pbmc_small)
    )
    expect_warning(
        agg_partial <- aggregate_cells(sce_partial, .sample = groups),
        "unnamed"
    )
    expect_s4_class(agg_partial, "SummarizedExperiment")
    expect_equal(assayNames(agg_partial), c("counts", "assay2"))

    # print() displays fallback assay names cleanly without warning
    out <- capture.output(print(sce_unnamed))
    expect_true(any(grepl("assay1", out)))
})
