test_that("as_tibble() matches legacy output on standard flat SingleCellExperiment", {
    data(pbmc_small)

    tbl <- as_tibble(pbmc_small)
    expect_s3_class(tbl, "tbl_df")
    expect_equal(nrow(tbl), ncol(pbmc_small))
    expect_equal(tbl$.cell, colnames(pbmc_small))
    expect_equal(tbl$nFeature_RNA, pbmc_small$nFeature_RNA)
    expect_equal(tbl$groups, pbmc_small$groups)
    expect_true(all(c("PC_1", "tSNE_1") %in% colnames(tbl)))
})

test_that("as_tibble() preserves nested List, SplitDataFrameList, DFrame, and Rle columns", {
    data(pbmc_small)
    sce <- pbmc_small[, 1:10]

    # Simulated TCR-like CharacterList, SplitDataFrameList, nested DFrame, and Rle
    tcr_cdr3 <- IRanges::CharacterList(lapply(seq_len(ncol(sce)), function(i) {
        c(paste0("CASS", i, "A"), paste0("CASS", i, "B"))
    }))
    tcr_df_list <- IRanges::SplitDataFrameList(lapply(seq_len(ncol(sce)), function(i) {
        if (i == 3L) {
            S4Vectors::DataFrame(cdr3 = character(0), v_gene = character(0))
        } else {
            S4Vectors::DataFrame(cdr3 = paste0("CASS", i), v_gene = paste0("TRBV", i))
        }
    }))
    nested_df <- S4Vectors::DataFrame(
        chain = rep("TRB", ncol(sce)),
        clonotype = seq_len(ncol(sce))
    )
    rle_col <- S4Vectors::Rle(rep(c("A", "B"), each = 5))

    colData(sce)$tcr_cdr3 <- tcr_cdr3
    colData(sce)$tcr_table <- tcr_df_list
    colData(sce)$tcr_nested <- nested_df
    colData(sce)$rle_group <- rle_col

    tbl <- as_tibble(sce)
    expect_s3_class(tbl, "tbl_df")
    expect_equal(nrow(tbl), 10)

    # CharacterList becomes a base list-column
    expect_type(tbl$tcr_cdr3, "list")
    expect_equal(tbl$tcr_cdr3[[1]], c("CASS1A", "CASS1B"))

    # SplitDataFrameList becomes a base list-column of tibbles (including empty entries)
    expect_type(tbl$tcr_table, "list")
    expect_s3_class(tbl$tcr_table[[2]], "tbl_df")
    expect_equal(tbl$tcr_table[[2]]$cdr3, "CASS2")
    expect_s3_class(tbl$tcr_table[[3]], "tbl_df")
    expect_equal(nrow(tbl$tcr_table[[3]]), 0L)

    # Nested DFrame is preserved as a nested tibble (not flattened with dotted names)
    expect_s3_class(tbl$tcr_nested, "tbl_df")
    expect_equal(colnames(tbl$tcr_nested), c("chain", "clonotype"))
    expect_equal(tbl$tcr_nested$clonotype, seq_len(10))

    # Rle converts cleanly to an atomic vector
    expect_equal(tbl$rle_group, rep(c("A", "B"), each = 5))
})

test_that("as_tibble() handles 0-column colData and unnamed cells", {
    mtx <- matrix(1:12, nrow = 3, ncol = 4, dimnames = list(paste0("g", 1:3), paste0("c", 1:4)))
    sce_empty_cd <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mtx))
    tbl_empty <- as_tibble(sce_empty_cd)
    expect_s3_class(tbl_empty, "tbl_df")
    expect_equal(colnames(tbl_empty), ".cell")
    expect_equal(tbl_empty$.cell, paste0("c", 1:4))

    mtx_unnamed <- matrix(1:12, nrow = 3, ncol = 4)
    sce_unnamed <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = mtx_unnamed))
    tbl_unnamed <- as_tibble(sce_unnamed)
    expect_s3_class(tbl_unnamed, "tbl_df")
    expect_equal(tbl_unnamed$.cell, as.character(1:4))
})

test_that("as_tibble() handles 0-cell SCE, existing .cell colData, and GRanges columns", {
    data(pbmc_small)

    # Zero-cell SCE
    tbl_zero <- as_tibble(pbmc_small[, 0])
    expect_s3_class(tbl_zero, "tbl_df")
    expect_equal(nrow(tbl_zero), 0)

    # Existing .cell column in colData does not trigger duplicate name error
    sce_dup <- pbmc_small[, 1:5]
    colData(sce_dup)[[".cell"]] <- colnames(sce_dup)
    tbl_dup <- as_tibble(sce_dup)
    expect_s3_class(tbl_dup, "tbl_df")
    expect_equal(tbl_dup$.cell, colnames(sce_dup))

    # GRanges S4 column (including duplicate names) converts cleanly to nested tibble
    sce_gr <- pbmc_small[, 1:5]
    gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1:5, width = 10))
    names(gr) <- rep("dup", 5)
    colData(sce_gr)$region <- gr
    tbl_gr <- as_tibble(sce_gr)
    expect_s3_class(tbl_gr, "tbl_df")
    expect_s3_class(tbl_gr$region, "tbl_df")
    expect_true(all(c("seqnames", "start", "end") %in% colnames(tbl_gr$region)))

    # Factor Rle preserves factor levels
    sce_rle <- pbmc_small[, 1:5]
    colData(sce_rle)$rle_fct <- S4Vectors::Rle(factor(c("a", "a", "b", "b", "a")))
    tbl_rle <- as_tibble(sce_rle)
    expect_s3_class(tbl_rle$rle_fct, "factor")
    expect_equal(levels(tbl_rle$rle_fct), c("a", "b"))

    # 2D sparse S4 matrix inside colData preserves row count
    sce_sm <- pbmc_small[, 1:5]
    colData(sce_sm)$scores <- Matrix::Matrix(seq_len(10), nrow = 5, ncol = 2, sparse = TRUE)
    tbl_sm <- as_tibble(sce_sm)
    expect_s3_class(tbl_sm, "tbl_df")
    expect_equal(nrow(tbl_sm), 5)
    expect_equal(dim(tbl_sm$scores), c(5L, 2L))
})
