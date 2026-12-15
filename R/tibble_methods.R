#' @name as_tibble
#' @rdname as_tibble
#' @inherit tibble::as_tibble
#' @return `tibble`
#' 
#' @examples
#' data(pbmc_small)
#' pbmc_small |> as_tibble()
#' 
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#' 
#' Wickham H, Averick M, Bryan J, Chang W, McGowan LD, François R, et al. Welcome to the tidyverse. Journal of Open Source Software. 2019;4(43):1686. https://doi.org/10.21105/joss.01686
#' 
#' @importFrom tibble as_tibble
#' @importFrom pkgconfig get_config
#' @importFrom SummarizedExperiment colData
#' @export
as_tibble.SingleCellExperiment <- function(x, ...,
    .name_repair=c("check_unique", "unique", "universal", "minimal"),
    rownames=pkgconfig::get_config("tibble::rownames", NULL)) {
    df <- coldata_to_tibble(
        colData(x),
        cell_col = c_(x)$name,
        .name_repair = .name_repair
    )
    # Attach reduced dimensions only if 
    # there are any and for special datasets
    if (length(reducedDims(x))) {
        fd <- special_datasets_to_tibble(x, ...)
        df <- bind_cols(df, fd)
    }
    return(df)
}

# Convert a single colData column to a tibble-compatible vector or list.
# Avoids S4Vectors::as.data.frame(), which is slow on CompressedList columns
# (e.g. TCR SplitDataFrameList) and flattens nested DataFrames.
coldata_col_to_tibble_col <- function(col, .name_repair = "check_unique") {
    # Base R vectors, factors, lists, matrices, and data.frames pass through
    if (!isS4(col)) return(col)

    # Preserve nested DataFrames as nested tibbles rather than flattening them
    if (methods::is(col, "DataFrame")) {
        return(coldata_to_tibble(col, .name_repair = .name_repair))
    }

    # CompressedList (SplitDataFrameList, CharacterList, GRangesList, ...):
    # convert the flat unlisted data once, then split by element length to
    # avoid allocating one S4 object per cell via as.list().
    if (methods::is(col, "CompressedList")) {
        flat <- coldata_col_to_tibble_col(
            unlist(col, use.names = FALSE),
            .name_repair = .name_repair
        )
        out <- vctrs::vec_chop(flat, sizes = S4Vectors::elementNROWS(col))
        return(stats::setNames(out, names(col)))
    }

    # Uncompressed Bioconductor List (e.g. SimpleList)
    if (methods::is(col, "SimpleList")) return(as.list(col))

    # 2D S4 matrices (e.g. sparse Matrix), which as.data.frame() rejects
    if (length(dim(col)) == 2L) return(as.matrix(col))

    # Other S4 vectors (e.g. Rle, DNAStringSet, GRanges, IRanges):
    # drop row names to avoid duplicate-name errors (e.g. named GRanges),
    # unwrap 1-column data frames to vectors, and keep multi-column ones as tibbles.
    df <- as.data.frame(col, row.names = NULL)
    if (ncol(df) == 1L) df[[1L]] else tibble::as_tibble(df, .name_repair = .name_repair)
}

# Convert colData (DFrame) directly to a tibble without S4Vectors::as.data.frame().
coldata_to_tibble <- function(cd, cell_col = NULL, .name_repair = "check_unique") {
    cols <- lapply(as.list(cd), coldata_col_to_tibble_col, .name_repair = .name_repair)

    # Prepend cell IDs unless colData already has a column with that name
    if (!is.null(cell_col) && !(cell_col %in% names(cols))) {
        rn <- rownames(cd)
        if (is.null(rn)) rn <- as.character(seq_len(nrow(cd)))
        cols <- c(stats::setNames(list(rn), cell_col), cols)
    }

    # Preserve row count when cd has 0 columns (e.g. an empty nested DataFrame)
    if (length(cols) == 0L) return(tibble::new_tibble(list(), nrow = nrow(cd)))
    tibble::as_tibble(cols, .name_repair = .name_repair)
}

#' @name glimpse
#' @rdname glimpse
#' @inherit pillar::glimpse
#'
#' @examples
#' data(pbmc_small)
#' pbmc_small |> glimpse()
#' 
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#' 
#' Wickham H, Averick M, Bryan J, Chang W, McGowan LD, François R, et al. Welcome to the tidyverse. Journal of Open Source Software. 2019;4(43):1686. https://doi.org/10.21105/joss.01686
#' 
#' @importFrom tibble glimpse
#' @export
glimpse.tidySingleCellExperiment <- function(x, width=NULL, ...){
    x %>%
        as_tibble() %>%
        tibble::glimpse(width=width, ...)
}
