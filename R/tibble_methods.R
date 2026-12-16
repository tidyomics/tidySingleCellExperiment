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
    df <- convert_coldata_to_tibble(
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

#' Convert a single colData column to a tibble-compatible vector or list
#'
#' Avoids `S4Vectors::as.data.frame()`, which is slow on `CompressedList`
#' columns (e.g., TCR `SplitDataFrameList`) and flattens nested `DataFrame`s.
#'
#' @keywords internal
#'
#' @importFrom methods is
#' @importFrom vctrs vec_chop
#' @importFrom S4Vectors elementNROWS
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#'
#' @param column A single column extracted from a `colData` `DFrame`.
#' @param .name_repair Name repair strategy passed to `as_tibble()`.
#'
#' @return A base vector, matrix, list, or `tibble` suitable as a tibble column.
#'
#' @noRd
convert_coldata_column_to_tibble_column <- function(column, .name_repair = "check_unique") {
    # Base R vectors, factors, lists, matrices, and data.frames pass through
    if (!isS4(column)) return(column)

    # Preserve nested DataFrames as nested tibbles rather than flattening them
    if (is(column, "DataFrame")) {
        return(convert_coldata_to_tibble(column, .name_repair = .name_repair))
    }

    # CompressedList (SplitDataFrameList, CharacterList, GRangesList, ...):
    # convert the flat unlisted data once, then split by element length to
    # avoid allocating one S4 object per cell via as.list().
    if (is(column, "CompressedList")) {
        flat <- convert_coldata_column_to_tibble_column(
            unlist(column, use.names = FALSE),
            .name_repair = .name_repair
        )
        out <- vec_chop(flat, sizes = elementNROWS(column))
        return(setNames(out, names(column)))
    }

    # Uncompressed Bioconductor List (e.g. SimpleList)
    if (is(column, "SimpleList")) return(as.list(column))

    # 2D S4 matrices (e.g. sparse Matrix), which as.data.frame() rejects
    if (length(dim(column)) == 2L) return(as.matrix(column))

    # Other S4 vectors (e.g. Rle, DNAStringSet, GRanges, IRanges):
    # drop row names to avoid duplicate-name errors (e.g. named GRanges),
    # unwrap 1-column data frames to vectors, and keep multi-column ones as tibbles.
    df <- as.data.frame(column, row.names = NULL)
    if (ncol(df) == 1L) df[[1L]] else as_tibble(df, .name_repair = .name_repair)
}

#' Convert colData (DFrame) directly to a tibble
#'
#' Converts each `colData` column without routing through
#' `S4Vectors::as.data.frame()` and optionally prepends cell IDs.
#'
#' @keywords internal
#'
#' @importFrom stats setNames
#' @importFrom tibble as_tibble new_tibble
#'
#' @param col_data A Bioconductor `DFrame`/`DataFrame` (typically `colData(x)`).
#' @param cell_col Optional column name for cell IDs (`rownames(col_data)`).
#' @param .name_repair Name repair strategy passed to `as_tibble()`.
#'
#' @return A `tibble`.
#'
#' @noRd
convert_coldata_to_tibble <- function(col_data, cell_col = NULL, .name_repair = "check_unique") {
    cols <- lapply(
        as.list(col_data),
        convert_coldata_column_to_tibble_column,
        .name_repair = .name_repair
    )

    # Prepend cell IDs unless colData already has a column with that name
    if (!is.null(cell_col) && !(cell_col %in% names(cols))) {
        rn <- rownames(col_data)
        if (is.null(rn)) rn <- as.character(seq_len(nrow(col_data)))
        cols <- c(setNames(list(rn), cell_col), cols)
    }

    # Preserve row count when col_data has 0 columns (e.g. an empty nested DataFrame)
    if (length(cols) == 0L) return(new_tibble(list(), nrow = nrow(col_data)))
    as_tibble(cols, .name_repair = .name_repair)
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
