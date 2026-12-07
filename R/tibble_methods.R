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
# Convert a Bioconductor DFrame/DataFrame to a tibble without routing nested
# List or DFrame columns through S4Vectors::as.data.frame().
coldata_to_tibble <- function(cd, cell_col = NULL, .name_repair = "check_unique") {
    n_rows <- nrow(cd)
    cols <- lapply(as.list(cd), function(col) {
        if (methods::is(col, "DFrame") || methods::is(col, "DataFrame")) {
            coldata_to_tibble(col, cell_col = NULL, .name_repair = .name_repair)
        } else if (methods::is(col, "SplitDataFrameList")) {
            if (length(col) == 0L) {
                list()
            } else {
                tryCatch({
                    flat <- unlist(col, use.names = FALSE)
                    flat_tbl <- coldata_to_tibble(flat, cell_col = NULL, .name_repair = .name_repair)
                    out <- vctrs::vec_chop(flat_tbl, sizes = S4Vectors::elementNROWS(col))
                    if (!is.null(names(col))) {
                        names(out) <- names(col)
                    }
                    out
                }, error = function(e) as.list(col))
            }
        } else if (methods::is(col, "List")) {
            tryCatch(
                as.list(col),
                error = function(e) tibble::as_tibble(as.data.frame(col), .name_repair = .name_repair)
            )
        } else if (methods::is(col, "Rle")) {
            as.vector(col)
        } else if (isS4(col) && !vctrs::vec_is(col)) {
            if (length(dim(col)) == 2L) {
                as.matrix(col)
            } else {
                tryCatch(
                    tibble::as_tibble(as.data.frame(col), .name_repair = .name_repair),
                    error = function(e) as.list(col)
                )
            }
        } else {
            col
        }
    })

    if (!is.null(cell_col) && !(cell_col %in% names(cols))) {
        rn <- rownames(cd)
        if (is.null(rn)) {
            rn <- as.character(seq_len(n_rows))
        }
        cols <- c(stats::setNames(list(rn), cell_col), cols)
    }

    if (length(cols) == 0L) {
        return(tibble::new_tibble(list(), nrow = n_rows))
    }

    tibble::as_tibble(cols, .name_repair = .name_repair)
}

#' @importFrom tibble as_tibble
#' @importFrom pkgconfig get_config
#' @importFrom SummarizedExperiment colData
#' @export
as_tibble.SingleCellExperiment <- function(x, ...,
    .name_repair=c("check_unique", "unique", "universal", "minimal"),
    rownames=pkgconfig::get_config("tibble::rownames", NULL)) {
    if (is.character(.name_repair) && length(.name_repair) > 1L) {
        .name_repair <- .name_repair[[1L]]
    }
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
