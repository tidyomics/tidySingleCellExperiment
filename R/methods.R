#' @importFrom methods getMethod
setMethod(
    f="show",
    signature="SingleCellExperiment",
    definition=function(object) {
        opt <- getOption("restore_SingleCellExperiment_show", default=FALSE)
        if (isTRUE(opt)) {
            f <- getMethod(
                f="show",
                signature="SummarizedExperiment",
                where=asNamespace(ns="SummarizedExperiment"))
            f(object=object)
        } else { print(object) }
    }
)

setClass("tidySingleCellExperiment", contains="SingleCellExperiment")

#' @name join_features
#' @rdname join_features
#' @inherit ttservice::join_features
#' @aliases join_features,SingleCellExperiment-method
#'
#' @return A `tidySingleCellExperiment` object
#'   containing information for the specified features.
#'
#' @examples
#' data(pbmc_small)
#' pbmc_small %>% join_features(
#'   features=c("HLA-DRA", "LYZ"))
#'
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#' 
#' @importFrom magrittr "%>%"
#' @importFrom dplyr contains
#' @importFrom dplyr everything
#' @importFrom ttservice join_features
#' @importFrom stringr str_c
#' @importFrom stringr str_subset
#' @export
setMethod("join_features", "SingleCellExperiment", function(.data,
    features=NULL, all=FALSE, exclude_zeros=FALSE, shape="wide", ...) {
    # CRAN Note
    .cell <- NULL
    .feature <- NULL

    # Shape is long
    if (shape == "long") {
      
        # Suppress generic data frame creation message produced by left_join
        suppressMessages({
            .data <-
                .data %>%
                    left_join(
                        by=c_(.data)$name,
                        get_abundance_sc_long(
                            .data=.data,
                            features=features,
                            all=all,
                            exclude_zeros=exclude_zeros)) %>%
                    select(!!c_(.data)$symbol, .feature,
                        contains(".abundance"), everything())
        })
      
        # Provide data frame creation and abundance column message
        if (any(class(.data) == "tbl_df")) {
            
            abundance_columns <-
                .data %>%
                colnames() %>%
                stringr::str_subset('.abundance_')
            
            message(stringr::str_c("tidySingleCellExperiment says: join_features produces",
                " duplicate cell names to accomadate the long data format. For this reason, a data", 
                " frame is returned for independent data analysis. Assay feature abundance is", 
                " appended as ", 
                stringr::str_flatten_comma(abundance_columns, last = " and "), "."
            ))
        }
      
        .data
        
    # Shape if wide
    } else {
        .data  %>%
            left_join(
                by=c_(.data)$name,
                get_abundance_sc_wide(
                    .data=.data,
                    features=features,
                    all=all, ...))
    }
})

#' @title (DEPRECATED) tidy for `SingleCellExperiment`
#' @name tidy.SingleCellExperiment
#'
#' @param x A `SingleCellExperiment` object.
#' @param ... Additional arguments passed to `generics::tidy`. (Unused.)
#' @return A `tidySingleCellExperiment` object. (DEPRECATED - not needed anymore)
#'
#' @examples
#' data(pbmc_small)
#' pbmc_small
#'
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#'
#' @importFrom generics tidy
#' @importFrom lifecycle deprecate_warn
#' @export
tidy.SingleCellExperiment <- function(x, ...) {

    # DEPRECATE
    deprecate_warn(
        when="1.1.1",
        what="tidy()",
        details="tidySingleCellExperiment says: tidy() is not needed anymore.")

    return(x)
}

#' @name aggregate_cells
#' @rdname aggregate_cells
#' @inherit ttservice::aggregate_cells
#' @aliases aggregate_cells,SingleCellExperiment-method
#'
#' @examples
#' data(pbmc_small)
#' pbmc_small_pseudo_bulk <- pbmc_small |>
#'   aggregate_cells(.by = c(groups, ident), assays = "counts")
#'
#' @usage \S4method{aggregate_cells}{SingleCellExperiment}(.data, .sample = NULL,
#'   slot = "data", assays = NULL, aggregation_function = Matrix::rowSums,
#'   .by = NULL, ...)
#'
#' @param .by Grouping columns (tidyverse-style).
#' @param .sample \lifecycle{soft-deprecated} Use `.by` instead.
#'
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#'
#' @return A `SummarizedExperiment` object with aggregated assays,
#'   preserving `rowData` and aggregated `colData`.
#'
#' @importFrom lifecycle deprecate_soft
#' @importFrom Matrix rowSums
#' @importFrom ttservice aggregate_cells
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom SummarizedExperiment assays
#' @importFrom SummarizedExperiment assay
#' @importFrom SummarizedExperiment assayNames
#' @importFrom SummarizedExperiment assayNames<-
#' @importFrom SummarizedExperiment rowData
#' @importFrom SummarizedExperiment colData
#'
setMethod("aggregate_cells", "SingleCellExperiment", function(.data,
    .sample=NULL, slot="data", assays=NULL,
    aggregation_function=Matrix::rowSums,
    .by=NULL,
    ...) {

    # Capture the grouping columns as written by the user. enquo() follows
    # the promises through S4 dispatch, so no call-stack inspection is needed
    by_quo <- rlang::enquo(.by)
    sample_quo <- rlang::enquo(.sample)

    # S4 forwards .sample to its internal .local() wrapper as the bare symbol
    # `.sample`, so read the expression the user wrote from the method's frame
    method_frame <- parent.frame()
    if (identical(rlang::quo_get_expr(sample_quo), quote(.sample))) {
        sample_expr <- eval(quote(substitute(.sample)), method_frame)
        sample_quo <- rlang::new_quosure(sample_expr, method_frame)
    }

    # The environment aggregate_cells() was called from; lifecycle uses it to
    # decide whether the deprecated call comes from the user. The number of
    # frames between here and the user varies (S4 dispatch, testthat), so find
    # the frame of the aggregate_cells() generic and take its caller
    user_env <- parent.frame()
    for (frame_id in rev(seq_len(sys.nframe()))) {
        frame_function <- sys.function(frame_id)
        if (methods::is(frame_function, "standardGeneric") &&
            identical(frame_function@generic[[1L]], "aggregate_cells")) {
            user_env <- sys.frame(sys.parents()[frame_id])
            break
        }
    }

    if (!rlang::quo_is_null(by_quo)) {
        grouping_quo <- by_quo
    } else if (!rlang::quo_is_null(sample_quo)) {
        # .sample (named or positional) is the deprecated way to group
        lifecycle::deprecate_soft(
            "1.20.2",
            "aggregate_cells(.sample=)",
            "aggregate_cells(.by=)",
            user_env = user_env
        )
        grouping_quo <- sample_quo
    } else {
        stop("`.by` must be specified.", call.=FALSE)
    }

    grouping_cols <- quosure_column_names(grouping_quo)

    safe_assay_names <- get_safe_assay_names(.data)
    if (length(safe_assay_names) == 0L) {
        stop("tidySingleCellExperiment says:",
            " there are no assays in the",
            " source SingleCellExperiment.")
    }
    assayNames(.data) <- safe_assay_names

    use_assays <- if (is.null(assays)) assayNames(.data) else assays
    if (!all(use_assays %in% assayNames(.data))) {
        stop("assays not found in object", call.=FALSE)
    }

    if (!identical(aggregation_function, Matrix::rowSums)) {
        stop(
            "Only Matrix::rowSums is supported as aggregation_function.",
            call.=FALSE
        )
    }

    ids <- colData(.data)[, grouping_cols, drop=FALSE]

    check_and_install_packages("scrapper")

    aggregated_assays <- list()
    aggregated_col_data <- NULL

    for (i in seq_along(use_assays)) {
        at <- use_assays[[i]]
        agg <- scrapper::aggregateAcrossCells.se(
            .data,
            factors=ids,
            assay.type=at,
            output.prefix="",
            counts.name=if (i == 1L) "ncells" else NULL
        )
        aggregated_assays[[at]] <- assay(agg, "sums")
        if (i == 1L) {
            aggregated_col_data <- colData(agg)
        }
    }

    if (anyDuplicated(colnames(aggregated_col_data))) {
        aggregated_col_data <- aggregated_col_data[, !duplicated(colnames(aggregated_col_data)), drop=FALSE]
    }
    if ("ncells" %in% colnames(aggregated_col_data)) {
        colnames(aggregated_col_data)[colnames(aggregated_col_data) == "ncells"] <- ".aggregated_cells"
    }

    SummarizedExperiment::SummarizedExperiment(
        assays=aggregated_assays,
        rowData=rowData(.data),
        colData=aggregated_col_data
    )
})
