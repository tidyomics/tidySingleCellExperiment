\name{NEWS}
\title{News for Package \pkg{tidySingleCellExperiment}}

\section{Changes in version 1.25.2}{
\itemize{
    \item Refactored \code{aggregate_cells()} to use \code{scrapper::aggregateAcrossCells.se()} for cell aggregation.
    \item \code{aggregate_cells()} now returns a \code{SummarizedExperiment} with preserved \code{rowData} and aggregated \code{colData}.
    \item Added \code{.by} argument to \code{aggregate_cells()} for tidyverse-style grouping.
    \item Soft-deprecated \code{.sample} in \code{aggregate_cells()} in favor of \code{.by}.
    \item Added \pkg{scrapper} to Suggests.
}}

\section{Changes in version 1.20.3}{
\itemize{
    \item Sped up and fixed \code{as_tibble()} for \code{SingleCellExperiment} objects with nested \code{DataFrame}, \code{SplitDataFrameList}, \code{List}, \code{GRanges}, \code{Rle}, or sparse matrix columns in \code{colData}, avoiding slow coercion through \code{S4Vectors::as.data.frame()} and per-element S4 allocation.
    \item Added unit tests for nested \code{colData} types, existing \code{.cell} columns, and unnamed/empty \code{SingleCellExperiment} objects.
}}

\section{Changes in version 1.20.2}{
\itemize{
    \item Fixed \code{.by} grouping in \code{slice()} for \code{SingleCellExperiment} objects (properly embracing \code{.by}, exposing \code{.cell}, and subsetting by integer row indices).
    \item Added unit tests verifying \code{.by}/\code{by} grouping across \code{slice()}, \code{slice_*()}, \code{mutate()}, \code{filter()}, and \code{summarise()}.
}}

\section{Changes in version 1.19.2, Bioconductor 3.22 Release}{
\itemize{
    \item Soft deprecated \code{bind_rows()} in favor of \code{append_samples()} from ttservice.
    \item Added \code{append_samples()} method for SingleCellExperiment objects.
    \item \code{bind_rows()} is not a generic method in dplyr and may cause conflicts.
    \item Users are encouraged to use \code{append_samples()} instead.
}}

\section{Changes in version 1.4.0, Bioconductor 3.14 Release}{
\itemize{
    \item Improved sample_n, and sample_frac functions.
    \item Add join_features prefix.
    \item Dropped tidy method as never needed.
    \item Add unnest_tidySingleCellExperiment for nested data that was not produce with tidySingleCellExperiment::nest() but rather with tidyr::nest().
}}

\section{Changes in version 1.5.1, Bioconductor 3.15 Release}{
\itemize{
    \item Rely of ttservice package for shared function with tidySingleCellExperiment to avoid clash
    \item Use .cell for cell column name to avoid errors when cell column is defined by the user
}}

\section{Changes in version 1.19.2, Bioconductor 3.22 Release}{
\itemize{
    \item \strong{BREAKING CHANGE}: Changed default shape parameter in \code{join_features()} from "long" to "wide". 
    This means that \code{join_features()} now returns a SingleCellExperiment object by default instead of a tibble. 
    To get the old behavior, explicitly specify \code{shape="long"}.
}}

