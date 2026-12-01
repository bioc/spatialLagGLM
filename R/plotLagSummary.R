## Provenance: Gemini (original), Claude (revision). See inst/PROVENANCE.md.
#' Summary Plot of Spatial Lag Results
#'
#' Plots the effect size against the absolute statistic for every gene and
#' labels the \code{top} genes with the largest absolute statistic. The
#' statistics are not calibrated (see \code{\link{spatialLagGLM}}), so no
#' significance categories or thresholds are drawn: use the plot to rank genes.
#'
#' @param se A \code{SpatialExperiment} analysed with
#'     \code{\link{spatialLagGLM}}.
#' @param top A single non-negative whole number: how many top-ranked genes to
#'     label.
#' @return A ggplot2 object.
#' @export
#' @importFrom SummarizedExperiment rowData
#' @examples
#' se <- makeMockSpatial()
#' analyzed <- spatialLagGLM(se, design = ~condition, radius = 2.5)
#' plotLagSummary(analyzed)
plotLagSummary <- function(se, top = 10L) {
    .checkSpatialExperiment(se)
    if (!is.numeric(top) || length(top) != 1L || is.na(top) || top < 0 ||
        top != round(top)) {
        stop("'top' must be a single non-negative whole number.",
            call. = FALSE
        )
    }
    res_df <- as.data.frame(SummarizedExperiment::rowData(se))
    if (!all(c("spatial_effect_size", "spatial_statistic") %in%
        colnames(res_df))) {
        stop("Run spatialLagGLM() first.", call. = FALSE)
    }
    res_df$Gene <- rownames(res_df)
    res_df <- res_df[!is.na(res_df$spatial_statistic), , drop = FALSE]
    res_df$AbsStatistic <- abs(res_df$spatial_statistic)
    ordered <- res_df[order(-res_df$AbsStatistic), , drop = FALSE]
    labelled <- ordered[seq_len(min(top, nrow(ordered))), , drop = FALSE]

    p <- ggplot2::ggplot(
        res_df,
        ggplot2::aes(x = spatial_effect_size, y = AbsStatistic)
    ) +
        ggplot2::geom_point(alpha = 0.7, size = 1.8, color = "grey40")
    if (nrow(labelled) > 0L) {
        p <- p +
            ggplot2::geom_point(
                data = labelled, color = "firebrick3", size = 2.2
            ) +
            ggplot2::geom_text(
                data = labelled, ggplot2::aes(label = Gene),
                vjust = -0.8, size = 3, check_overlap = TRUE
            )
    }
    p + ggplot2::labs(
        title = "Spatial lag results (for ranking only)",
        subtitle = "Statistics are not calibrated: no significance is implied.",
        x = "Spatial effect size", y = "|Statistic|"
    ) + ggplot2::theme_classic()
}
