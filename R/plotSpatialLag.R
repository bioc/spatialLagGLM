## Provenance: Gemini (original), Claude (revision). See inst/PROVENANCE.md.
#' Plot a Gene on the Tissue Coordinates
#'
#' Plots either the raw counts of a gene or its spatial lag (the weighted mean
#' of its neighbours' normalised counts, i.e. the covariate used by
#' \code{\link{spatialLagGLM}}). With several samples, each is drawn in its
#' own panel.
#'
#' @param se A \code{SpatialExperiment} analysed with
#'     \code{\link{spatialLagGLM}} (needed only for \code{"spatial_lag"}).
#' @param gene_id A single gene name.
#' @param metric \code{"expression"} for the raw counts, or
#'     \code{"spatial_lag"} for the spatial lag.
#' @param assay.type A string naming the assay with raw counts. The default,
#'     \code{NULL}, uses the assay stored by \code{\link{spatialLagGLM}}, or
#'     \code{"counts"} if the object has not been analysed.
#' @return A ggplot2 object.
#' @export
#' @importFrom SpatialExperiment spatialCoords
#' @importFrom SummarizedExperiment assay assayNames colData rowData
#' @importFrom S4Vectors metadata
#' @examples
#' se <- makeMockSpatial()
#' analyzed <- spatialLagGLM(se, design = ~condition, radius = 2.5)
#' plotSpatialLag(analyzed, gene_id = "Gene1", metric = "expression")
#' plotSpatialLag(analyzed, gene_id = "Gene1", metric = "spatial_lag")
plotSpatialLag <- function(
  se, gene_id,
  metric = c("expression", "spatial_lag"), assay.type = NULL
) {
    .checkSpatialExperiment(se)
    metric <- match.arg(metric)
    info <- S4Vectors::metadata(se)$spatialLagGLM
    if (is.null(assay.type)) {
        assay.type <- "counts"
        if (!is.null(info$assay.type)) {
            assay.type <- info$assay.type
        }
    }
    .checkAssayType(se, assay.type)
    .checkGeneId(se, gene_id)

    counts <- as.matrix(SummarizedExperiment::assay(se, assay.type))
    coord_mat <- SpatialExperiment::spatialCoords(se)
    sample_ids <- .sampleIds(se)
    plot_data <- cbind(
        stats::setNames(
            as.data.frame(coord_mat[, seq_len(2L), drop = FALSE]),
            c("X", "Y")
        ),
        sample_id = sample_ids
    )

    if (metric == "expression") {
        plot_data$Value <- counts[gene_id, ]
        labels <- list(
            title = paste("Spatial expression:", gene_id),
            subtitle = NULL, legend = "Counts", palette = "magma"
        )
    } else {
        .checkLagResults(se, info)
        plot_data$Value <- .geneLag(
            counts, gene_id, coord_mat, sample_ids, info
        )
        rd <- SummarizedExperiment::rowData(se)
        labels <- list(
            title = paste("Spatial lag:", gene_id),
            subtitle = sprintf(
                "Effect: %.3f | Statistic: %.2f",
                rd[gene_id, "spatial_effect_size"],
                rd[gene_id, "spatial_statistic"]
            ),
            legend = "Lag", palette = "mako"
        )
    }
    .drawSpatial(plot_data, labels)
}

.checkLagResults <- function(se, info) {
    cols <- c("spatial_effect_size", "spatial_statistic")
    if (is.null(info) ||
        !all(cols %in% colnames(SummarizedExperiment::rowData(se)))) {
        stop("Run spatialLagGLM() first.", call. = FALSE)
    }
    invisible(TRUE)
}

## Spatial lag of one gene, as used in the model.
.geneLag <- function(counts, gene_id, coord_mat, sample_ids, info) {
    weights <- .buildSpatialWeights(coord_mat, sample_ids, info$radius)
    size_factors <- info$size.factors
    if (is.null(size_factors)) {
        size_factors <- .sizeFactors(counts)
    }
    as.numeric(weights %*% (counts[gene_id, ] / size_factors))
}

.drawSpatial <- function(plot_data, labels) {
    p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = X, y = Y, color = Value)
    ) +
        ggplot2::geom_point(size = 2, alpha = 0.8) +
        ggplot2::scale_color_viridis_c(option = labels$palette) +
        ggplot2::labs(
            title = labels$title, subtitle = labels$subtitle,
            color = labels$legend
        )
    if (length(unique(plot_data$sample_id)) > 1L) {
        p <- p + ggplot2::facet_wrap(ggplot2::vars(sample_id))
    }
    p + ggplot2::theme_minimal() +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.text = ggplot2::element_blank(),
            axis.title = ggplot2::element_blank()
        ) +
        ggplot2::coord_fixed()
}
