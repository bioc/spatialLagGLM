## Provenance: Gemini (original), Claude (revision). See inst/PROVENANCE.md.
set.seed(1)
se <- makeMockSpatial()
analyzed <- suppressMessages(spatialLagGLM(se, ~condition, radius = 2.5))

test_that("plotSpatialLag returns ggplot objects for both metrics", {
    p1 <- plotSpatialLag(analyzed, "Gene1", "expression")
    p2 <- plotSpatialLag(analyzed, "Gene1", "spatial_lag")
    expect_s3_class(p1, "ggplot")
    expect_s3_class(p2, "ggplot")
    ## The two metrics must show different values.
    expect_false(isTRUE(all.equal(p1$data$Value, p2$data$Value)))
})

test_that("plotSpatialLag defaults to the assay stored by the analysis", {
    se2 <- se
    SummarizedExperiment::assay(se2, "other") <-
        SummarizedExperiment::assay(se2, "counts") + 1L
    res <- suppressMessages(spatialLagGLM(se2, ~1, assay.type = "other"))
    p <- plotSpatialLag(res, "Gene1", "spatial_lag")
    info <- S4Vectors::metadata(res)$spatialLagGLM
    other <- as.matrix(SummarizedExperiment::assay(res, "other"))
    w <- spatialLagGLM:::.buildSpatialWeights(
        SpatialExperiment::spatialCoords(res),
        SummarizedExperiment::colData(res)$sample_id, info$radius
    )
    expected <- as.numeric(w %*% (other["Gene1", ] / info$size.factors))
    expect_equal(unname(p$data$Value), expected)
    p_expr <- plotSpatialLag(res, "Gene1", "expression")
    expect_equal(unname(p_expr$data$Value), unname(other["Gene1", ]))
})

test_that("plotSpatialLag facets by sample", {
    two <- suppressMessages(
        spatialLagGLM(makeTwoSampleMock(), ~1, radius = 2.5)
    )
    p <- plotSpatialLag(two, "Gene1", "spatial_lag")
    expect_s3_class(p$facet, "FacetWrap")
})

test_that("plotSpatialLag validates its input", {
    expect_error(plotSpatialLag(1, "Gene1"), "SpatialExperiment")
    expect_error(plotSpatialLag(analyzed, "NoSuchGene"), "gene_id")
    expect_error(plotSpatialLag(analyzed, c("Gene1", "Gene2")), "gene_id")
    expect_error(plotSpatialLag(analyzed, "Gene1", "bogus"), "arg")
    expect_error(plotSpatialLag(analyzed, "Gene1", assay.type = "x"), "assay")
    expect_error(
        plotSpatialLag(se, "Gene1", "spatial_lag"), "Run spatialLagGLM"
    )
})

test_that("plotLagSummary returns a ggplot and validates its input", {
    p <- plotLagSummary(analyzed)
    expect_s3_class(p, "ggplot")
    expect_s3_class(plotLagSummary(analyzed, top = 0), "ggplot")
    expect_error(plotLagSummary(1), "SpatialExperiment")
    expect_error(plotLagSummary(se), "Run spatialLagGLM")
    expect_error(plotLagSummary(analyzed, top = -1), "top")
    expect_error(plotLagSummary(analyzed, top = 1.5), "top")
    expect_error(plotLagSummary(analyzed, top = c(1, 2)), "top")
})

test_that("runSpatialLagExplorer validates its input", {
    expect_error(runSpatialLagExplorer(1), "SpatialExperiment")
})
