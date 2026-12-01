## Provenance: Gemini (original), Claude (revision). See inst/PROVENANCE.md.
set.seed(1)
se <- makeMockSpatial()
serial <- BiocParallel::SerialParam()

test_that("results are returned in rowData", {
    out <- suppressMessages(spatialLagGLM(se, ~condition, radius = 2.5))
    expect_s4_class(out, "SpatialExperiment")
    expect_equal(dim(out), dim(se))
    rd <- SummarizedExperiment::rowData(out)
    expect_true(all(
        c("spatial_effect_size", "spatial_statistic", "spatial_rank") %in%
            colnames(rd)
    ))
    ## No p-values are reported: the statistic is not calibrated.
    expect_false(any(grepl("p_value", colnames(rd))))
    expect_equal(S4Vectors::metadata(out)$spatialLagGLM$radius, 2.5)
    expect_setequal(rd$spatial_rank, rank(-abs(rd$spatial_statistic),
        ties.method = "min"
    ))
})

test_that("Gene1 is detected when the design does not explain its pattern", {
    out <- suppressMessages(spatialLagGLM(se, ~1, radius = 2.5))
    rd <- SummarizedExperiment::rowData(out)
    expect_equal(unname(rd["Gene1", "spatial_rank"]), 1)
    expect_gt(rd["Gene1", "spatial_statistic"], 10)
    expect_gt(rd["Gene1", "spatial_effect_size"], 0)
})

test_that("effect size and statistic match a direct glm() call", {
    out <- suppressMessages(
        spatialLagGLM(se, ~condition, radius = 2.5, BPPARAM = serial)
    )
    counts <- as.matrix(SummarizedExperiment::assay(se, "counts"))
    sf <- spatialLagGLM:::.sizeFactors(counts)
    w <- spatialLagGLM:::.buildSpatialWeights(
        SpatialExperiment::spatialCoords(se),
        SummarizedExperiment::colData(se)$sample_id, 2.5
    )
    dat <- data.frame(
        y = counts["Gene5", ], condition = se$condition,
        lag = as.numeric(w %*% (counts["Gene5", ] / sf))
    )
    fit <- stats::glm(y ~ condition + lag,
        family = stats::quasipoisson(), offset = log(sf), data = dat
    )
    direct <- summary(fit)$coefficients["lag", ]
    rd <- SummarizedExperiment::rowData(out)
    expect_equal(unname(rd["Gene5", "spatial_effect_size"]),
        direct[["Estimate"]],
        tolerance = 1e-6
    )
    expect_equal(unname(rd["Gene5", "spatial_statistic"]),
        direct[["t value"]],
        tolerance = 1e-6
    )
})

test_that("multi-sample objects run", {
    out <- suppressMessages(
        spatialLagGLM(makeTwoSampleMock(), ~1, radius = 2.5)
    )
    expect_false(anyNA(SummarizedExperiment::rowData(out)$spatial_statistic))
})

test_that("assay.type selects the assay", {
    se2 <- se
    SummarizedExperiment::assay(se2, "other") <-
        SummarizedExperiment::assay(se2, "counts")
    a <- suppressMessages(spatialLagGLM(se2, ~1, assay.type = "other"))
    b <- suppressMessages(spatialLagGLM(se2, ~1, assay.type = "counts"))
    expect_equal(
        SummarizedExperiment::rowData(a)$spatial_statistic,
        SummarizedExperiment::rowData(b)$spatial_statistic
    )
    expect_equal(S4Vectors::metadata(a)$spatialLagGLM$assay.type, "other")
})

test_that("size.factors can be supplied and are validated", {
    lib <- colSums(SummarizedExperiment::assay(se, "counts"))
    sf <- lib / exp(mean(log(lib)))
    a <- suppressMessages(spatialLagGLM(se, ~1, size.factors = sf))
    b <- suppressMessages(spatialLagGLM(se, ~1))
    expect_equal(
        SummarizedExperiment::rowData(a)$spatial_statistic,
        SummarizedExperiment::rowData(b)$spatial_statistic
    )
    expect_error(spatialLagGLM(se, ~1, size.factors = sf[-1]), "size.factors")
    expect_error(spatialLagGLM(se, ~1, size.factors = -sf), "size.factors")
})

test_that("inputs are validated", {
    expect_error(spatialLagGLM(1, ~condition), "SpatialExperiment")
    expect_error(spatialLagGLM(se, "condition"), "formula")
    expect_error(spatialLagGLM(se, ~condition, radius = -1), "radius")
    expect_error(spatialLagGLM(se, ~condition, radius = 0), "radius")
    expect_error(spatialLagGLM(se, ~condition, radius = c(1, 2)), "radius")
    expect_error(spatialLagGLM(se, ~condition, radius = "a"), "radius")
    expect_error(spatialLagGLM(se, ~condition, radius = NA_real_), "radius")
    expect_error(
        spatialLagGLM(se, ~condition, assay.type = "nope"), "not found"
    )
    expect_error(spatialLagGLM(se, ~condition, assay.type = 1), "assay.type")
})

test_that("spots with zero counts are rejected", {
    se0 <- se
    SummarizedExperiment::assay(se0, "counts")[, 1] <- 0L
    expect_error(spatialLagGLM(se0, ~1), "zero total counts")
})

test_that("missing counts are rejected", {
    se_na <- se
    SummarizedExperiment::assay(se_na, "counts")[2, 1] <- NA_integer_
    expect_error(spatialLagGLM(se_na, ~1), "missing counts")
})

test_that("failed fits are reported", {
    ## A negative count makes the quasi-Poisson fit of that gene fail.
    se_bad <- se
    SummarizedExperiment::assay(se_bad, "counts")[2, 1] <- -1L
    expect_warning(
        out <- suppressMessages(spatialLagGLM(se_bad, ~1)),
        "gene fits failed"
    )
    rd <- SummarizedExperiment::rowData(out)
    expect_true(is.na(rd["Gene2", "spatial_statistic"]))
    expect_true(is.na(rd["Gene2", "spatial_rank"]))
})
