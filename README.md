# spatialLagGLM

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

`spatialLagGLM` ranks genes by how strongly the expression at a spot is
associated with the expression at neighbouring spots in spatial
transcriptomics data. It works on `SpatialExperiment` objects and stores its
results in `rowData()`.

For each gene it fits a quasi-Poisson regression with a library-size offset,
optional design terms from `colData`, and the spatial lag of the gene's own
normalised counts as an extra covariate. The lag is an inverse-distance
weighted mean over spots within a given radius, computed separately for each
sample. Weights are computed in C++ (RcppArmadillo) and genes are fitted in
parallel with BiocParallel.

**No p-values are reported.** Because the lag is built from the gene's own
counts, the usual standard error is too small by a factor of about 1.4 (the
variance is about twice as large as the model assumes), so p-values from this
model are not valid; in simulation 18% of null genes were nominally
significant at 0.05. The inflation depends on the weights, not on the gene, so
the *ranking* of genes is unaffected. The package therefore returns an effect
size, a statistic and a rank. See the vignette section "Why there are no
p-values". For tests of spatially variable genes with calibrated p-values,
consider SPARK-X, nnSVG or SpatialDE.

## Installation

Once the package is accepted by Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("spatialLagGLM")
```

The development version from GitHub:

```r
BiocManager::install("sahalpaladan/spatialLagGLM")
```

## Quick start

```r
library(spatialLagGLM)

# Simulated 30 x 30 grid, 50 genes; Gene1 is high in a central region
se <- makeMockSpatial()

# Rank genes by the spatial lag, with no adjustment for `condition`
res <- spatialLagGLM(se, design = ~1, radius = 2.5)
head(SummarizedExperiment::rowData(res))

# Plot a gene and the summary of all genes
plotSpatialLag(res, gene_id = "Gene1", metric = "spatial_lag")
plotLagSummary(res)

# Interactive explorer (requires the shiny package)
runSpatialLagExplorer(res)
```

`Gene1` is explained by `condition` in this example, so it is not picked up
with `design = ~condition`; use `design = ~1` to see it. The vignette explains
this and how to choose `radius` and `design`.

## Real data

A worked example on 10x Visium human DLPFC data from `STexampleData`,
including how to supply size factors when analysing a subset of genes, is in
the vignette:

```r
vignette("spatialLagGLM", package = "spatialLagGLM")
```

## Provenance

This package was created with Google Gemini and revised with Claude
(Anthropic). Details are in [`inst/PROVENANCE.md`](inst/PROVENANCE.md).

## Reporting problems

Please open an issue at
<https://github.com/sahalpaladan/spatialLagGLM/issues>.

## License

MIT. See the `LICENSE` file.
