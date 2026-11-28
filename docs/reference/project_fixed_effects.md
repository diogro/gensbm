# Exact QR fixed-effects projection for Gaussian network reconstruction

Projects an `N x M` gene-expression matrix onto an orthonormal basis `Q`
of the orthogonal complement of the `M x p` design matrix `X`, producing
an `N x (M - r)` matrix `Z = expr %*% Q` whose columns are exact i.i.d.
draws with exact residual degrees of freedom `df_resid = M - r`.

## Usage

``` r
project_fixed_effects(
  expr,
  design,
  col_data = NULL,
  assay = NULL,
  transform = c("zscore", "nonparanormal", "none")
)
```

## Arguments

- expr:

  Numeric `N x M` matrix (genes x samples), a `SummarizedExperiment`
  (including `DESeqTransform`), or a `DGEList`.

- design:

  A model formula (evaluated against `col_data`) or `M x p` numeric
  design matrix.

- col_data:

  Optional `data.frame` of sample metadata when `design` is a formula.
  Extracted automatically from `SummarizedExperiment` or `DGEList` when
  omitted.

- assay:

  Optional assay name or index when `expr` is a `SummarizedExperiment`.

- transform:

  Residual scaling/transformation: `"zscore"` (default, scales each
  gene's projected residuals to unit residual variance),
  `"nonparanormal"` (rank-Gaussian copula applied to each gene *before*
  projection, then scaled like `"zscore"`), or `"none"` (raw projected
  residuals). Residuals are never re-centred after projection: they
  already have zero mean when the design contains an intercept, and
  re-centring the rotated coordinates `Z` would make results depend on
  the arbitrary choice of basis `Q`.

## Value

An S3 object of class `"gensbm_projection"` containing `residuals`,
`raw_residuals`, `beta`, `resid_var`, `r2_fixed`, `df_resid`, `rank`,
`Q`, `design_matrix`, and `transform`.

## Examples

``` r
set.seed(1)
M <- 24
meta <- data.frame(batch = factor(rep(c("A", "B"), each = M / 2)))
X <- model.matrix(~ batch, data = meta)
expr <- matrix(rnorm(10 * M), nrow = 10, ncol = M) +
  matrix(rnorm(10, 0, 2), 10, 1) %*% t(X[, 2, drop = FALSE])
proj <- project_fixed_effects(expr, ~ batch, col_data = meta)
proj
#> <gensbm_projection: 10 genes, 24 samples -> 22 orthogonal df (rank 2 removed, transform = 'zscore')>
#>   median R^2 explained by fixed effects: 0.342
```
