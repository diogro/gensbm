# Cross-validate a co-expression network

K-fold cross-validation of
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
over samples. Each fold is projected and scaled with its training
samples only. Held-out samples are scored by how well each gene is
predicted from its network neighbours (ridge \\R^2\\) and by the
Gaussian pseudo-log-likelihood. The blocks are compared between folds
(NMI, ARI, variation of information), and each gene gets a co-clustering
stability. Use it to choose `density` (for `"pcor_shrink"`) or `xl1`
(for `"shrink_cov"` / `"mdl_cov"`).

## Usage

``` r
cv_expression_network(
  expr,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  method = c("auto", "mdl_cov", "shrink_cov", "pcor_shrink"),
  blocks = c("auto", "general", "modular"),
  nested = TRUE,
  k = 5L,
  density = NULL,
  xl1 = NULL,
  transform = c("zscore", "nonparanormal", "none"),
  ridge_lambda = 0.01,
  seed = NULL,
  nthreads = NULL,
  ...
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix, `SummarizedExperiment`, or
  `DGEList`.

- col_data:

  Optional sample metadata `data.frame`.

- design:

  Optional nuisance formula or `M x p` design matrix projected out
  inside each training fold without test leakage.

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

- method:

  Network estimator (`"auto"`, `"mdl_cov"`, `"shrink_cov"`, or
  `"pcor_shrink"`).

- blocks:

  Block model (`"auto"`, `"general"`, or `"modular"`).

- nested:

  Whether `"general"` SBMs are hierarchical.

- k:

  Number of cross-validation folds (default `5L`). When `design` is a
  formula, folds are stratified by its categorical variables so every
  level appears in every training fold when possible.

- density:

  Optional numeric vector of edge densities to tune when
  `method = "pcor_shrink"` (defaults to `c(0.01, 0.02, 0.05)`).

- xl1:

  Optional numeric vector of L1 penalties to tune when `method` is
  `"shrink_cov"` (defaults to `c(0.1, 0.25, 0.5)`) or `"mdl_cov"`
  (`1.0`).

- transform:

  Row scaling/transformation (`"zscore"`, `"nonparanormal"`, or
  `"none"`). Test folds are scaled with training statistics only; with
  `"nonparanormal"`, test values are mapped through each gene's training
  marginal distribution.

- ridge_lambda:

  Ridge penalty factor for held-out node-wise prediction (default
  `1e-2`).

- seed:

  Optional integer seed for reproducible fold assignment.

- nthreads:

  Number of `rgraphtool` threads (`NULL` leaves the current setting
  unchanged).

- ...:

  Further arguments passed to
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md).

## Value

An object of class `"gensbm_cv"` containing `summary`, `fold_results`,
`best_params`, `gene_stability`, `folds`, `k`, `method`, `blocks`, and
`param_name`.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 45L
Om <- diag(1.0, N)
for (i in seq(1L, N - 1L, by = 2L)) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
rownames(expr) <- paste0("G", seq_len(N))
cv <- cv_expression_network(expr, method = "pcor_shrink", k = 3L,
                            density = c(0.10, 0.25), seed = 1L)
cv
#> <gensbm_cv (3-fold, method = pcor_shrink, blocks = auto, best density = 0.1)>
#>  density mean_r2  sd_r2 median_r2 mean_loglik mean_edges mean_B0 mean_nmi
#>     0.10  0.0812 0.0933    0.1357     -1.4582         19       1        0
#>     0.25 -0.0581 0.0376    0.0279     -1.6828         48       1        0
#>  mean_ari mean_vi
#>         0       0
#>         0       0
```
