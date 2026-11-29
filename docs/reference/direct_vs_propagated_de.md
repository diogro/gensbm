# Decompose marginal differential expression into direct vs. network-propagated shifts

Conditions each gene's differential expression test on its GMRF Markov
blanket neighbors in `network` to separate **direct/canonical
perturbations** (upstream drivers) from **secondary network-propagated
shifts** and **network-masked signals**.

## Usage

``` r
direct_vs_propagated_de(
  expr,
  network,
  design,
  col_data = NULL,
  contrast = NULL,
  level = 0L,
  assay = NULL,
  max_neighbors = NULL,
  ridge = 1e-04,
  padj_threshold = 0.05,
  padj_method = "BH"
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix, `SummarizedExperiment`, or
  `DGEList` matching `network$genes`.

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.
  [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  (methods `"block_eb"` and `"marginal"`) and
  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  also take a `"gensbm_functional_modules"` fit
  ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)):
  its reported modules are the blocks (`level = 1L` for programs), and
  genes in no reported module are each left alone.
  `direct_vs_propagated_de()` needs a network, because it conditions on
  network neighbours.

- design:

  Model formula (evaluated against `col_data`) or `M x p` design matrix
  containing the target condition/predictor and covariates.

- col_data:

  Sample metadata `data.frame` when `design` is a formula.

- contrast:

  Contrast specification: `NULL` (default: first non-intercept term),
  column name in the design matrix, length-3 vector
  `c(variable, numerator, denominator)`, column index, or numeric
  vector.

- level:

  SBM hierarchy level (`0L` = finest) for module attribution.

- assay:

  Optional assay selector for `SummarizedExperiment` inputs.

- max_neighbors:

  Maximum Markov blanket neighbors conditioned on per gene (defaults to
  `max(1L, floor(df_resid / 3L))`, prioritized by `|weight|`).

- ridge:

  Ignored (kept for backward compatibility). Collinear neighbours are
  now dropped and the direct effect refitted exactly, so its standard
  error accounts for the remaining neighbours.

- padj_threshold:

  BH FDR significance threshold used to classify genes into `"driver"`,
  `"propagated"`, `"masked"`, `"unchanged"`, or `"unconditioned"`
  (significant marginally, but no neighbours to condition on) (default
  `0.05`).

- padj_method:

  Multiple-testing method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An S3 object of class `c("gensbm_direct_de", "gensbm_de")` containing
`genes` (gene-level marginal, direct, and propagated statistics),
`block_summary` (counts by block), `contrast`, `df_resid`,
`padj_threshold`, `network`, and `level`.

## Examples

``` r
data(tcga_brca_example)
net <- fit_expression_network(
  tcga_brca_example$expr,
  col_data = tcga_brca_example$col_data,
  design = ~ sample_type + age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
dde <- direct_vs_propagated_de(
  tcga_brca_example$expr, net,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor"
)
dde
#> <gensbm_direct_de: 150 genes (2 blocks, contrast = sample_typetumor, df = 193)>
#>   Classes (padj <= 0.05): 70 driver, 66 propagated, 7 masked, 4 unchanged, 3 unconditioned
#>    gene module nbrs marg_eff dir_eff marg_padj dir_padj      de_class
#>     DCN     M1    4   -1.797  -2.429  1.66e-23 8.11e-65        driver
#>    TPX2     M2    0    3.086   3.086  4.01e-50 1.20e-49 unconditioned
#>    AQP7     M2    0   -4.020  -4.020  2.81e-40 2.90e-39 unconditioned
#>   BIRC5     M1    1    2.885   2.841  1.00e-39 1.92e-38        driver
#>   CIDEC     M2    0   -4.606  -4.606  1.76e-34 1.58e-33 unconditioned
#>     FN1     M1    3    3.277   1.756  8.07e-46 1.43e-27        driver
#>    PRF1     M1    3   -0.574  -0.793  1.75e-05 8.44e-23        driver
#>     CFD     M1    5   -3.343  -4.350  3.78e-33 1.90e-21        driver
#>     LPL     M1    3   -3.974  -3.928  7.58e-36 8.79e-18        driver
#>  CTHRC1     M2    2    2.653   1.134  1.35e-41 1.14e-16        driver
```
