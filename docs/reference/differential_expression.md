# Network- and block-informed gene-level differential expression

Tests gene-level differential expression under `design` while exploiting
`network` and its SBM blocks via:

- `"block_eb"` (default): hierarchical empirical Bayes shrinkage across
  SBM blocks combined with Smyth-style empirical Bayes variance
  moderation;

- `"gmrf_direct"`: delegates to
  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  to separate direct drivers from propagated shifts;

- `"marginal"`: standard exact vectorized OLS annotated by SBM block.

## Usage

``` r
differential_expression(
  expr,
  network,
  design,
  col_data = NULL,
  contrast = NULL,
  method = c("block_eb", "gmrf_direct", "marginal"),
  level = 0L,
  assay = NULL,
  max_neighbors = NULL,
  ridge = 1e-04,
  padj_method = "BH"
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix, `SummarizedExperiment`, or
  `DGEList` matching `network$genes`.

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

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

- method:

  Inference mode: `"block_eb"` (default), `"gmrf_direct"`, or
  `"marginal"`.

- level:

  SBM hierarchy level (`0L` = finest) for module attribution.

- assay:

  Optional assay selector for `SummarizedExperiment` inputs.

- max_neighbors:

  Maximum Markov blanket neighbors conditioned on per gene (defaults to
  `max(1L, floor(df_resid / 3L))`, prioritized by `|weight|`).

- ridge:

  Tiny ridge fallback applied only when a gene's Markov blanket is
  near-collinear (default `1e-4`).

- padj_method:

  Multiple-testing method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An S3 object of class `"gensbm_de"` (or
`c("gensbm_direct_de", "gensbm_de")` when `method = "gmrf_direct"`).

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
de_eb <- differential_expression(
  tcga_brca_example$expr, net,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  method = "block_eb"
)
de_eb
#> <gensbm_de (method = block_eb): 150 genes (1 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1     M1           5.876     5.844  5.844  33.273 1.32e-80 7.51e-242
#>    MMP11     M1           5.478     5.448  5.448  30.614 6.23e-75 4.31e-205
#>    INHBA     M1           3.323     3.313  3.313  24.398 9.67e-60 1.93e-131
#>  COL11A1     M1           4.961     4.923  4.923  23.518 1.60e-57 9.04e-122
#>    MYH11     M1          -3.557    -3.537 -3.537 -22.150 6.83e-54 2.36e-108
#>     TPX2     M1           3.086     3.075  3.075  20.824 2.91e-50  2.51e-96
#>     CNN1     M1          -3.567    -3.544 -3.544 -20.797 2.96e-50  1.04e-95
#>     CAV1     M1          -2.947    -2.934 -2.934 -20.671 5.92e-50  9.36e-95
#>     CDK1     M1           2.663     2.656  2.656  20.347 4.40e-49  3.89e-92
#>    CENPF     M1           3.035     3.023  3.023  19.752 2.02e-47  7.12e-87
```
