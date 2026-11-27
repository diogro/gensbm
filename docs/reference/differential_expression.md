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
#> <gensbm_de (method = block_eb): 150 genes (6 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1     M6           5.876     5.855  5.855  33.200 1.91e-80 3.93e-241
#>    MMP11     M6           5.478     5.459  5.459  30.548 8.86e-75 1.70e-204
#>    INHBA     M3           3.323     3.307  3.307  24.357 1.24e-59 1.37e-130
#>  COL11A1     M6           4.961     4.936  4.936  23.481 2.01e-57 1.32e-121
#>    MYH11     M3          -3.557    -3.539 -3.539 -22.123 8.11e-54 2.39e-108
#>     TPX2     M4           3.086     3.072  3.072  20.798 3.42e-50  7.42e-96
#>     CNN1     M3          -3.567    -3.547 -3.547 -20.775 3.42e-50  9.17e-96
#>     CAV1     M6          -2.947    -2.941 -2.941 -20.600 9.38e-50  2.00e-94
#>     CDK1     M1           2.663     2.660  2.660  20.418 2.76e-49  4.24e-93
#>    CENPF     M5           3.035     3.005  3.005  19.809 1.38e-47  1.24e-87
```
