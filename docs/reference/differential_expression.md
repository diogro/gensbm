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

  Ignored (kept for backward compatibility). Collinear neighbours are
  now dropped and the direct effect refitted exactly, so its standard
  error accounts for the remaining neighbours.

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
#> <gensbm_de (method = block_eb): 150 genes (2 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1     M1           5.876     5.838  5.838  33.284 1.25e-80 1.41e-241
#>    MMP11     M2           5.478     5.443  5.443  30.610 6.37e-75 1.15e-204
#>    INHBA     M1           3.323     3.310  3.310  24.412 8.91e-60 2.41e-131
#>  COL11A1     M2           4.961     4.916  4.916  23.516 1.62e-57 2.08e-121
#>    MYH11     M2          -3.557    -3.541 -3.541 -22.146 6.99e-54 1.43e-108
#>     TPX2     M2           3.086     3.071  3.071  20.820 2.82e-50  4.46e-96
#>     CNN1     M1          -3.567    -3.549 -3.549 -20.805 2.82e-50  5.05e-96
#>     CAV1     M1          -2.947    -2.937 -2.937 -20.681 5.53e-50  4.70e-95
#>     CDK1     M2           2.663     2.653  2.653  20.342 4.55e-49  6.59e-92
#>    CENPF     M2           3.035     3.020  3.020  19.749 2.06e-47  1.24e-86
```
