# Gene-level differential expression using the network and its blocks

Tests each gene for differential expression under `design`, using
`network` and its blocks in one of three ways:

- `"block_eb"` (default): shrinks each gene's effect towards the mean of
  its block (empirical Bayes), with moderated variances (Smyth);

- `"gmrf_direct"`: calls
  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  to separate direct from propagated changes;

- `"marginal"`: the usual gene-by-gene linear model, annotated with each
  gene's block.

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
  `differential_expression()` (methods `"block_eb"` and `"marginal"`)
  and
  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  also take a `"gensbm_functional_modules"` fit
  ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)):
  its reported modules are the blocks (`level = 1L` for programs), and
  genes in no reported module are each left alone.
  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  needs a network, because it conditions on network neighbours.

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

  Hierarchy level (`0L` = finest) for module attribution.

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

- max_neighbors:

  Maximum number of network neighbours conditioned on per gene (defaults
  to `max(1L, floor(df_resid / 3L))`, prioritized by `|weight|`).

- ridge:

  Ignored (kept for backward compatibility). Collinear neighbours are
  now dropped and the direct effect refitted exactly, so its standard
  error accounts for the remaining neighbours.

- padj_method:

  Multiple-testing adjustment passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An object of class `"gensbm_de"` (or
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
#>  COL10A1     M1           5.876     5.837  5.837  33.258 1.42e-80 3.68e-241
#>    MMP11     M1           5.478     5.441  5.441  30.600 6.70e-75 1.78e-204
#>    INHBA     M1           3.323     3.310  3.310  24.379 1.08e-59 5.47e-131
#>  COL11A1     M1           4.961     4.914  4.914  23.510 1.68e-57 2.65e-121
#>    MYH11     M1          -3.557    -3.541 -3.541 -22.138 7.38e-54 1.80e-108
#>     TPX2     M2           3.086     3.072  3.072  20.848 2.48e-50  2.36e-96
#>     CNN1     M1          -3.567    -3.548 -3.548 -20.787 3.16e-50  7.43e-96
#>     CAV1     M2          -2.947    -2.938 -2.938 -20.697 5.00e-50  3.29e-95
#>     CDK1     M1           2.663     2.653  2.653  20.330 4.92e-49  8.72e-92
#>    CENPF     M1           3.035     3.019  3.019  19.740 2.18e-47  1.53e-86
```
