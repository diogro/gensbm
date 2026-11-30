# Differential expression of whole blocks

Tests each block at hierarchy `level` for differential expression in two
ways. (1) A linear model on the block's sign-aligned eigengene detects
genes that shift in one direction. (2) A multivariate Hotelling \\T^2\\
test with a shrinkage covariance, calibrated by rotations, also detects
genes that shift in different directions. Gene-level p-values are then
adjusted within the significant blocks (Benjamini-Bogomolov).

## Usage

``` r
block_differential_expression(
  expr,
  network,
  design,
  col_data = NULL,
  contrast = NULL,
  level = 0L,
  assay = NULL,
  min_module_size = 2L,
  n_rot = 999L,
  seed = 17L,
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
  `block_differential_expression()` also take a
  `"gensbm_functional_modules"` fit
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

- level:

  Hierarchy level (`0L` = finest) for module attribution.

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

- min_module_size:

  Minimum block size tested (default `2L`).

- n_rot:

  Number of random rotations used for the p-values of the multivariate
  test (default `999L`).

- seed:

  Integer seed for the rotations (default `17L`), so that the same call
  gives the same p-values. The random state of the session is left as it
  was. `NULL` uses the current random state.

- padj_method:

  Multiple-testing adjustment passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An object of class `"gensbm_block_de"` containing `modules` (block-level
test table), `genes` (gene-level effects with hierarchical `hier_padj`),
`contrast`, `df_resid`, `n_rot`, `network`, and `level`.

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
bde <- block_differential_expression(
  tcga_brca_example$expr, net,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  n_rot = 499L
)
bde
#> <gensbm_block_de: 3 blocks (contrast = sample_typetumor, df = 193, n_rot = 499)>
#>   Patterns (padj <= 0.05): 0 coherent, 3 discordant, 0 weak_directional, 0 unchanged
#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern
#>      M3   70  1.769 2.86e-69  359.32   0.002     0.90 discordant
#>      M2   45 -1.780 2.86e-69  315.92   0.002     0.96 discordant
#>      M1   35 -1.775 1.83e-68  300.27   0.002     0.94 discordant
```
