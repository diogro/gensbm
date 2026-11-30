# Separate direct changes from changes that arrive through the network

Tests each gene's differential expression again after conditioning on
its neighbours in `network`. A gene that still differs is changed
directly (a driver). A gene that no longer differs follows its
neighbours (propagated). A gene that differs only after conditioning had
a direct change hidden by an opposite change arriving through its
neighbours (masked).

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
  padj_method = "BH",
  cross_fit = TRUE,
  folds = 2L,
  edge_factor = 2,
  seed = 1L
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

- cross_fit:

  If `TRUE` (default), the conditioning neighbours of each fold of
  samples are re-selected on the other samples: the strongest shrinkage
  partial correlations of the `design` residuals, `edge_factor` times as
  many as `network` has edges. `direct_effect` is the inverse-variance
  mean of the fold estimates, and the test combines the fold t
  statistics by Stouffer's z (reported as `direct_t`). Use `FALSE` only
  when the edges of `network` were not selected on `expr` (a network
  fitted on other samples, or a known network); the test then conditions
  on those edges directly. See Details.

- folds:

  Number of folds for `cross_fit` (default `2L`). More folds were worse
  calibrated in simulation.

- edge_factor:

  Edges re-selected per fold, as a multiple of the network's edge count
  (default `2`, at least `1`). A network selected on part of the samples
  misses true links; extra edges recover some of them at a cost in
  residual degrees of freedom.

- seed:

  Integer seed for the folds (default `1L`); `NULL` uses the current
  random state.

## Value

An S3 object of class `c("gensbm_direct_de", "gensbm_de")` containing
`genes` (gene-level marginal, direct, and propagated statistics),
`block_summary` (counts by block), `contrast`, `df_resid`,
`padj_threshold`, `network`, and `level`.

## Details

An edge chosen for its large partial correlation in the tested samples
has an inflated regression coefficient. The direct effect subtracts that
coefficient times the neighbour's mean change, so a gene with no direct
effect and a strongly changed neighbour was called a driver or masked
far too often (p \< 0.05 for about 20% of such genes in simulation).
With cross-fitting the rate is about 6%.

Cross-fitting does not help with links the selection misses. A change
that arrives through a missed link is read as direct, and a network
selected on part of the samples misses more links. `edge_factor = 2`
reduces this: in simulation, genes with no direct effect in a group
where other genes change reached p \< 0.05 at 6-7%, against 9-12% with
`edge_factor = 1`, for up to 8 points of power. Read `"driver"` as "not
explained by the neighbours found".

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
#> <gensbm_direct_de: 150 genes (3 blocks, contrast = sample_typetumor, df = 193)>
#>   Classes (padj <= 0.05): 48 driver, 91 propagated, 4 masked, 7 unchanged, 0 unconditioned
#>     gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>      DCN     M2    6   -1.797  -2.355  1.66e-23 2.36e-46   driver
#>     AQP7     M2    2   -4.020  -1.029  2.81e-40 6.22e-12   driver
#>   COL1A1     M2    5    2.601   0.768  3.03e-26 6.42e-11   driver
#>     OXTR     M3   12   -4.368  -2.871  1.31e-40 4.10e-10   driver
#>     CD3E     M2    5    0.066  -0.204  6.87e-01 1.76e-09   masked
#>   COL1A2     M2    7    1.797  -0.398  2.26e-18 6.47e-08   driver
#>    IFIT3     M2    6    0.568  -0.437  4.79e-04 5.51e-07   driver
#>     RBP4     M2    3   -4.153  -0.530  3.00e-32 1.70e-06   driver
#>      BGN     M1   12    2.353   1.318  5.37e-39 5.72e-06   driver
#>  COL10A1     M2   11    5.876   1.249  1.01e-79 1.30e-05   driver
```
