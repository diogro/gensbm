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
  padj_method = "BH",
  cross_fit = TRUE,
  folds = 2L,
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
  partial correlations of the `design` residuals, as many as `network`
  has edges. The fold estimates are combined by inverse variance. Use
  `FALSE` only when the edges of `network` were not selected on `expr`
  (a network fitted on other samples, or a known network); the test then
  conditions on those edges directly. See Details.

- folds:

  Number of folds for `cross_fit` (default `2L`).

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

Cross-fitting does not help with links the network misses. A change that
arrives through a missed link is read as direct, and a network selected
on part of the samples misses more links. Read `"driver"` as "not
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
#> <gensbm_direct_de: 150 genes (2 blocks, contrast = sample_typetumor, df = 193)>
#>   Classes (padj <= 0.05): 71 driver, 63 propagated, 6 masked, 5 unchanged, 5 unconditioned
#>     gene module nbrs marg_eff dir_eff marg_padj dir_padj      de_class
#>      DCN     M1    5   -1.797  -2.593  1.66e-23 1.22e-58        driver
#>     AQP7     M2    0   -4.020  -4.015  2.81e-40 2.36e-37 unconditioned
#>    CIDEC     M2    0   -4.606  -4.570  1.76e-34 1.28e-31 unconditioned
#>    PLIN1     M2    0   -4.905  -4.860  5.76e-34 1.36e-31 unconditioned
#>    TUSC5     M2    0   -4.493  -4.449  3.94e-34 1.69e-31 unconditioned
#>     GPD1     M2    0   -4.756  -4.725  6.74e-34 2.40e-31 unconditioned
#>    FOXM1     M2    1    2.501   2.629  1.92e-39 1.25e-30        driver
#>     CDK1     M1    2    2.663   1.356  3.32e-49 3.29e-25        driver
#>  PCOLCE2     M2    1   -3.661  -3.252  1.02e-33 1.71e-23        driver
#>    AURKB     M1    3    1.949   1.546  2.04e-34 3.47e-18        driver
```
