# Test for shifted co-expression with CILP

Tests whether the correlation between genes changes with a condition, a
continuous variable or a genotype. It regresses the per-sample products
of *Correlation by Individual Level Product* (CILP; Lea et al. 2019,
*eLife* 8:e40538) on the predictor, with heteroscedasticity-robust
(`HC3`) standard errors. Tests of single pairs are corrected in two
stages: blocks first, then pairs within the significant blocks.

## Usage

``` r
fit_cilp(
  expr,
  network = NULL,
  formula,
  col_data = NULL,
  contrast = NULL,
  blocks = NULL,
  scope = c("blocks", "block_pairs", "edges", "within_blocks"),
  pair_source = c("edges", "all"),
  level = 0L,
  strata = NULL,
  adjust_marginal = TRUE,
  transform = c("rank_int", "zscore", "nonparanormal"),
  sign_align = FALSE,
  robust = TRUE,
  cluster = NULL,
  min_module_size = 2L,
  padj_method = "BH",
  assay = NULL
)
```

## Arguments

- expr:

  Numeric `N x M` matrix, `SummarizedExperiment`, or `DGEList`.

- network:

  Optional `"gensbm_network"` or `"gensbm_layered_network"` object
  providing SBM blocks and/or edges.

- formula:

  Sample-level model formula (evaluated against `col_data`) or `M x p`
  design matrix modeling individual-level products.

- col_data:

  Optional sample metadata `data.frame` used when `nuisance` is a
  formula or `strata` is a column name.

- contrast:

  Contrast tested from `formula`: `NULL` (default: first non-intercept
  column), column name, length-3 `c(var, num, den)`, index, or numeric
  vector.

- blocks:

  Optional integer/factor/character block vector (length `N`) when
  `network = NULL` or overriding `network` modules. A
  `"gensbm_functional_modules"` fit
  ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md))
  is also accepted: its reported modules are the blocks (`level = 1L`
  for programs), matched to `expr` by gene name. Genes in no reported
  module are each left alone, so they are not tested as blocks.

- scope:

  Which products: `"blocks"` (default), `"block_pairs"`, `"edges"`, or
  `"within_blocks"`.

- pair_source:

  For `"blocks"` and `"block_pairs"`, average over `"edges"` from
  `network` (falling back to all pairs when a block pair has no edges)
  or `"all"` gene pairs via the fast \\O(NM)\\ block sum identity.

- level:

  Hierarchy level (`0L` = finest).

- strata:

  Optional grouping of the samples: a factor, or the name of a column of
  `col_data`. When given, each gene is standardized within each group,
  so that a difference in mean or variance between conditions is not
  read as a change in correlation. A group of fewer than 3 samples is an
  error.

- adjust_marginal:

  When `strata = NULL`, whether to regress `formula` out of each gene
  before computing the products, so that a change in mean is not read as
  a change in correlation (default `TRUE`).

- transform:

  Marginal transformation: `"rank_int"` (Blom inverse-normal, default),
  `"zscore"`, or `"nonparanormal"`.

- sign_align:

  If `TRUE`, flips gene signs toward each block's first singular vector
  (or edge sign when `pair_source = "edges"`) before averaging block
  products (default `FALSE`).

- robust:

  Whether to use heteroscedasticity-robust (`HC3`) standard errors
  (default `TRUE`) or the classical ones (`FALSE`).

- cluster:

  Optional grouping of samples that are not independent, such as donors
  with several samples (paired or repeated designs): a column name in
  `col_data` or a vector of length `ncol(expr)`. When given, standard
  errors are cluster-robust (CR2, Bell and McCaffrey 2002) with
  Satterthwaite degrees of freedom (stored as `df_test`), whatever
  `robust` says. HC3 treats every sample as independent and is
  anti-conservative when products are correlated within donors: with 10
  donors x 4 samples, 10.2% of null tests had p \< 0.05, against 2.8%
  for CR2 (`tools/calibration/calib-cilp-paired.R`). With few clusters
  or high-leverage clusters the Satterthwaite degrees of freedom are
  small and the test is somewhat conservative (2.4% with 20 donors x 2
  samples). Needs at least 3 clusters.

- min_module_size:

  Minimum number of genes per block (default `2L`).

- padj_method:

  Multiple-testing adjustment passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

## Value

An object of class `"gensbm_cilp"` containing `results` (sorted by
`pvalue`), `scope`, `contrast`, `df_resid`, `robust`, `transform`,
`strata`, `products` (retained for block-level trajectory plots),
`predictor_values`, `estimate_matrix` and `padj_matrix` (when
`scope = "block_pairs"`), `network`, and `level`.

## References

Lea, A., Subramaniam, M., Ko, A., Lehtimäki, T., Raitoharju, E.,
Kähönen, M., Seppälä, I., Mononen, N., Raitakari, O. T., Ala-Korpela,
M., Pajukanta, P., & Ayroles, J. F. (2019). Genetic and environmental
perturbations lead to regulatory decoherence. *eLife*, 8:e40538.
[doi:10.7554/eLife.40538](https://doi.org/10.7554/eLife.40538)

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
cilp_blk <- fit_cilp(
  tcga_brca_example$expr, net,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  strata = "sample_type",
  scope = "blocks"
)
cilp_blk
#> <gensbm_cilp (scope = blocks, contrast = sample_typetumor, SE = HC3, strata=sample_type): 3 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 3 stable
#>  id size n_pairs mean_product estimate    se   stat  padj direction
#>  M2   39      88        0.273   -0.078 0.048 -1.629 0.277    stable
#>  M1   79     104        0.703    0.084 0.063  1.331 0.277    stable
#>  M3   32      25        0.825   -0.021 0.089 -0.232 0.817    stable
```
