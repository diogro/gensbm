# Fit block-structured CILP regression for shifted co-expression

Tests whether sample-level co-expression products vary systematically
with a categorical perturbation, continuous environmental/clinical
gradient, or genetic predictor using the *Correlation by Individual
Level Product* (CILP; Lea et al. 2019, *eLife* 8:e40538) model with
heteroscedasticity-robust (`HC3`) standard errors and SBM hierarchical
FDR control.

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
  min_block_size = 2L,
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
  `network = NULL` or overriding `network` modules.

- scope:

  Output granularity: `"blocks"` (default), `"block_pairs"`, `"edges"`,
  or `"within_blocks"`.

- pair_source:

  For `"blocks"` and `"block_pairs"`, average over `"edges"` from
  `network` (falling back to all pairs when a block pair has no edges)
  or `"all"` gene pairs via the fast \\(O(NM)\\) block sum identity.

- level:

  SBM hierarchy level (`0L` = finest).

- strata:

  Optional stratification factor or column name in `col_data`. When
  provided, standardization / rank-INT is applied **within each
  stratum**, eliminating spurious CILP hits caused by shifts in marginal
  mean or variance between conditions.

- adjust_marginal:

  Logical; when `strata = NULL`, regresses `formula` out of marginal
  gene expression before computing CILP products so marginal mean shifts
  do not induce spurious co-expression shifts (default `TRUE`).

- transform:

  Marginal transformation: `"rank_int"` (Blom inverse-normal, default),
  `"zscore"`, or `"nonparanormal"`.

- sign_align:

  Logical; if `TRUE`, flips gene signs toward each block's first
  singular vector (or edge sign when `pair_source = "edges"`) before
  averaging block products (default `FALSE`).

- robust:

  Logical; use White `HC3` heteroscedasticity-robust standard errors
  (default `TRUE`) vs. classical OLS standard errors (`FALSE`).

- min_block_size:

  Minimum number of genes per block (default `2L`).

- padj_method:

  Multiple-testing method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

- assay:

  Optional assay selector for `SummarizedExperiment` inputs.

## Value

An S3 object of class `"gensbm_cilp"` containing `results` (sorted by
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
#> <gensbm_cilp (scope = blocks, contrast = sample_typetumor, SE = HC3, strata=sample_type): 5 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 5 stable
#>  id size n_pairs mean_product estimate    se   stat  padj direction
#>  M3   15      13        0.524   -0.164 0.096 -1.705 0.347    stable
#>  M5   43      35        0.686    0.098 0.075  1.311 0.347    stable
#>  M2   42      35        0.294   -0.067 0.056 -1.211 0.347    stable
#>  M1   33      55        0.533   -0.080 0.074 -1.088 0.347    stable
#>  M4   17      11        0.865   -0.005 0.161 -0.032 0.974    stable
```
