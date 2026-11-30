# Per-sample co-expression products (CILP)

Computes the products of *Correlation by Individual Level Product*
(CILP; Lea et al., 2019, *eLife* 8:e40538). For two standardized genes,
the product of their values in one sample is that sample's contribution
to their correlation. `scope` chooses which products are returned:

- `"blocks"`: per sample, the mean product within each block
  \\\bar{p}\_{rr,k}\\

- `"block_pairs"`: per sample, the mean product within and between
  blocks \\\bar{p}\_{rs,k}\\

- `"edges"`: the products \\z\_{ik} z\_{jk}\\ for every edge in
  `network`

- `"within_blocks"`: the products of every pair of genes in the same
  block

## Usage

``` r
cilp_products(
  expr,
  network = NULL,
  blocks = NULL,
  scope = c("blocks", "block_pairs", "edges", "within_blocks"),
  pair_source = c("edges", "all"),
  level = 0L,
  col_data = NULL,
  nuisance = NULL,
  strata = NULL,
  transform = c("rank_int", "zscore", "nonparanormal"),
  sign_align = FALSE,
  min_module_size = 2L,
  assay = NULL
)
```

## Arguments

- expr:

  Numeric `N x M` matrix, `SummarizedExperiment`, or `DGEList`.

- network:

  Optional `"gensbm_network"` or `"gensbm_layered_network"` object
  providing SBM blocks and/or edges.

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

- col_data:

  Optional sample metadata `data.frame` used when `nuisance` is a
  formula or `strata` is a column name.

- nuisance:

  Optional nuisance formula or design matrix, regressed out of each gene
  before the genes are standardized.

- strata:

  Optional grouping of the samples: a factor, or the name of a column of
  `col_data`. When given, each gene is standardized within each group,
  so that a difference in mean or variance between conditions is not
  read as a change in correlation. A group of fewer than 3 samples is an
  error.

- transform:

  Marginal transformation: `"rank_int"` (Blom inverse-normal, default),
  `"zscore"`, or `"nonparanormal"`.

- sign_align:

  If `TRUE`, flips gene signs toward each block's first singular vector
  (or edge sign when `pair_source = "edges"`) before averaging block
  products (default `FALSE`).

- min_module_size:

  Minimum number of genes per block (default `2L`).

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

## Value

An object of class `"gensbm_cilp_products"` containing `products`
(`P x M` matrix), `meta` (`data.frame` describing each row), `Z`
(`N x M` standardized matrix), `scope`, `pair_source`, `transform`,
`blocks`, and `strata_used`.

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
prod_blk <- cilp_products(
  tcga_brca_example$expr, net,
  col_data = tcga_brca_example$col_data,
  strata = "sample_type",
  scope = "blocks"
)
prod_blk
#> <gensbm_cilp_products (scope = blocks, pair_source = edges, transform = rank_int, stratified): 2 features x 200 samples>
```
