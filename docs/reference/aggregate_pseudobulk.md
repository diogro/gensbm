# Sum single-cell counts by donor and cell type

Sums cell-level counts (matrices, sparse `Matrix` objects,
`SummarizedExperiment` / `SingleCellExperiment`, or `DGEList`) per
donor, and optionally per cell type, dropping groups with too few cells.
The `by_cell_type` matrices it returns go straight into
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
or
[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md).

## Usage

``` r
aggregate_pseudobulk(
  counts,
  sample_id,
  cell_type = NULL,
  col_data = NULL,
  assay = "counts",
  min_cells = 10L,
  min_total_counts = 0,
  normalize = c("none", "deviance", "log1p_cpm"),
  max_noise_padj = 0.05,
  min_reliability = NULL,
  match_depth = FALSE,
  seed = NULL
)
```

## Arguments

- counts:

  Single-cell count matrix (`genes x cells`), sparse `Matrix`,
  `SummarizedExperiment` / `SingleCellExperiment`, or `DGEList`.

- sample_id:

  Donor/sample identifier vector of length `ncol(counts)` or a column
  name in `col_data`.

- cell_type:

  Optional cell-type vector of length `ncol(counts)` or column name in
  `col_data`. When provided, aggregates each `(sample_id, cell_type)`
  combination and also populates `by_cell_type` for layered networks.

- col_data:

  Optional cell-level metadata `data.frame` (extracted automatically
  from `SummarizedExperiment` / `SingleCellExperiment` when omitted).

- assay:

  Assay name/index when `counts` is a `SummarizedExperiment` (default
  `"counts"`).

- min_cells:

  Minimum number of cells required to retain a pseudobulk
  sample/cell-type profile (default `10L`).

- min_total_counts:

  Minimum library count sum required to retain a pseudobulk profile
  (default `0`).

- normalize:

  Normalization applied to aggregated pseudobulk counts: `"none"`
  (default), `"deviance"` or `"log1p_cpm"`. Pseudobulk counts are often
  low and their depths differ a lot, which is where `"deviance"` matters
  most (see
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)).
  With `"deviance"`, size factors are estimated once from all pseudobulk
  profiles, and each matrix of `by_cell_type` holds residuals around
  that cell type's own gene means, so the mean differences between cell
  types are not in them.

- max_noise_padj, min_reliability:

  For `normalize = "deviance"`: the noise filter of
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  (default: keep genes that vary beyond counting noise at a false
  discovery rate of 0.05; `NULL` keeps every gene). With `cell_type`,
  the test is run within each cell type, so each matrix of
  `by_cell_type` keeps the genes detected in that cell type and the
  matrices can have different genes. A gene missing from a cell type
  could not be told from counting noise there, which says nothing about
  its co-expression: see `genes` in
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md).
  `expr` then keeps every gene, since it mixes the cell types. A message
  reports the genes kept per cell type, a warning when a cell type loses
  more than half (or all, in which case it is left out of
  `by_cell_type`).

- match_depth:

  If `TRUE`, thin the pseudobulk counts so that every cell type has the
  same distribution of depths, before normalizing (see
  [`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)).
  Use it when the co-expression of cell types will be compared: cell
  types differ in cells per donor and reads per cell, and the shallower
  ones have weaker correlations for that reason alone. Default `FALSE`,
  with a message when the median depths of the cell types differ by more
  than 20%.

- seed:

  Optional integer seed for the thinning of `match_depth`.

## Value

An object of class `"gensbm_pseudobulk"` containing `expr`, `col_data`,
`by_cell_type` (when `cell_type` is supplied), `depth` (the median depth
of each cell type relative to the deepest), `depth_match` (the sample
table of
[`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md),
when used), `n_cells`, and `normalize`. With `normalize = "deviance"`
also `size_factors`, `dispersion` (for `expr`) and `reliability`, the
table of
[`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
with a `kept` column (and a `cell_type` column, one block of rows per
cell type, when `cell_type` is supplied). It includes the dropped genes.

## Examples

``` r
set.seed(1)
cnt <- matrix(rpois(20 * 120, lambda = 3), nrow = 20, ncol = 120,
              dimnames = list(paste0("G", 1:20), paste0("C", 1:120)))
meta <- data.frame(
  donor = rep(paste0("D", 1:6), each = 20),
  cell_type = rep(c("CD4", "CD8"), times = 60),
  condition = rep(c("ctrl", "stim"), each = 60),
  stringsAsFactors = FALSE
)
pb <- aggregate_pseudobulk(cnt, sample_id = "donor", cell_type = "cell_type",
                           col_data = meta, min_cells = 5L,
                           normalize = "log1p_cpm")
pb
#> <gensbm_pseudobulk: 20 genes x 12 pseudobulk profiles across 2 cell types (CD4, CD8) (median 10 cells/profile, normalize = 'log1p_cpm')>
```
