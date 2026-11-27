# Aggregate single-cell counts into donor x cell-type pseudobulk profiles

Aggregates cell-level count matrices (including sparse `Matrix` objects,
`SummarizedExperiment` / `SingleCellExperiment`, or `DGEList`) into
pseudobulk counts per donor (and optionally per cell type), filtering
low-cell groups and returning aligned `by_cell_type` matrices ready for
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
  normalize = c("none", "log1p_cpm")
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
  (default) or `"log1p_cpm"`.

## Value

An S3 object of class `"gensbm_pseudobulk"` containing `expr`,
`col_data`, `by_cell_type` (when `cell_type` is supplied), `n_cells`,
and `normalize`.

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
