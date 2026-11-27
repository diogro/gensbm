# Exact hypergeometric gene-set enrichment per SBM module

Tests every inferred co-expression module for over-representation
against a collection of pathways, GO terms, or regulons using an exact
hypergeometric test
([`stats::phyper()`](https://rdrr.io/r/stats/Hypergeometric.html))
strictly conditioned on the filtered network gene universe (avoiding
genome-wide background inflation).

## Usage

``` r
enrich_modules(
  network,
  gene_sets,
  blocks = NULL,
  level = 0L,
  background = NULL,
  min_set_size = 3L,
  max_set_size = 500L,
  min_overlap = 1L,
  padj_method = "BH"
)
```

## Arguments

- network:

  A `"gensbm_network"`, `"gensbm_layered_network"`, named block vector
  (names = gene IDs), or character vector of genes (when `blocks` is
  provided).

- gene_sets:

  Either a named list of character vectors (pathway -\> genes) or a
  2-column `data.frame` in `TERM2GENE` format (column 1 = term, column 2
  = gene), compatible with `clusterProfiler` term tables.

- blocks:

  Optional integer block vector or `rgraphtool` state when `network` is
  a character vector of genes (or overriding modules in `network`).

- level:

  Hierarchy level (`0L` = finest) when extracting blocks from `network`.

- background:

  Optional character vector defining the background universe; defaults
  to `network$genes` (the exact genes entering network inference).

- min_set_size, max_set_size:

  Minimum and maximum gene-set size after intersecting with `background`
  (defaults `3L` and `500L`).

- min_overlap:

  Minimum overlapping genes required to report a `(module, term)` test
  row (default `1L`).

- padj_method:

  Multiple-testing adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An S3 object of class `"gensbm_enrichment"` containing `table` (sorted
by `padj`, `pvalue`, and descending `fold_enrichment`), `universe_size`,
`n_modules`, `n_sets`, and `padj_method`.

## Examples

``` r
data(example_expression)
net <- fit_expression_network(
  example_expression$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  density = 0.06
)
enr <- enrich_modules(net, example_expression$gene_sets)
enr
#> <gensbm_enrichment: 17 tested pairs across 3 modules & 6 gene sets (universe = 60, 2 with padj <= 0.05)>
#>  module           term overlap module_size set_size fold_enrichment  pvalue
#>      M2   Pathway_Core       8          16       12            2.50 0.00136
#>      M2     Pathway_M1      10          16       18            2.08 0.00173
#>      M3     Pathway_M3      12          26       18            1.54 0.01770
#>      M3 Pathway_Noise2       6          26       10            1.38 0.20700
#>      M1     Pathway_M2       8          18       18            1.48 0.09970
#>      M3 Pathway_Noise1       5          26       10            1.15 0.45000
#>      M3     Pathway_M2       8          26       18            1.03 0.56600
#>      M1   Pathway_Core       4          18       12            1.11 0.51600
#>     padj
#>  0.00519
#>  0.00519
#>  0.08850
#>  0.51700
#>  0.59800
#>  0.70700
#>  0.70700
#>  0.98000
```
