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
  row (default `1L`). Filtering happens after multiple-testing
  adjustment, so it does not shrink the family.

- padj_method:

  Multiple-testing adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) (default
  `"BH"`).

## Value

An S3 object of class `"gensbm_enrichment"` containing `table` (sorted
by `padj`, `pvalue`, and descending `fold_enrichment`), `universe_size`,
`n_modules`, `n_sets`, `n_tests`, and `padj_method`. `padj` adjusts over
every (module, gene set) pair that passes the set-size filters,
including pairs with no overlap; `padj_module` adjusts within each
module. `padj_global` is kept as an alias of `padj`.

## Examples

``` r
data(example_expression)
net <- fit_expression_network(
  example_expression$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  method = "pcor_shrink",
  density = 0.025
)
enr <- enrich_modules(net, example_expression$gene_sets)
enr
#> <gensbm_enrichment: 18 tested pairs across 4 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M3    Cell_Cycle_Checkpoints      20          24       20            5.00
#>      M2 Oxidative_Phosphorylation      20          25       20            4.80
#>      M4       Heat_Shock_Response      15          19       16            5.92
#>      M1       Ribosome_Biogenesis      20          52       20            2.31
#>      M1      Interferon_Signaling      18          52       18            2.31
#>      M1         Random_Background       6          52       12            1.15
#>      M3      Housekeeping_Control       3          24       12            1.25
#>      M1         Master_Regulators       5          52       10            1.15
#>    pvalue     padj
#>  3.61e-19 1.15e-17
#>  1.80e-18 2.89e-17
#>  1.26e-14 1.35e-13
#>  4.28e-09 3.42e-08
#>  3.93e-08 2.51e-07
#>  4.23e-01 1.00e+00
#>  4.45e-01 1.00e+00
#>  4.51e-01 1.00e+00
```
