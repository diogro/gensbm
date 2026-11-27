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
  method = "pcor_shrink",
  density = 0.025
)
enr <- enrich_modules(net, example_expression$gene_sets)
enr
#> <gensbm_enrichment: 17 tested pairs across 4 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M3 Oxidative_Phosphorylation      20          25       20            4.80
#>      M2    Cell_Cycle_Checkpoints      20          25       20            4.80
#>      M4       Ribosome_Biogenesis      19          23       20            4.96
#>      M1      Interferon_Signaling      18          47       18            2.55
#>      M1       Heat_Shock_Response      16          47       16            2.55
#>      M1         Master_Regulators       6          47       10            1.53
#>      M4      Housekeeping_Control       3          23       12            1.30
#>      M4         Random_Background       3          23       12            1.30
#>    pvalue     padj
#>  1.80e-18 7.21e-18
#>  1.80e-18 9.02e-18
#>  2.92e-17 8.76e-17
#>  4.20e-09 2.10e-08
#>  4.84e-08 1.21e-07
#>  1.42e-01 2.37e-01
#>  4.14e-01 4.14e-01
#>  4.14e-01 4.14e-01
```
