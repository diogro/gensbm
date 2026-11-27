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
#> <gensbm_enrichment: 18 tested pairs across 4 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M2    Cell_Cycle_Checkpoints      20          24       20            5.00
#>      M3 Oxidative_Phosphorylation      20          24       20            5.00
#>      M1       Ribosome_Biogenesis      19          24       20            4.75
#>      M4      Interferon_Signaling      18          48       18            2.50
#>      M4       Heat_Shock_Response      16          48       16            2.50
#>      M4         Master_Regulators       6          48       10            1.50
#>      M1      Housekeeping_Control       3          24       12            1.25
#>      M1         Random_Background       3          24       12            1.25
#>    pvalue     padj
#>  3.61e-19 1.44e-18
#>  3.61e-19 1.44e-18
#>  1.39e-16 5.55e-16
#>  6.73e-09 4.04e-08
#>  7.26e-08 2.18e-07
#>  1.56e-01 3.12e-01
#>  4.45e-01 5.93e-01
#>  4.45e-01 5.93e-01
```
