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
#> <gensbm_enrichment: 23 tested pairs across 5 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M1 Oxidative_Phosphorylation      20          24       20            5.00
#>      M5       Ribosome_Biogenesis      19          23       20            4.96
#>      M2    Cell_Cycle_Checkpoints      20          28       20            4.29
#>      M3       Heat_Shock_Response      10          21       16            3.57
#>      M4      Interferon_Signaling       9          24       18            2.50
#>      M4       Heat_Shock_Response       6          24       16            1.88
#>      M3         Master_Regulators       4          21       10            2.29
#>      M3      Interferon_Signaling       5          21       18            1.59
#>    pvalue     padj
#>  3.61e-19 1.44e-18
#>  2.92e-17 8.76e-17
#>  1.05e-16 5.27e-16
#>  1.36e-05 8.15e-05
#>  1.83e-03 9.15e-03
#>  6.71e-02 1.68e-01
#>  7.22e-02 2.17e-01
#>  1.79e-01 3.58e-01
```
