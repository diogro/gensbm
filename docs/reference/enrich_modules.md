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
#> <gensbm_enrichment: 18 tested pairs across 3 modules & 6 gene sets (universe = 60, 1 with padj <= 0.05)>
#>  module           term overlap module_size set_size fold_enrichment  pvalue
#>      M1     Pathway_M1      11          18       18            2.04 0.00104
#>      M1   Pathway_Core       7          18       12            1.94 0.02330
#>      M3     Pathway_M3      10          19       18            1.75 0.01160
#>      M3 Pathway_Noise2       6          19       10            1.89 0.04440
#>      M2     Pathway_M2      10          23       18            1.45 0.06680
#>      M1 Pathway_Noise1       3          18       10            1.00 0.63500
#>      M1 Pathway_Noise2       3          18       10            1.00 0.63500
#>      M1     Pathway_M2       3          18       18            0.56 0.96700
#>     padj
#>  0.00625
#>  0.06980
#>  0.06990
#>  0.13300
#>  0.40100
#>  0.95200
#>  0.95200
#>  0.96700
```
