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

  A `"gensbm_network"`, `"gensbm_layered_network"`,
  `"gensbm_functional_modules"`
  ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)),
  named block vector (names = gene IDs), or character vector of genes
  (when `blocks` is provided). For functional modules, only genes in a
  reported group are tested, against every fitted gene as the
  background, and module labels keep their ids.

- gene_sets:

  Either a named list of character vectors (pathway -\> genes) or a
  2-column `data.frame` in `TERM2GENE` format (column 1 = term, column 2
  = gene), compatible with `clusterProfiler` term tables. The function
  has no built-in terms and is not tied to a species;
  [`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
  builds Gene Ontology sets for any species with an annotation package.

- blocks:

  Optional integer block vector or `rgraphtool` state when `network` is
  a character vector of genes (or overriding modules in `network`).

- level:

  Hierarchy level (`0L` = finest) when extracting blocks from `network`.
  For functional modules, `0L` tests modules and `1L` programs.

- background:

  Optional character vector defining the background universe; defaults
  to `network$genes` (the exact genes entering network inference), or
  every fitted gene for functional modules.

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
#> <gensbm_enrichment: 19 tested pairs across 4 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M1    Cell_Cycle_Checkpoints      20          24       20            5.00
#>      M3       Ribosome_Biogenesis      19          24       20            4.75
#>      M2 Oxidative_Phosphorylation      18          25       20            4.32
#>      M4      Interferon_Signaling      18          47       18            2.55
#>      M4       Heat_Shock_Response      16          47       16            2.55
#>      M2         Master_Regulators       3          25       10            1.44
#>      M1      Housekeeping_Control       3          24       12            1.25
#>      M3      Housekeeping_Control       3          24       12            1.25
#>    pvalue     padj
#>  3.61e-19 1.15e-17
#>  1.39e-16 2.22e-15
#>  7.34e-14 7.83e-13
#>  4.20e-09 3.36e-08
#>  4.84e-08 3.10e-07
#>  3.46e-01 1.00e+00
#>  4.45e-01 1.00e+00
#>  4.45e-01 1.00e+00
```
