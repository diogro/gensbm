# Plot gene-set enrichment results across modules

Plot gene-set enrichment results across modules

## Usage

``` r
plot_enrichment(
  enrichment,
  top_n = 12L,
  max_padj = 0.25,
  title = "Module Gene-Set Enrichment"
)

# S3 method for class 'gensbm_enrichment'
plot(x, ...)
```

## Arguments

- enrichment:

  A `"gensbm_enrichment"` object from
  [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md).

- top_n:

  Maximum number of top enriched module-term pairs to display (default
  `12L`).

- max_padj:

  Optional BH-adjusted p-value filter (falls back to top `top_n` by
  `pvalue` when zero pairs meet `max_padj`).

- title:

  Plot title.

- x:

  A `"gensbm_enrichment"` object.

- ...:

  Additional arguments forwarded to `plot_enrichment()`.

## Value

A `ggplot2` object.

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
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_enrichment(enr)
}
```
