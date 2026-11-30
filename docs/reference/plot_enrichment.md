# Plot gene-set enrichment results across modules

Plot gene-set enrichment results across modules

## Usage

``` r
plot_enrichment(
  enrichment,
  top_n = 12L,
  max_padj = 0.25,
  title = "Gene-set enrichment of modules",
  engine = c("auto", "ggplot", "base")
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

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- x:

  A `"gensbm_enrichment"` object.

- ...:

  Further arguments passed to `plot_enrichment()`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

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
