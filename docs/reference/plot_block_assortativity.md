# Plot the assortativity of each block

Plots the result of
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md),
or computes it first from a network or state. There are three views:
`"profile"` (one point per block, sorted), `"mixing"` (a block-by-block
heatmap) and `"scatter"` (each block's observed share of internal stubs
against the share expected under the null).

## Usage

``` r
plot_block_assortativity(
  x,
  type = c("profile", "mixing", "scatter"),
  metric = c("assortativity", "stub_fraction", "edge_fraction", "log2_affinity",
    "modularity_contrib", "z_score"),
  mixing_metric = c("prop", "log2_affinity", "count"),
  order_by = c("assortativity", "block", "size", "affinity"),
  show_values = TRUE,
  show_global = TRUE,
  sig_levels = c(0.001, 0.01, 0.05),
  title = NULL,
  engine = c("auto", "ggplot", "base"),
  ...
)

# S3 method for class 'gensbm_block_assortativity'
plot(x, ...)
```

## Arguments

- x:

  A `"gensbm_block_assortativity"` object or any input accepted by
  [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md).

- type:

  Plot type: `"profile"` (default), `"mixing"`, or `"scatter"`.

- metric:

  Column to plot in `type = "profile"`: `"assortativity"` (default),
  `"stub_fraction"`, `"edge_fraction"`, `"log2_affinity"`,
  `"modularity_contrib"`, or `"z_score"`.

- mixing_metric:

  Matrix values shown in `type = "mixing"`: `"prop"` (row-normalized
  stub fraction, default), `"log2_affinity"`, or `"count"`.

- order_by:

  Block ordering: `"assortativity"` (default), `"block"`, `"size"`, or
  `"affinity"`.

- show_values:

  Whether to annotate numeric values on lollipops or heatmap tiles
  (default `TRUE`).

- show_global:

  Whether to draw a vertical dotted reference line for global Newman
  \\r\\ (or global internal stub fraction) in `type = "profile"`
  (default `TRUE`).

- sig_levels:

  Length-3 numeric vector of `padj` cutoffs for significance stars
  `"***"`, `"**"`, `"*"` (default `c(0.001, 0.01, 0.05)`).

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- ...:

  Further arguments passed to
  [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
  when `x` is not already a `"gensbm_block_assortativity"` object.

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
ba <- block_assortativity(net)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot_block_assortativity(ba, type = "profile"))
  print(plot_block_assortativity(ba, type = "mixing"))
  print(plot_block_assortativity(ba, type = "scatter"))
}


```
