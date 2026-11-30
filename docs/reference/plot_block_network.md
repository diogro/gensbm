# Plot the network of modules

Contracts the genes of each module into one vertex and shows module
sizes, connections within and between modules, and optionally a module
attribute such as a trait correlation. Uses
[`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html)
with `ggplot2` (or base
[`rgraphtool::plot_graph()`](https://diogro.github.io/rgraphtool/reference/plot_graph.html)).
It stays readable for networks of thousands of genes.

## Usage

``` r
plot_block_network(
  network,
  level = 0L,
  node_color = NULL,
  min_module_size = 1L,
  palette = "RdBu",
  engine = c("auto", "ggplot", "base"),
  show_labels = TRUE,
  main = NULL,
  output = NULL,
  width = 7,
  height = 5,
  dpi = 150,
  ...
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- level:

  Hierarchy level (`0L` = finest) at which to contract modules.

- node_color:

  Optional numeric or discrete vector (length equal to the number of
  kept modules, or named e.g. `"ME1"`, `"M1"`, or `"1"`) colouring
  module nodes.

- min_module_size:

  Minimum number of genes required to include a module (default `1L`).

- palette:

  Palette name for continuous `node_color` (default `"RdBu"`).

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- show_labels:

  Whether to label modules (`M<block> (n=<size>)`).

- main:

  Optional plot title.

- output:

  Optional file path exported via
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- width, height, dpi:

  Output device dimensions passed to
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- ...:

  Further arguments passed to
  [`rgraphtool::plot_graph()`](https://diogro.github.io/rgraphtool/reference/plot_graph.html)
  when `engine = "base"`.

## Value

A `ggplot2` object when `engine = "ggplot"`, or an invisible summary
list (`graph`, `pos`, `nodes`, `edges`) when `engine = "base"`.

## Examples

``` r
set.seed(42)
N <- 20L
Om <- diag(1, N)
for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
diag(Om) <- rowSums(abs(Om)) + 0.4
expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_network(net)
}
```
