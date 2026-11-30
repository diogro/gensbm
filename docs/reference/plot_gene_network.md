# Plot the gene network, or one module of it

Lays the genes out with
[`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html),
pulling the genes of a module together. Vertex size is connectivity
within the module (`k_in`), colour is the module or a gene attribute,
and the top hub genes can be highlighted.

## Usage

``` r
plot_gene_network(
  network,
  module = NULL,
  top_genes = NULL,
  vertex_attr = NULL,
  highlight_hubs = 5L,
  palette = "Viridis",
  mu = 0.35,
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

- module:

  Optional integer vector of module IDs to focus on.

- top_genes:

  Optional positive integer selecting the top `k_in` hubs, or a
  character vector of gene symbols to plot.

- vertex_attr:

  Optional vector of length `N` (or named by gene) colouring vertices
  via
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html)
  / `ggplot2`.

- highlight_hubs:

  Integer number of top `k_in` hubs in the plotted subnetwork to
  highlight with halos and labels (default `5L`).

- palette:

  Palette name for continuous `vertex_attr` (default `"Viridis"`).

- mu:

  Module-attraction strength passed to
  [`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html)
  (default `0.35`).

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- show_labels:

  Whether to label vertices (hubs only when `n > 35`, all vertices when
  smaller).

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

A `ggplot2` object when `engine = "ggplot"`, or an invisible list
(`graph`, `pos`, `genes`, `hubs`) when `engine = "base"`.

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
  plot_gene_network(net)
}
```
