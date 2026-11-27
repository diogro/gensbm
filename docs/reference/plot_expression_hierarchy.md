# Plot a radial edge-bundled co-expression SBM hierarchy

Wraps
[`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html)
for fitted `"gensbm_network"` or `"gensbm_layered_network"` objects
(across nested SBMs, flat/PP models, `mdl_cov`/`shrink_cov` block
hierarchies, and multilayer SBMs). Edges are colored by
partial-correlation sign by default, vertices by module or custom gene
attribute, and top hub genes can be labeled around the perimeter.

## Usage

``` r
# S3 method for class 'gensbm_network'
plot(x, type = c("hierarchy", "blocks", "network", "assortativity"), ...)

plot_expression_hierarchy(
  network,
  vertex_attr = NULL,
  palette = "Viridis",
  pos_col = grDevices::adjustcolor("#2563EB", 0.35),
  neg_col = grDevices::adjustcolor("#DC2626", 0.35),
  edge_col = NULL,
  beta = 0.8,
  vertex_cex = 0.7,
  show_tree = TRUE,
  label_top = 0L,
  label_cex = 0.65,
  main = NULL,
  output = NULL,
  width = 7,
  height = 7,
  dpi = 150,
  ...
)
```

## Arguments

- x:

  Object to plot.

- type:

  Visualization view: `"hierarchy"`, `"blocks"`, `"network"`, or
  `"assortativity"`.

- ...:

  Additional arguments forwarded to
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html).

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- vertex_attr:

  Optional vector of length `N` (numeric or discrete, or named by gene)
  coloring genes via
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).
  When `NULL`, genes are colored by module.

- palette:

  Palette name passed to
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html)
  when `vertex_attr` is numeric (default `"Viridis"`).

- pos_col, neg_col:

  Colors for positive and negative partial-correlation edges when
  `edge_col = NULL`.

- edge_col:

  Optional explicit edge color vector or scalar overriding sign-based
  coloring.

- beta:

  Edge bundling strength in `[0, 1]` (default `0.8`).

- vertex_cex:

  Vertex point size passed to
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html).

- show_tree:

  Logical; whether to draw the overlaid SBM dendrogram tree.

- label_top:

  Integer number of top hub genes (by `k_in`) to label around the
  perimeter (`0L` suppresses labels).

- label_cex:

  Text size multiplier for perimeter gene labels.

- main:

  Optional plot title.

- output:

  Optional file path exported via
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- width, height, dpi:

  Output device dimensions passed to
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

## Value

The hierarchy layout coordinates invisibly.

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
plot_expression_hierarchy(net, label_top = 4L)
```
