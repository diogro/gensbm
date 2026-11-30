# Plot the network on its block hierarchy

Draws the genes on a circle, grouped by block, with edges bundled along
the hierarchy
([`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html)).
It works for `"gensbm_network"` and `"gensbm_layered_network"` objects
of every model (nested SBMs, flat and planted-partition models,
`mdl_cov`/`shrink_cov` hierarchies, and layered SBMs). Edges are
coloured to match the weight model (see Details), vertices by module or
by a gene attribute, and the top hub genes can be labelled.

## Usage

``` r
# S3 method for class 'gensbm_network'
plot(x, type = c("hierarchy", "blocks", "network", "assortativity"), ...)

plot_expression_hierarchy(
  network,
  vertex_attr = NULL,
  palette = "Viridis",
  pos_col = "#2563EB",
  neg_col = "#DC2626",
  edge_col = NULL,
  edge_palette = NULL,
  edge_lwd = NULL,
  beta = 0.8,
  vertex_cex = 0.7,
  show_tree = TRUE,
  tree_col = "#729fcf",
  tree_leaves = FALSE,
  label_top = 0L,
  label_cex = 0.65,
  arc_level = NULL,
  arc_labels = TRUE,
  main = NULL,
  annotate = NULL,
  output = NULL,
  width = 7,
  height = 7,
  dpi = 150,
  engine = c("auto", "ggplot", "base"),
  ...
)
```

## Arguments

- x:

  Object to plot.

- type:

  Plot type: `"hierarchy"`, `"blocks"`, `"network"`, or
  `"assortativity"`.

- ...:

  Further arguments passed to
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html)
  (e.g. `tree_lwd`, `size_scale`, `mar`).

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- vertex_attr:

  Optional vector of length `N` (numeric or discrete, or named by gene)
  colouring genes via
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).
  When `NULL`, genes are coloured by module.

- palette:

  Palette name passed to
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html)
  when `vertex_attr` is numeric (default `"Viridis"`).

- pos_col, neg_col:

  Hues for positive and negative edges under the `"sign"` weight model
  (see Details).

- edge_col:

  Optional explicit edge colour vector or scalar overriding sign-based
  colouring.

- edge_palette:

  `NULL` (default) colours edges to match the network's `weight_model`
  (see Details). A
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  palette name instead maps the weights onto that palette over a range
  symmetric around zero.

- edge_lwd:

  Edge line widths. `NULL` (default) scales them with `|weight|` (a
  constant under `weight_model = "topology"`); a number or a vector over
  the edges sets them.

- beta:

  Edge bundling strength in `[0, 1]` (default `0.8`).

- vertex_cex:

  Vertex point size passed to
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html).

- show_tree:

  Whether to draw the overlaid SBM dendrogram tree.

- tree_col:

  Colour of the hierarchy tree (default `"#729fcf"`, the light blue
  graph-tool uses).

- tree_leaves:

  Whether the tree also links each gene to its finest module. `FALSE`
  (default) starts the tree at the finest modules, as graph-tool's
  `draw_hierarchy()` does, so it does not cover the edges near the
  circle.

- label_top:

  Integer number of top hub genes (by `k_in`) to label around the
  perimeter (`0L` suppresses labels).

- label_cex:

  Text size multiplier for perimeter gene labels.

- arc_level:

  Hierarchy level whose modules are marked by arcs outside the circle
  (`0L` = finest, as in
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)).
  `NULL` (default) draws no arcs. Level-0 arcs repeat the module colours
  of the vertices; coarser levels alternate two greys.

- arc_labels:

  `TRUE` (default) labels each arc `M<id>`, matching
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  at the same level; `FALSE` draws no labels, and a vector with one
  value per gene labels each arc with its genes' value.

- main:

  Optional plot title.

- annotate:

  Optional function of the hierarchy layout, called after drawing and
  before the plot's margins are restored, to add legends or labels in
  the plot's coordinates (the circle has radius 1). Base graphics only;
  with `ggplot2`, add layers to the returned plot.

- output:

  Optional file path exported via
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- width, height, dpi:

  Output device dimensions passed to
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

## Value

A `ggplot2` object, to which layers can be added with `+`. With base
graphics, the hierarchy layout invisibly.

## Details

Edge colours follow the `weight_model` the partition was fitted with, so
they show the part of the weights the block model used:

- `"signed"`: one diverging scale, red (negative) through grey to blue
  (positive), since sign and size form one continuous weight.

- `"magnitude"`: viridis on `|weight|`; the signs carry no block
  structure.

- `"sign"`: two hues, `neg_col` and `pos_col`, each darker for larger
  `|weight|`, since the sign is modelled per block pair.

- `"topology"`: a single grey; the weights did not enter the partition.

Networks without a weight model (other estimators, layered fits) get
viridis when every weight is non-negative and the diverging scale
otherwise.
[`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
and
[`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
use the same scales.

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
