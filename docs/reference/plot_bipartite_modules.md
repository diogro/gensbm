# Plot gene-by-pathway / regulator bipartite module structure

Builds a bipartite gene x gene-set incidence graph from a fitted
`"gensbm_network"` or `"gensbm_layered_network"` and a named collection
of pathways or regulons, and renders it with
[`rgraphtool::plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.html).

## Usage

``` r
plot_bipartite_modules(
  network,
  gene_sets,
  type = c("matrix", "meso", "network"),
  fit_sbm = FALSE,
  min_overlap = 1L,
  dim_labels = c("Gene", "Pathway"),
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

- gene_sets:

  Either a named list of character vectors (pathway -\> genes) or a
  numeric/logical `genes x pathways` incidence matrix with row names.

- type:

  Plot type passed to
  [`rgraphtool::plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.html):
  `"matrix"` (default), `"meso"`, or `"network"`.

- fit_sbm:

  Logical; if `TRUE`, fits a joint bipartite SBM via
  [`rgraphtool::minimize_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.html);
  if `FALSE` (default), orders genes by their inferred co-expression
  modules.

- min_overlap:

  Minimum number of network genes required in a pathway to include it
  (default `1L`).

- dim_labels:

  Length-2 labels for rows and columns (default `c("Gene", "Pathway")`).

- main:

  Optional plot title.

- output:

  Optional file path exported via
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- width, height, dpi:

  Output device dimensions passed to
  [`rgraphtool::save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html).

- ...:

  Additional arguments forwarded to
  [`rgraphtool::plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.html).

## Value

A list with `state` (the bipartite state) and `incidence` (the filtered
gene x pathway matrix) invisibly.

## Examples

``` r
set.seed(42)
N <- 16L
Om <- diag(1, N)
for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
diag(Om) <- rowSums(abs(Om)) + 0.4
expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
rownames(expr) <- paste0("G", seq_len(N))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
gs <- list(PathwayA = paste0("G", 1:8), PathwayB = paste0("G", 9:16))
plot_bipartite_modules(net, gs, type = "matrix")
```
