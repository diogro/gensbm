# Visualize condition-specific co-expression rewiring diagnostics

Produces per-module rewiring summaries (`"modules"`), differential hub
scatter plots (`"hubs"`), Fisher-\\(z\\) differential edge plots
(`"edges"`), or radial edge-bundled hierarchies colored by rewiring
status (`"hierarchy"`).

## Usage

``` r
plot_rewiring(
  network,
  type = c("modules", "hubs", "edges", "hierarchy"),
  layers = NULL,
  top_n = 15L,
  padj_threshold = 0.05,
  title = NULL,
  ...
)

# S3 method for class 'gensbm_layered_network'
plot(x, type = c("rewiring", "hierarchy", "blocks", "assortativity"), ...)
```

## Arguments

- network:

  A `"gensbm_layered_network"` (or `"gensbm_layered_graph"` for `type`
  in `c("hubs", "edges")`, or `"modules"` when `blocks` is supplied).

- type:

  Visualization view: `"rewiring"`, `"hierarchy"`, `"blocks"`, or
  `"assortativity"`.

- layers:

  Optional length-2 character or integer layer selector passed to
  [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  and
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md).

- top_n:

  Number of top differential hubs (or modules) to label (default `15L`).

- padj_threshold:

  BH FDR cutoff passed to
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  (default `0.05`).

- title:

  Optional plot title.

- ...:

  Additional arguments forwarded to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  when `type = "hierarchy"`.

- x:

  A `"gensbm_layered_network"` object.

## Value

A `ggplot2` object for `"modules"`, `"hubs"`, and `"edges"`, or the
radial hierarchy layout invisibly for `"hierarchy"`.

## Examples

``` r
set.seed(42)
N <- 16L
M <- 25L
Om1 <- diag(1, N)
for (i in 1:7) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.4
for (i in 9:15) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.4
diag(Om1) <- rowSums(abs(Om1)) + 0.35
Om2 <- Om1
Om2[9, 10] <- Om2[10, 9] <- 0.4
e1 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om1)))
e2 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om2)))
rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_rewiring(lnet, type = "edges")
}
```
