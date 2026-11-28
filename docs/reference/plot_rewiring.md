# Visualize condition-specific co-expression rewiring diagnostics

Produces per-module rewiring summaries (`"modules"`), differential hub
scatter plots (`"hubs"`), Fisher-\\z\\ differential edge plots
(`"edges"`), or radial edge-bundled hierarchies colored by rewiring
status (`"hierarchy"`). For `type = "hierarchy"` and `type = "edges"`,
`edge_status` restricts the displayed edge classes and `separate = TRUE`
splits each status into its own panel instead of overlaying them in a
single plot.

## Usage

``` r
plot_rewiring(
  network,
  type = c("modules", "hubs", "edges", "hierarchy"),
  layers = NULL,
  top_n = 15L,
  padj_threshold = 0.05,
  n_perm = 200L,
  seed = NULL,
  title = NULL,
  edge_status = NULL,
  separate = FALSE,
  ncol = NULL,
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

- n_perm, seed:

  Permutation settings passed to
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md).

- title:

  Optional plot title.

- edge_status:

  Optional character vector specifying which edge rewiring statuses to
  display when `type` is `"hierarchy"` or `"edges"` (any subset of
  `c("conserved", "gained", "lost", "rewired", "sign_flipped")`). `NULL`
  (default) displays all present statuses.

- separate:

  Logical; if `TRUE` and `type` is `"hierarchy"` or `"edges"`, plot each
  edge rewiring status separately in its own panel (on a shared radial
  hierarchy layout for `"hierarchy"`, or faceted panels for `"edges"`).
  If `FALSE` (default), selected statuses are overlaid in a single plot.

- ncol:

  Optional positive integer number of columns when `separate = TRUE`.

- ...:

  Additional arguments forwarded to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  when `type = "hierarchy"`.

- x:

  A `"gensbm_layered_network"` object.

## Value

A `ggplot2` object for `"modules"`, `"hubs"`, and `"edges"`, the radial
hierarchy layout invisibly for `type = "hierarchy"` with
`separate = FALSE`, or a named list of hierarchy layouts invisibly for
`type = "hierarchy"` with `separate = TRUE`.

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

if (FALSE) { # \dontrun{
# Show each edge status in its own network panel
plot_rewiring(lnet, type = "hierarchy", label_top = 8L, separate = TRUE)

# Overlay only gained, lost, and sign-flipped edges in one hierarchy
plot_rewiring(lnet, type = "hierarchy",
              edge_status = c("gained", "lost", "sign_flipped"),
              label_top = 8L)
} # }
```
