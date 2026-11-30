# Explore a gene's neighbourhood interactively

Opens an interactive HTML view of a `"gensbm_network"` or
`"gensbm_layered_network"`, laid out by module
([`rgraphtool::interactive_bfs()`](https://diogro.github.io/rgraphtool/reference/interactive_bfs.html)).
Hover over or click a gene to see its neighbours up to a few steps away.

## Usage

``` r
explore_network(
  network,
  gene = NULL,
  max_dist = 2L,
  mode = c("html", "snapshot", "locator"),
  output = NULL,
  width = 760L,
  height = 560L,
  open = FALSE,
  mu = 0.35,
  main = NULL,
  ...
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- gene:

  Seed gene symbol (or vertex index). When `NULL`, defaults to the
  highest-`k_in` hub gene in `network`.

- max_dist:

  Largest number of steps from the gene that is highlighted (default
  `2L`).

- mode:

  Output mode passed to
  [`rgraphtool::interactive_bfs()`](https://diogro.github.io/rgraphtool/reference/interactive_bfs.html):
  `"html"` (default, a self-contained interactive HTML file),
  `"snapshot"`, or `"locator"`.

- output:

  Output file path for `"html"` or `"snapshot"` modes.

- width, height:

  Canvas/image dimensions in pixels.

- open:

  Whether to open HTML output in a browser when interactive (default
  `FALSE`).

- mu:

  Module-attraction strength passed to
  [`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html).

- main:

  Optional explorer title.

- ...:

  Further arguments passed to
  [`rgraphtool::interactive_bfs()`](https://diogro.github.io/rgraphtool/reference/interactive_bfs.html).

## Value

The `"rgraphtool_interactive_bfs"` object invisibly, augmented with
`source_genes` and `genes`.

## Examples

``` r
set.seed(42)
N <- 20L
Om <- diag(1, N)
for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
diag(Om) <- rowSums(abs(Om)) + 0.4
expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
rownames(expr) <- paste0("Gene", seq_len(N))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
out_html <- tempfile(fileext = ".html")
explore_network(net, gene = "Gene1", mode = "html", output = out_html)
```
