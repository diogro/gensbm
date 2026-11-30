# Plot the uncertainty of each gene's module

Draws each gene of a `"gensbm_posterior"` object
([`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md))
as a pie chart of its posterior block probabilities, with
[`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html),
so genes that sit between modules stand out.

## Usage

``` r
# S3 method for class 'gensbm_posterior'
plot(x, ...)

plot_module_marginals(
  posterior,
  genes = NULL,
  module = NULL,
  max_genes = 60L,
  radius = 0.04,
  palette = NULL,
  mu = 0.35,
  label_bridges = TRUE,
  label_cex = 0.65,
  main = NULL,
  output = NULL,
  width = 7,
  height = 6,
  dpi = 150,
  engine = c("auto", "ggplot", "base"),
  ...
)
```

## Arguments

- x:

  A `"gensbm_posterior"` object.

- ...:

  Further arguments passed to
  [`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html).

- posterior:

  A `"gensbm_posterior"` object from
  [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md).

- genes:

  Optional character vector of gene symbols or integer indices to plot.

- module:

  Optional integer consensus module ID(s) to subset.

- max_genes:

  Maximum number of genes to display when `genes` and `module` are both
  `NULL` (default `60L`); larger networks prioritize bridge genes and
  top hub genes.

- radius:

  Pie-chart vertex radius passed to
  [`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html).

- palette:

  Optional module colour vector passed to
  [`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html).

- mu:

  Module-attraction strength passed to
  [`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html).

- label_bridges:

  Whether to label bridge genes (or all genes when `<= 30` genes are
  shown).

- label_cex:

  Text size multiplier for gene labels.

- main:

  Optional plot title.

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

A `ggplot2` object, or, with base graphics, the list returned by
[`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html)
invisibly.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 40L
Om <- diag(1, N)
for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
diag(Om) <- rowSums(abs(Om)) + 0.4
expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
post <- sample_module_posterior(net, nsamples = 15L, thin = 2L, burnin = 10L)
plot_module_marginals(post)
```
