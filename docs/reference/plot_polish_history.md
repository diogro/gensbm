# Plot the description length during polishing

Plots the description length at each sweep from
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
run with `history = TRUE`, and the inverse temperature `beta` when it
was recorded (for example with `method = "anneal"`).

## Usage

``` r
plot_polish_history(
  network,
  title = NULL,
  engine = c("auto", "ggplot", "base")
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` polished with
  `history = TRUE`.

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

## Examples

``` r
set.seed(42)
N <- 20L
Om <- matrix(0, N, N)
for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
diag(Om) <- rowSums(abs(Om)) + 0.2
expr <- t(matrix(rnorm(36 * N), 36, N) %*% chol(solve(Om)))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.2,
                              polish = "anneal",
                              polish_args = list(niter = 8L, wait = 10L,
                                                 max_niter = 30L, history = TRUE))
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_polish_history(net)
}
```
