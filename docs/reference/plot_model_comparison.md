# Plot a comparison of block models

Plots posterior model weights, differences in description length or
evidence, or log Bayes factors, from
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
or
[`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md).

## Usage

``` r
plot_model_comparison(
  comparison,
  metric = c("posterior_weight", "delta", "log_bf_vs_null"),
  title = NULL,
  engine = c("auto", "ggplot", "base")
)

# S3 method for class 'gensbm_model_comparison'
plot(x, ...)

# S3 method for class 'gensbm_condition_comparison'
plot(x, ...)
```

## Arguments

- comparison:

  A `"gensbm_model_comparison"` or `"gensbm_condition_comparison"`
  object.

- metric:

  Metric to display: `"posterior_weight"` (default), `"delta"`, or
  `"log_bf_vs_null"`.

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- x:

  A `"gensbm_condition_comparison"` object.

- ...:

  Further arguments passed to `plot_model_comparison()`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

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
cmp <- compare_expression_models(net)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_model_comparison(cmp)
}
```
