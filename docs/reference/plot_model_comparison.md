# Plot Bayesian/MDL model comparison across SBM classes or condition layers

Visualizes posterior model weights, description-length / evidence
deltas, or log Bayes factors from
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
or
[`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md).

## Usage

``` r
plot_model_comparison(
  comparison,
  metric = c("posterior_weight", "delta", "log_bf_vs_null"),
  title = NULL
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

- x:

  A `"gensbm_condition_comparison"` object.

- ...:

  Additional arguments passed to `plot_model_comparison()`.

## Value

A `ggplot2` object.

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
