# Plot cross-validation results

Plots held-out \\R^2\\ and the agreement of the blocks between folds
(NMI) against the candidate values of density or regularization from
[`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md).

## Usage

``` r
plot_cv(
  cv,
  show_stability = TRUE,
  title = NULL,
  engine = c("auto", "ggplot", "base")
)

# S3 method for class 'gensbm_cv'
plot(x, ...)
```

## Arguments

- cv:

  A `"gensbm_cv"` object returned by
  [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md).

- show_stability:

  Whether to show cross-fold NMI stability in a second facet (default
  `TRUE`).

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- x:

  A `"gensbm_cv"` object.

- ...:

  Further arguments passed to `plot_cv()`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

## Examples

``` r
set.seed(42)
N <- 16L
M <- 50L
Om <- diag(1, N)
for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
diag(Om) <- rowSums(abs(Om)) + 0.35
expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
cv_res <- cv_expression_network(expr, k = 3L, method = "pcor_shrink",
                                density = c(0.10, 0.25))
#> Warning: pcor_shrink: every partial correlation is 0 (shrinkage intensity 1); the data hold no estimable correlation signal, so the network has no edges
#> Warning: pcor_shrink: every partial correlation is 0 (shrinkage intensity 1); the data hold no estimable correlation signal, so the network has no edges
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cv(cv_res)
}
```
