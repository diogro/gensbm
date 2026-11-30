# Heatmap of correlations between module eigengenes and traits

Plots the correlations from
[`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md),
with stars for BH-adjusted significance.

## Usage

``` r
plot_module_traits(
  assoc,
  sig_levels = c(0.001, 0.01, 0.05),
  show_values = TRUE,
  title = "Module-trait correlations",
  engine = c("auto", "ggplot", "base")
)

# S3 method for class 'gensbm_eigengene_traits'
plot(x, ...)
```

## Arguments

- assoc:

  A `"gensbm_eigengene_traits"` object returned by
  [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md).

- sig_levels:

  Length-3 numeric vector of `padj` cutoffs corresponding to `"***"`,
  `"**"`, and `"*"` (default `c(0.001, 0.01, 0.05)`).

- show_values:

  Whether to print correlation values and stars inside each cell
  (default `TRUE`).

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- x:

  A `"gensbm_eigengene_traits"` object.

- ...:

  Further arguments passed to `plot_module_traits()`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

## Examples

``` r
set.seed(1)
me <- matrix(rnorm(24 * 3), nrow = 24, ncol = 3,
             dimnames = list(NULL, c("ME1", "ME2", "ME3")))
traits <- data.frame(score = me[, 1] + rnorm(24, sd = 0.2),
                     weight = -me[, 2] + rnorm(24, sd = 0.3))
assoc <- correlate_eigengenes(me, traits)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_module_traits(assoc)
}
```
