# Plot a module-eigengene vs. trait correlation heatmap

Visualizes signed correlations returned by
[`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
with Benjamini-Hochberg FDR significance stars.

## Usage

``` r
plot_module_traits(
  assoc,
  sig_levels = c(0.001, 0.01, 0.05),
  show_values = TRUE,
  title = "Module-Trait Associations"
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

  Logical; whether to print correlation values and stars inside each
  cell (default `TRUE`).

- title:

  Optional plot title.

- x:

  A `"gensbm_eigengene_traits"` object.

- ...:

  Additional arguments passed to `plot_module_traits()`.

## Value

A `ggplot2` object.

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
