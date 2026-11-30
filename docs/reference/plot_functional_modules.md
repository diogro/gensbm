# Plot functional modules

Plots a
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
or
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
fit. There are four views:

- `"correlation"`: the correlations between genes, with genes ordered by
  program and module. Modules show as blocks on the diagonal, and
  modules of one program as weaker blocks beside them, red or blue.
  White lines separate modules, black lines programs, and the coloured
  bars on the left and top mark the modules. A layered fit gets one
  panel per condition, with the same gene order.

- `"loadings"`: for one fit, each gene's loading on the driver of its
  module, by module. For a layered fit, each gene's loading in one
  condition against its loading in another, coloured by module. Genes
  near the diagonal follow their module equally in both conditions.

- `"eigengenes"`: the correlations between module eigengenes, with
  modules ordered by program. A layered fit gets one panel per
  condition.

- `"coherence"`: for a layered fit, the coherence of each module in each
  condition (the mean squared loading of its genes).

## Usage

``` r
plot_functional_modules(
  x,
  type = NULL,
  layers = NULL,
  title = NULL,
  max_genes = 600L,
  engine = c("auto", "ggplot", "base")
)

# S3 method for class 'gensbm_functional_modules'
plot(x, ...)
```

## Arguments

- x:

  A `"gensbm_functional_modules"` or
  `"gensbm_layered_functional_modules"` object.

- type:

  Plot type: `"correlation"`, `"loadings"`, `"eigengenes"` or
  `"coherence"`. `NULL` (default) gives `"loadings"` for one fit and
  `"coherence"` for a layered fit.

- layers:

  For a layered fit, the conditions to show, by name or position.
  `"loadings"` needs two (default: the first two); the other views show
  all conditions by default.

- title:

  Optional plot title.

- max_genes:

  For `"correlation"`, the largest number of genes drawn (default
  `600L`). With more genes in reported modules, an evenly spaced subset
  of each module is drawn, so the gene x gene matrix stays small.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- ...:

  Further arguments passed to `plot_functional_modules()`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.

## Details

Only reported modules are shown.

## Examples

``` r
data(tcga_brca_example)
brca <- tcga_brca_example
set.seed(1)
lfm <- fit_layered_functional_modules(
  brca$expr[1:60, ], condition = "sample_type", col_data = brca$col_data,
  chains = 2, sweeps = 60, independent = FALSE
)
head(as_data_frame(lfm, "modules"))
#>   group size children robustness robust coherence_normal modularity_normal
#> 1     1   25       25        1.0   TRUE        0.7872373        0.11541780
#> 2     2   20       20        0.8   TRUE        0.6287867        0.08075037
#> 3     3   15       15        1.0   TRUE        0.8879733        0.05643471
#>   coherence_tumor modularity_tumor
#> 1       0.7780000        0.1673842
#> 2       0.4722400        0.1074840
#> 3       0.7187644        0.1216357
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm)
  plot(lfm, type = "correlation")
}
```
