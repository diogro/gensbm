# Plot network-informed differential expression

Plots `"gensbm_direct_de"`, `"gensbm_de"` or `"gensbm_block_de"`
objects. There are four views:

- `"direct_vs_marginal"`: each gene's marginal effect against its direct
  effect given its neighbours.

- `"volcano"`: a volcano plot coloured by class (driver, propagated,
  ...) or by block.

- `"blocks"`: the eigengene and multivariate tests of each block.

- `"hierarchy"`: the SBM hierarchy coloured by direct or moderated
  effects, via
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md).

## Usage

``` r
plot_network_de(
  x,
  type = NULL,
  top_n = 12L,
  padj_threshold = 0.05,
  title = NULL,
  engine = c("auto", "ggplot", "base"),
  ...
)

# S3 method for class 'gensbm_de'
plot(x, ...)

# S3 method for class 'gensbm_direct_de'
plot(x, ...)

# S3 method for class 'gensbm_block_de'
plot(x, ...)
```

## Arguments

- x:

  A `"gensbm_direct_de"`, `"gensbm_de"`, or `"gensbm_block_de"` object.

- type:

  Plot type: `"direct_vs_marginal"`, `"volcano"`, `"blocks"`, or
  `"hierarchy"` (by default chosen from the class of `x`).

- top_n:

  Number of top genes to label in scatter/volcano plots (default `12L`).

- padj_threshold:

  Cutoff on the adjusted p-value line (default `0.05`).

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- ...:

  Further arguments passed to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  when `type = "hierarchy"`.

## Value

A `ggplot2` object, or, with base graphics, the plotted data invisibly.
For `type = "hierarchy"`, the hierarchy layout invisibly.

## Examples

``` r
data(tcga_brca_example)
net <- fit_expression_network(
  tcga_brca_example$expr,
  col_data = tcga_brca_example$col_data,
  design = ~ sample_type + age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
dde <- direct_vs_propagated_de(
  tcga_brca_example$expr, net,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor"
)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde, type = "direct_vs_marginal")
}
```
