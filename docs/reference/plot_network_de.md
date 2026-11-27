# Visualize network- and block-informed differential expression

Renders four complementary diagnostic views for `"gensbm_direct_de"`,
`"gensbm_de"`, or `"gensbm_block_de"` objects:

- `"direct_vs_marginal"`: scatter comparing marginal OLS effects against
  Markov-blanket direct effects (separating upstream drivers from
  propagated responders).

- `"volcano"`: signed differential expression volcano plot colored by
  network driver class or SBM module.

- `"blocks"`: module-level directional vs. multivariate DE lollipop
  profile.

- `"hierarchy"`: radial edge-bundled SBM hierarchy colored by direct or
  moderated DE effects via
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md).

## Usage

``` r
plot_network_de(
  x,
  type = NULL,
  top_n = 12L,
  padj_threshold = 0.05,
  title = NULL,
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

  Visualization type: `"direct_vs_marginal"`, `"volcano"`, `"blocks"`,
  or `"hierarchy"` (default chosen sensibly from `class(x)`).

- top_n:

  Number of top genes to label in scatter/volcano plots (default `12L`).

- padj_threshold:

  BH FDR cutoff line (default `0.05`).

- title:

  Optional plot title.

- ...:

  Additional arguments forwarded to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  when `type = "hierarchy"`.

## Value

A `ggplot2` object, or the radial hierarchy layout invisibly for
`type = "hierarchy"`.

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
