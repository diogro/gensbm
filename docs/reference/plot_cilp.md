# Plot CILP results

Plots the results of
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md) or
[`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md).
There are five views:

- `"blocks"`: the shift in each block's coherence, with 95% `HC3`
  confidence intervals and stars for BH-adjusted significance.

- `"matrix"`: a \\B \times B\\ heatmap of the shifts within and between
  blocks (`scope = "block_pairs"`).

- `"edges"`: for single pairs (`scope = "edges"` or `"within_blocks"`),
  the mean product (`mean_product`) against its shift (`estimate`).

- `"trajectory"`: each sample's block coherence against the predictor,
  categorical or continuous.

- `"hierarchy"`: the SBM hierarchy with edges coloured as decoherent or
  hypercoherent. The SBM tree is hidden by default so the edges stay
  visible; pass `show_tree = TRUE` to draw it (in light grey unless
  `tree_col` is given).

## Usage

``` r
plot_cilp(
  x,
  type = NULL,
  block = NULL,
  top_n = 12L,
  padj_threshold = 0.05,
  title = NULL,
  engine = c("auto", "ggplot", "base"),
  ...
)

# S3 method for class 'gensbm_cilp'
plot(x, ...)

# S3 method for class 'gensbm_decoherence'
plot(x, ...)
```

## Arguments

- x:

  A `"gensbm_cilp"` or `"gensbm_decoherence"` object.

- type:

  Plot type: `"blocks"`, `"matrix"`, `"edges"`, `"trajectory"`, or
  `"hierarchy"` (auto-selected from `x` when `NULL`).

- block:

  Optional module/block filter (for `"trajectory"` or `"edges"`).

- top_n:

  Number of top shifted edges to label in `type = "edges"` (default
  `12L`).

- padj_threshold:

  Cutoff on the adjusted p-value (default `0.05`).

- title:

  Optional plot title.

- engine:

  Plotting engine. `"auto"` (default) uses `ggplot2` when it is
  installed and base graphics otherwise; `"ggplot"` and `"base"` force
  one. Both draw the same figure.

- ...:

  Further arguments passed to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  when `type = "hierarchy"` (e.g. `label_top`, `arc_level`, or
  `show_tree = TRUE`, which defaults to `FALSE` here).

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
cilp_blk <- fit_cilp(
  tcga_brca_example$expr, net,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  strata = "sample_type",
  scope = "blocks"
)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_blk, type = "blocks")
}
```
