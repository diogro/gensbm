# Test for differential partial correlations per edge between two conditions

Tests every edge present in at least one of the two compared layers for
a change in Fisher-\\z\\ partial correlation, adjusts p-values via
Benjamini-Hochberg FDR, and classifies edges as `"gained"`, `"lost"`,
`"sign_flipped"`, `"rewired"`, or `"conserved"` (plus `"new"` and
`"dropped"` for edges of genes measured in only one layer).

## Usage

``` r
differential_edges(
  network,
  layers = NULL,
  blocks = NULL,
  level = 0L,
  padj_threshold = 0.05,
  n_perm = 200L,
  seed = NULL,
  pairs = c("union", "pooled")
)
```

## Arguments

- network:

  A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.

- layers:

  Optional length-2 character or integer vector selecting the two layers
  to compare (defaults to the first two layers).

- blocks:

  Optional block vector or state when `network` is a
  `"gensbm_layered_graph"`.

- level:

  Hierarchy level (`0L` = finest).

- padj_threshold:

  BH FDR cutoff for calling an edge changed (default `0.05`).

- n_perm:

  Number of condition-label permutations used to calibrate the null
  (default `200L`). `0L` uses the analytic Fisher-\\z\\ standard error,
  which is badly miscalibrated for shrinkage estimates and is kept only
  for speed and backward comparison.

- seed:

  Optional integer seed for the permutations.

- pairs:

  Which pairs to test: `"pooled"` (default) or `"union"` (see Details).

## Value

A `data.frame` sorted by `padj` ascending and `abs(delta_z)` descending,
with `null_sd` (the permutation null SD of `delta_z`) and `measured`
(`"both"`, or `"a_only"` / `"b_only"` for untested edges of genes
measured in one layer only).

## Details

Shrinkage partial correlations do not follow the textbook Fisher-\\z\\
variance \\1/(n-3)\\: shrinkage pulls them towards zero by an amount
that depends on sample size. The null distribution of \\\Delta z\\ is
therefore calibrated by permuting condition labels over the pooled
(per-condition residualized) samples and recomputing both partial
correlation matrices with the same shrinkage intensity. Each edge's null
variance is its permutation variance, lightly pooled towards the average
over edges. An edge is only called `"gained"`, `"lost"`, `"rewired"` or
`"sign_flipped"` when its change is significant; otherwise it is
`"conserved"`, whatever its presence in each layer's thresholded graph.
Union-graph edges were selected for being large in at least one layer,
which inflates their \\\Delta z\\ (in simulations about 45% of null
edges present in only one layer had p \< 0.05 against an unselected
null). With `pairs = "union"` (default) and density-thresholded
`pcor_shrink` layers, every permutation replays the same per-layer
thresholding, and each edge's \\\|\Delta z\|\\ is compared with the
permutation null of \\\|\Delta z\|\\ among pairs selected the same way
(present in one layer graph, or in both). `pairs = "pooled"` instead
tests the strongest pairs of the pooled partial correlation (as many as
union edges), which is independent of the difference under the null; it
is blind to sign flips, which cancel in the pooled estimate.

For a graph built with `genes = "union"`, the shift tests use the genes
measured in both layers: both layers' partial correlations are
re-estimated on those genes (so they condition on the same gene set) and
the thresholding is replayed there. Edges of a gene measured in only one
layer have no counterpart to compare with. They are appended untested,
as `"new"` (an edge of layer b, with a gene missing from layer a) or
`"dropped"` (an edge of layer a, with a gene missing from layer b), with
`NA` p-values. The test family, and so the BH adjustment, covers the
shared-gene pairs only.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 30L
g_true <- rgraphtool::graph_create(N, directed = FALSE)
rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
                                           n_samples = M, burnin = 80L,
                                           mode = "equilibrium")
e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
                                           n_samples = M, burnin = 80L,
                                           mode = "equilibrium")
rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
head(differential_edges(lnet))
#>   from to from_gene to_gene present_a present_b    weight_a    weight_b
#> 1    7 18        G7     G18      TRUE     FALSE  0.12885132 -0.06028408
#> 2   10 16       G10     G16     FALSE      TRUE  0.02337197 -0.15789235
#> 3   11 20       G11     G20      TRUE      TRUE -0.13144950  0.07465471
#> 4    2 17        G2     G17      TRUE      TRUE  0.10277469 -0.09204079
#> 5   10 12       G10     G12     FALSE      TRUE -0.06160548  0.09249971
#> 6    5 20        G5     G20     FALSE      TRUE  0.03706497 -0.11581824
#>           z_a         z_b    delta_z    null_sd    z_stat      pvalue      padj
#> 1  0.12957161 -0.06035727 -0.1899289 0.09271024 -2.048629 0.007357367 0.5003010
#> 2  0.02337623 -0.15922442 -0.1826006 0.09271024 -1.969584 0.011370477 0.5003010
#> 3 -0.13221455  0.07479386  0.2070084 0.09219942  2.245225 0.049388523 0.7250351
#> 4  0.10313885 -0.09230203 -0.1954409 0.09219942 -2.119763 0.071025400 0.7250351
#> 5 -0.06168359  0.09276488  0.1544485 0.09271024  1.665927 0.049695673 0.7250351
#> 6  0.03708195 -0.11634030 -0.1534223 0.09271024 -1.654858 0.051702227 0.7250351
#>      status measured same_block layer_a layer_b
#> 1 conserved     both       TRUE    ctrl   treat
#> 2 conserved     both       TRUE    ctrl   treat
#> 3 conserved     both       TRUE    ctrl   treat
#> 4 conserved     both       TRUE    ctrl   treat
#> 5 conserved     both       TRUE    ctrl   treat
#> 6 conserved     both       TRUE    ctrl   treat
```
