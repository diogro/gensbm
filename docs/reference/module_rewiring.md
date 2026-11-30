# Rewiring of each module between conditions

For each module, computes the overlap of its internal edges between
conditions (Jaccard index), the agreement of the partial correlations of
the shared edges, and, per layer, the internal density, the mean weight
and the share of edges that stay inside the module.

## Usage

``` r
module_rewiring(network, blocks = NULL, level = 0L, n_perm = 200L, seed = NULL)
```

## Arguments

- network:

  A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.

- blocks:

  Optional block vector or state when `network` is a
  `"gensbm_layered_graph"`.

- level:

  Hierarchy level (`0L` = finest).

- n_perm:

  Number of condition-label permutations used to calibrate the two-layer
  Jaccard overlap (default `200L`; `0L` skips testing).

- seed:

  Optional integer seed for the permutations.

## Value

A `data.frame` ordered from most rewired to most conserved (by
`pvalue_rewired` when tested, otherwise lowest `mean_jaccard`, highest
`max_delta_z`). Blocks with no within-block edges in any layer have
`mean_jaccard = NA` (undefined) and sort last.

## Details

Overlap of density-thresholded graphs depends on sample size and module
size even when nothing changes. For two `pcor_shrink` layers, each
module's within-module edge Jaccard is therefore compared with a
permutation null (condition labels reshuffled over the pooled
residualized samples, each layer's thresholding replayed): `z_jaccard`
is its standardized difference from the null mean (negative = less
overlap than expected without rewiring), and `pvalue_rewired` /
`padj_rewired` are one-sided.

For a graph built with `genes = "union"`, the overlap statistics use the
genes measured in every layer, with each layer re-estimated on them (see
[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)).
`size_shared` is the number of such genes per module, `size` the full
module size, and `n_measured_<layer>` the module genes measured in each
layer. Modules with fewer than 2 shared genes are dropped.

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
module_rewiring(lnet)
#>   block size mean_jaccard mean_z_cor max_delta_density max_delta_z edges_ctrl
#> 1     1   20   0.09090909  0.1453994                 0 0.001912235         48
#>   density_ctrl mean_z_ctrl in_frac_ctrl edges_treat density_treat mean_z_treat
#> 1    0.2526316 -0.01997176            1          48     0.2526316    -0.021884
#>   in_frac_treat null_mean_jaccard z_jaccard pvalue_rewired padj_rewired
#> 1             1         0.1252254 -1.157436      0.1235471    0.1235471
```
