# Summarize per-module co-expression rewiring across conditions

Computes per-module cross-condition internal edge Jaccard overlap,
shared partial-correlation consistency, and per-layer internal density,
mean weight, and intramodular edge fraction.

## Usage

``` r
module_rewiring(network, blocks = NULL, level = 0L)
```

## Arguments

- network:

  A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.

- blocks:

  Optional block vector or state when `network` is a
  `"gensbm_layered_graph"`.

- level:

  Hierarchy level (`0L` = finest).

## Value

A `data.frame` ordered from most rewired (lowest `mean_jaccard`, highest
`max_delta_z`) to most conserved.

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
#> 1     1   20    0.1034483  0.1357555                 0 0.001991237         48
#>   density_ctrl mean_z_ctrl in_frac_ctrl edges_treat density_treat mean_z_treat
#> 1    0.2526316 -0.01428118            1          48     0.2526316  -0.01627242
#>   in_frac_treat
#> 1             1
```
