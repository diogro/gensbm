# Genes whose connectivity differs between two conditions

Computes each gene's connectivity within its module and in total
([`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md))
in two layers, and ranks genes by the change within the module,
`delta_k_in = k_in_b - k_in_a`.

## Usage

``` r
differential_hubs(
  network,
  layers = NULL,
  blocks = NULL,
  level = 0L,
  top_n = NULL,
  n_perm = 200L,
  seed = NULL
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

- top_n:

  Optional maximum number of top differential hubs to return.

- n_perm:

  Number of permutations for the null (default `200L`; `0L` skips
  testing).

- seed:

  Optional integer seed for the permutations.

## Value

A `data.frame` sorted by `pvalue_k_in` (when tested), then by
`abs(delta_k_in)` and `abs(delta_k_total)` descending.

## Details

Connectivity of density-thresholded graphs depends on sample size: a
smaller condition spends more of its edge budget on noise, so raw
`delta_k_in` leans towards the larger condition even when nothing
changes. When both layers are `pcor_shrink` graphs, the shift is
therefore tested against a permutation null that reshuffles condition
labels over the pooled residualized samples and replays each layer's
thresholding: `null_mean_k_in` is the expected shift under no change,
and `z_k_in`, `pvalue_k_in`, `padj_k_in` (and the `k_total` analogues)
measure the shift beyond it.

For a graph built with `genes = "union"`, shifts are computed and tested
on the genes measured in both layers, with both layers re-estimated on
them. Genes measured in only one layer are appended with that layer's
connectivity (from its full graph), `NA` for the other layer and no
test; the `measured` column (`"both"`, `"a_only"`, `"b_only"`) tells
them apart.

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
differential_hubs(lnet, top_n = 5L)
#>   gene block    k_in_a    k_in_b delta_k_in k_total_a k_total_b delta_k_total
#> 1   G4     1 0.3152382 0.6154647  0.3002264 0.3152382 0.6154647     0.3002264
#> 2   G5     1 0.3066349 0.5866612  0.2800263 0.3066349 0.5866612     0.2800263
#> 3  G17     1 0.6970154 0.4662001 -0.2308153 0.6970154 0.4662001    -0.2308153
#> 4  G20     1 0.6328635 0.4451395 -0.1877240 0.6328635 0.4451395    -0.1877240
#> 5  G19     1 0.6807665 0.4911016 -0.1896650 0.6807665 0.4911016    -0.1896650
#>   deg_in_a deg_in_b deg_total_a deg_total_b measured layer_a layer_b
#> 1        3        6           3           6     both    ctrl   treat
#> 2        3        6           3           6     both    ctrl   treat
#> 3        7        5           7           5     both    ctrl   treat
#> 4        6        5           6           5     both    ctrl   treat
#> 5        7        4           7           4     both    ctrl   treat
#>   null_mean_k_in    z_k_in pvalue_k_in padj_k_in null_mean_k_total z_k_total
#> 1   -0.031258404  1.853908  0.06375232 0.8575691      -0.031258404  1.853908
#> 2   -0.001446075  1.282608  0.19962954 0.8575691      -0.001446075  1.282608
#> 3    0.011768677 -1.208018  0.22704025 0.8575691       0.011768677 -1.208018
#> 4    0.029509298 -1.113926  0.26531084 0.8575691       0.029509298 -1.113926
#> 5   -0.001274765 -0.857046  0.39141944 0.8575691      -0.001274765 -0.857046
#>   pvalue_k_total padj_k_total
#> 1     0.06375232    0.8575691
#> 2     0.19962954    0.8575691
#> 3     0.22704025    0.8575691
#> 4     0.26531084    0.8575691
#> 5     0.39141944    0.8575691
```
