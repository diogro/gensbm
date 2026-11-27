# Identify differential hub genes between two conditions

Computes intramodular and total connectivity
([`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md))
separately in two layers and ranks genes by the shift in intramodular
hub strength `delta_k_in = k_in_b - k_in_a`.

## Usage

``` r
differential_hubs(
  network,
  layers = NULL,
  blocks = NULL,
  level = 0L,
  top_n = NULL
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

## Value

A `data.frame` sorted by `abs(delta_k_in)` and `abs(delta_k_total)`
descending.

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
#> 1   G5     1 0.2339087 0.4513814  0.2174726 0.2339087 0.4513814     0.2174726
#> 2  G17     1 0.4871224 0.2868171 -0.2003053 0.4871224 0.2868171    -0.2003053
#> 3   G4     1 0.2813790 0.4693531  0.1879742 0.2813790 0.4693531     0.1879742
#> 4  G19     1 0.5270286 0.4054237 -0.1216049 0.5270286 0.4054237    -0.1216049
#> 5  G11     1 0.3148505 0.4287650  0.1139145 0.3148505 0.4287650     0.1139145
#>   deg_in_a deg_in_b deg_total_a deg_total_b layer_a layer_b
#> 1        3        6           3           6    ctrl   treat
#> 2        6        4           6           4    ctrl   treat
#> 3        4        6           4           6    ctrl   treat
#> 4        7        5           7           5    ctrl   treat
#> 5        4        6           4           6    ctrl   treat
```
