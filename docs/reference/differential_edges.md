# Test for differential partial correlations per edge between two conditions

Evaluates a two-sample Fisher-z test across every edge present in at
least one of the two compared layers, adjusting p-values via
Benjamini-Hochberg FDR and classifying edges as `"gained"`, `"lost"`,
`"sign_flipped"`, `"rewired"`, or `"conserved"`.

## Usage

``` r
differential_edges(
  network,
  layers = NULL,
  blocks = NULL,
  level = 0L,
  padj_threshold = 0.05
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

  BH FDR cutoff separating `"rewired"`/`"sign_flipped"` from
  `"conserved"` edges (default `0.05`).

## Value

A `data.frame` sorted by `padj` ascending and `abs(delta_z)` descending.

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
#> 1   11 20       G11     G20      TRUE      TRUE -0.09941658  0.05969331
#> 2    7 18        G7     G18      TRUE     FALSE  0.09539337 -0.04830172
#> 3    2 17        G2     G17      TRUE      TRUE  0.07436163 -0.06722156
#> 4   10 16       G10     G16     FALSE      TRUE  0.02308492 -0.11600688
#> 5    2  6        G2      G6      TRUE      TRUE  0.05654125 -0.07835234
#> 6   10 12       G10     G12     FALSE      TRUE -0.04686417  0.07241113
#>           z_a         z_b    delta_z     z_stat    pvalue      padj    status
#> 1 -0.09974607  0.05976437  0.1595104  0.5860788 0.5578226 0.9831368 conserved
#> 2  0.09568432 -0.04833934 -0.1440237 -0.5291767 0.5966829 0.9831368      lost
#> 3  0.07449915 -0.06732308 -0.1418222 -0.5210881 0.6023054 0.9831368 conserved
#> 4  0.02308902 -0.11653151 -0.1396205 -0.5129986 0.6079523 0.9831368    gained
#> 5  0.05660162 -0.07851327 -0.1351149 -0.4964438 0.6195813 0.9831368 conserved
#> 6 -0.04689853  0.07253809  0.1194366  0.4388382 0.6607788 0.9831368    gained
#>   same_block layer_a layer_b
#> 1       TRUE    ctrl   treat
#> 2       TRUE    ctrl   treat
#> 3       TRUE    ctrl   treat
#> 4       TRUE    ctrl   treat
#> 5       TRUE    ctrl   treat
#> 6       TRUE    ctrl   treat
```
