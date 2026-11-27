# Compute per-block assortativity and mixing diagnostics for a graph partition

Quantifies how assortative vs. disassortative each individual
module/block is relative to the rest of the network and to a
degree-preserving configuration null model. Every global assortativity
and modularity summary satisfies an exact decomposition across blocks:

- Global Newman (2003) categorical assortativity
  \\(r\_{\text{global}}\\) equals the \\(a_r (1 - a_r)\\)-weighted
  average of the per-block assortativities \\(r_r\\) (or \\(\sum_r q_r /
  (1 - \sum_r a_r^{\text{out}} a_r^{\text{in}})\\) in directed graphs).

- Total Newman-Girvan modularity \\(Q\\) equals \\(\sum_r
  \text{modularity\\\_contrib}\_r\\).

## Usage

``` r
block_assortativity(
  network,
  blocks = NULL,
  level = 0L,
  layer = NULL,
  weighted = FALSE,
  weights = NULL,
  min_size = 1L,
  padj_method = "BH"
)
```

## Arguments

- network:

  A `"gensbm_network"`, `"gensbm_layered_network"`,
  `"gensbm_layered_graph"`, an `rgraphtool` block state or
  `"rgraphtool_graph"`, or a square numeric adjacency matrix.

- blocks:

  Optional partition override (integer, factor, character vector,
  `"gensbm_network"`, or `rgraphtool` block state). Required when
  `network` is an unpartitioned `"rgraphtool_graph"`,
  `"gensbm_layered_graph"`, or matrix.

- level:

  Hierarchy level (`0L` = finest) when extracting blocks from a
  hierarchical state or `"gensbm_network"`.

- layer:

  Optional layer name or integer index when `network` is a
  `"gensbm_layered_network"` or `"gensbm_layered_graph"`. When `NULL`
  (default), aggregates across all layers.

- weighted:

  Logical; if `TRUE`, weights edges by `abs(weight)` (or `abs(z_pcor)`
  for layered graphs when `"weight"` is absent).

- weights:

  Optional edge weight vector of length equal to the number of edges, or
  a single character string naming an edge attribute/column. Overrides
  `weighted = FALSE` when non-`NULL`.

- min_size:

  Minimum block size to retain in the `modules` summary table (default
  `1L`). `global` summaries and `B x B` matrices always reflect the full
  partition.

- padj_method:

  Multiple-testing correction passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for
  per-block configuration-model p-values (default `"BH"`).

## Value

An S3 object of class `"gensbm_block_assortativity"` containing:

- modules:

  Data frame with per-block metrics: `block`, `module`, `size`,
  `edges_in`, `edges_out`, `weight_in`, `weight_out`, `stub_share`,
  `stub_fraction`, `edge_fraction`, `conductance`, `assortativity`,
  `affinity`, `log2_affinity`, `modularity_contrib`,
  `expected_edges_in`, `z_score`, `pvalue`, `padj`, `internal_density`,
  `external_density`, and `role` (`"assortative"`, `"disassortative"`,
  `"neutral"`, `"isolated"`).

- global:

  List summarizing the full partition: `assortativity`, `modularity`,
  `fraction_in`, `n_blocks`, `effective_blocks`, `n_nodes`, `n_edges`,
  `total_weight`, `directed`, and `weighted`.

- mixing_counts:

  \\(B \times B\\) block mixing count/weight matrix (following the
  graph-tool convention where undirected diagonal entries equal \\(2
  \times \text{weight\\\_in}\\)).

- mixing_prop:

  \\(B \times B\\) row-normalized transition/mixing matrix giving the
  fraction of block \\(r\\)'s outgoing/incident stubs going to block
  \\(s\\).

- affinity_matrix:

  \\(B \times B\\) observed-to-expected affinity ratio matrix
  \\(\omega\_{rs} = e\_{rs} / (a_r^{\text{out}} a_s^{\text{in}})\\).

## Examples

``` r
data(example_expression)
net <- fit_expression_network(
  example_expression$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  method = "pcor_shrink",
  density = 0.025
)
ba <- block_assortativity(net)
ba
#> <gensbm_block_assortativity: 4 blocks (Be = 3.71), N = 120, E = 178>
#>   Global Newman r = 0.776 | Modularity Q = 0.527 | Internal stubs = 84.8%
#>   Roles: 4 assortative, 0 neutral, 0 disassortative, 0 isolated
#>  module size edges_in edges_out stub_frac assort affinity     padj        role
#>      M3   25       33        10     0.868  0.833     4.07 2.49e-28 assortative
#>      M1   23       25        10     0.833  0.800     4.94 1.36e-26 assortative
#>      M4   21       20        10     0.800  0.767     5.70 7.38e-25 assortative
#>      M2   51       73        24     0.859  0.730     1.80 1.66e-22 assortative
```
