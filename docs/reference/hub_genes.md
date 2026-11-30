# Hub genes of each module, by connectivity within the module

Hub genes of each module, by connectivity within the module

## Usage

``` r
hub_genes(network, blocks = NULL, level = 0L, top_n = NULL)
```

## Arguments

- network:

  A `gensbm_network` object, or an edge `data.frame` with integer
  columns `from` and `to` (and optional `weight`).

- blocks:

  Optional integer block vector or `rgraphtool` state when `network` is
  an edge `data.frame`.

- level:

  Hierarchy level (`0L` = finest) when extracting blocks.

- top_n:

  Optional integer cap returning at most `top_n` top hub genes per
  block.

## Value

A `data.frame` with columns `gene`, `block`, `k_in`, `k_out`, `k_total`,
`k_in_frac`, `deg_in`, and `deg_total`, ordered by `block`, descending
`k_in`, and descending `deg_in`.

## Examples

``` r
edges <- data.frame(
  from = c(1L, 1L, 2L, 4L, 4L, 5L, 1L),
  to   = c(2L, 3L, 3L, 5L, 6L, 6L, 4L),
  weight = c(0.8, 0.7, 0.6, 0.9, 0.8, 0.7, 0.2)
)
hub_genes(edges, blocks = c(1L, 1L, 1L, 2L, 2L, 2L))
#>   gene block k_in k_out k_total k_in_frac deg_in deg_total
#> 1   G1     1  1.5   0.2     1.7 0.8823529      2         3
#> 2   G2     1  1.4   0.0     1.4 1.0000000      2         2
#> 3   G3     1  1.3   0.0     1.3 1.0000000      2         2
#> 4   G4     2  1.7   0.2     1.9 0.8947368      2         3
#> 5   G5     2  1.6   0.0     1.6 1.0000000      2         2
#> 6   G6     2  1.5   0.0     1.5 1.0000000      2         2
```
