# Convert a fitted gensbm network into a tidy data.frame

Extracts tidy gene-level, edge-level, or module-level tables from a
`"gensbm_network"` or `"gensbm_layered_network"` object.

## Usage

``` r
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)

# S3 method for class 'gensbm_network'
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)

# S3 method for class 'gensbm_layered_network'
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)
```

## Arguments

- x:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- what:

  Table granularity: `"genes"` (default), `"edges"`, or `"modules"`.

- level:

  Hierarchy level (`0L` = finest).

- ...:

  Additional arguments passed to methods.

## Value

A `data.frame`.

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
head(as_data_frame(net, "genes"))
#>   gene block      k_in     k_out   k_total k_in_frac deg_in deg_total block_l1
#> 1 RPL1     5 0.0000000 0.6128412 0.6128412 0.0000000      0         3        2
#> 2 RPL2     3 0.3996686 0.3578511 0.7575197 0.5276015      2         4        1
#> 3 RPL3     3 0.5200001 0.1203462 0.6403463 0.8120607      2         3        1
#> 4 RPL4     3 0.6566671 0.0000000 0.6566671 1.0000000      3         3        1
#> 5 RPL5     3 0.6120642 0.0000000 0.6120642 1.0000000      2         2        1
#> 6 RPL6     3 0.7024785 0.1184060 0.8208845 0.8557580      3         4        1
head(as_data_frame(net, "modules"))
#>   block module size edges_in edges_incident assortativity top_hub       pve
#> 1     1     M1   24       31             41     0.7560976    COX2 0.2188061
#> 2     2     M2   21       21             29     0.7241379    CDK6 0.2309228
#> 3     3     M3   23       25             35     0.7142857    RPL8 0.2892547
#> 4     4     M4   18       11             58     0.1896552  HSP70B 0.1736546
#> 5     5     M5   34       30             75     0.4000000   IFIT2 0.1739119
```
