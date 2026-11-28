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
#>   gene block      k_in k_out   k_total k_in_frac deg_in deg_total
#> 1 RPL1     1 1.0420031     0 1.0420031         1      5         5
#> 2 RPL2     1 0.8057915     0 0.8057915         1      4         4
#> 3 RPL3     1 0.5473751     0 0.5473751         1      3         3
#> 4 RPL4     1 0.7519735     0 0.7519735         1      4         4
#> 5 RPL5     1 0.5499335     0 0.5499335         1      3         3
#> 6 RPL6     1 0.4506249     0 0.4506249         1      2         2
head(as_data_frame(net, "modules"))
#>   block module size edges_in edges_incident assortativity top_hub       pve
#> 1     1     M1   52       74             74             1    RPL1 0.1539599
#> 2     2     M2   25       41             41             1  ATP5A8 0.2276293
#> 3     3     M3   19       19             19             1  HSP70F 0.2425560
#> 4     4     M4   24       44             44             1    CDK8 0.2192368
```
