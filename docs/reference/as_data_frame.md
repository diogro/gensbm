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
#> 1 RPL1     3 1.0342012     0 1.0342012         1      5         5
#> 2 RPL2     3 0.8003194     0 0.8003194         1      4         4
#> 3 RPL3     3 0.5466534     0 0.5466534         1      3         3
#> 4 RPL4     3 0.7501591     0 0.7501591         1      4         4
#> 5 RPL5     3 0.5474313     0 0.5474313         1      3         3
#> 6 RPL6     3 0.4489614     0 0.4489614         1      2         2
head(as_data_frame(net, "modules"))
#>   block module size edges_in edges_incident assortativity top_hub        pve
#> 1     1     M1   24       43             43     1.0000000    MCM7 0.21707666
#> 2     2     M2   72       94             95     0.9894737  ATP5A8 0.08846563
#> 3     3     M3   24       40             41     0.9756098    RPL1 0.27088860
```
