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
  design = ~ batch,
  density = 0.12
)
head(as_data_frame(net, "genes"))
#>   gene block      k_in      k_out   k_total k_in_frac deg_in deg_total
#> 1  G01     1 0.3852762 0.06307264 0.4483489 0.8593224      3         4
#> 2  G02     1 0.3079473 0.16565917 0.4736064 0.6502176      3         5
#> 3  G03     1 0.3081253 0.27116781 0.5792931 0.5318988      3         7
#> 4  G04     1 0.3152869 0.00000000 0.3152869 1.0000000      3         3
#> 5  G05     1 0.3088506 0.27720665 0.5860572 0.5269973      3         7
#> 6  G06     1 0.4096611 0.25308116 0.6627423 0.6181304      5         9
head(as_data_frame(net, "modules"))
#>   block module size edges_in edges_incident assortativity top_hub       pve
#> 1     1     M1   10       16             43     0.3720930     G06 0.3425438
#> 2     2     M2   19       26            122     0.2131148     G37 0.2684509
#> 3     3     M3   31       58            159     0.3647799     G16 0.2055008
```
