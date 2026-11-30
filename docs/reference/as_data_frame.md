# Tables of genes, edges or modules from a fit

Returns a data frame of genes, edges or modules from a network fit
(`"gensbm_network"`, `"gensbm_layered_network"`) or a functional modules
fit (`"gensbm_functional_modules"`). Functional modules have no edges;
for them `level = 0L` gives the modules, with their coherence and
modularity per condition in a layered fit, and `level = 1L` the
programs.

## Usage

``` r
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)

# S3 method for class 'gensbm_network'
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)

# S3 method for class 'gensbm_layered_network'
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)

# S3 method for class 'gensbm_functional_modules'
as_data_frame(x, what = c("genes", "edges", "modules"), level = 0L, ...)
```

## Arguments

- x:

  A `"gensbm_network"`, `"gensbm_layered_network"` or
  `"gensbm_functional_modules"` object.

- what:

  Which table: `"genes"` (default), `"edges"`, or `"modules"`.

- level:

  Hierarchy level (`0L` = finest).

- ...:

  Further arguments passed to methods.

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
#> 1 RPL1     2 1.0420031     0 1.0420031         1      5         5
#> 2 RPL2     2 0.8057915     0 0.8057915         1      4         4
#> 3 RPL3     2 0.5473751     0 0.5473751         1      3         3
#> 4 RPL4     2 0.7519735     0 0.7519735         1      4         4
#> 5 RPL5     2 0.5499335     0 0.5499335         1      3         3
#> 6 RPL6     2 0.4506249     0 0.4506249         1      2         2
head(as_data_frame(net, "modules"))
#>   block module size edges_in edges_incident assortativity top_hub       pve
#> 1     1     M1   24       44             44     1.0000000    CDK8 0.2192368
#> 2     2     M2   26       39             40     0.9750000    RPL1 0.3039913
#> 3     3     M3   45       53             54     0.9814815   IFIT4 0.1157489
#> 4     4     M4   25       41             41     1.0000000  ATP5A8 0.2276293
```
