# Correlate module eigengenes with sample traits

Correlate module eigengenes with sample traits

## Usage

``` r
correlate_eigengenes(eigengenes, traits, method = c("pearson", "spearman"))
```

## Arguments

- eigengenes:

  A `gensbm_network`, the list returned by
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md),
  or an `M x B` numeric matrix of module eigengenes.

- traits:

  A `data.frame` or numeric matrix with `M` rows matching samples.
  Logical and 2-level factor/character columns are coerced to numeric
  `0/1`; non-numeric columns with more than 2 unique levels are skipped
  with a warning.

- method:

  Correlation method: `"pearson"` (default) or `"spearman"`.

## Value

An S3 object of class `"gensbm_eigengene_traits"` containing `cor`,
`pvalue`, `padj` (BH-adjusted across all pairs), `n_obs`, `table` (tidy
data.frame), and `method`.

## Examples

``` r
set.seed(1)
me <- matrix(rnorm(20 * 2), nrow = 20, ncol = 2,
             dimnames = list(NULL, c("ME1", "ME2")))
traits <- data.frame(score = me[, 1] + rnorm(20, sd = 0.2),
                     group = factor(rep(c("A", "B"), each = 10)))
res <- correlate_eigengenes(me, traits)
res
#> <gensbm_eigengene_traits (pearson): 2 modules x 2 traits (1 pairs with BH padj <= 0.05)>
#>  module trait         cor       pvalue         padj n_obs
#>     ME1 score  0.98731661 7.705126e-16 3.082050e-15    20
#>     ME2 score -0.25122814 2.853229e-01 5.706457e-01    20
#>     ME2 group  0.14977212 5.285350e-01 7.047133e-01    20
#>     ME1 group  0.06551978 7.837457e-01 7.837457e-01    20
```
