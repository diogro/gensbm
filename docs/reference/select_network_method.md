# Select the recommended co-expression network inference regime

Chooses the empirical inference method based on residual degrees of
freedom (`df_resid`): `"pcor_shrink"` for very small cohorts
(`df_resid < 80`), `"shrink_cov"` for transitional sample sizes
(`80 <= df_resid < 120`), and `"mdl_cov"` for moderate-to-large cohorts
(`df_resid >= 120`).

## Usage

``` r
select_network_method(n_genes, df_resid)
```

## Arguments

- n_genes:

  Number of genes (`N`).

- df_resid:

  Effective sample size / residual degrees of freedom (`M_eff`).

## Value

A list with `method`, `df_resid`, `n_genes`, and `rationale`.

## Examples

``` r
select_network_method(n_genes = 500, df_resid = 40)
#> $method
#> [1] "pcor_shrink"
#> 
#> $df_resid
#> [1] 40
#> 
#> $n_genes
#> [1] 500
#> 
#> $rationale
#> [1] "df_resid < 80: quantized/Laplace MDL tends to collapse to 0 edges; shrunk partial correlations + weighted SBM/PP preserves module recovery."
#> 
select_network_method(n_genes = 500, df_resid = 95)
#> $method
#> [1] "shrink_cov"
#> 
#> $df_resid
#> [1] 95
#> 
#> $n_genes
#> [1] 500
#> 
#> $rationale
#> [1] "80 <= df_resid < 120: PseudoNormal with continuous Laplace (L1) weight priors, more conservative than the quantized MDL prior (fewer, high-precision edges)."
#> 
select_network_method(n_genes = 500, df_resid = 250)
#> $method
#> [1] "mdl_cov"
#> 
#> $df_resid
#> [1] 250
#> 
#> $n_genes
#> [1] 500
#> 
#> $rationale
#> [1] "df_resid >= 120: unshrunk empirical covariance PseudoNormal + quantized MDL and merge-split SBM recovers sparse edges and hierarchical blocks."
#> 
```
