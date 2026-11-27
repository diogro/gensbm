# List cached processed expression datasets

List cached processed expression datasets

## Usage

``` r
list_cached_expression(cache_dir = NULL)
```

## Arguments

- cache_dir:

  Cache root directory (defaults to
  `tools::R_user_dir("gensbm", "cache")`).

## Value

A `data.frame` summarizing cached datasets in
`<cache_dir>/manifest.csv`.

## Examples

``` r
tmp_cache <- tempfile("gensbm_cache_")
list_cached_expression(cache_dir = tmp_cache)
#>  [1] id               source           group            tissue          
#>  [5] n_genes          n_samples        df_resid         regime          
#>  [9] outliers_removed n_covariates     covariates       n_symbols_mapped
#> [13] rds_path         size_mb          created_at      
#> <0 rows> (or 0-length row.names)
```
