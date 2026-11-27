# Load a cached preprocessed expression dataset

Load a cached preprocessed expression dataset

## Usage

``` r
load_cached_expression(id, cache_dir = NULL)
```

## Arguments

- id:

  Study identifier cached under `<cache_dir>/processed/<id>.rds`.

- cache_dir:

  Cache root directory (defaults to
  `tools::R_user_dir("gensbm", "cache")`).

## Value

A `"gensbm_dataset"` object.

## Examples

``` r
if (FALSE) { # \dontrun{
ds <- load_cached_expression("STAD")
net <- fit_expression_network(ds)
} # }
```
