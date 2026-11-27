# Download, residualize, remove outliers, and cache public expression cohorts

Batch pipeline that downloads selected cohorts from
[`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)
via `recount3` or `ExpressionAtlas` (or reuses cached raw `.rds` files),
runs
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md),
saves compressed `"gensbm_dataset"` objects atomically under
`<cache_dir>/processed/<id>.rds`, and writes `<cache_dir>/manifest.csv`.

## Usage

``` r
build_expression_cache(
  ids = NULL,
  preset = "curated",
  cache_dir = NULL,
  catalog_path = NULL,
  keep_raw = TRUE,
  force = FALSE,
  reprocess = FALSE,
  control_only = TRUE,
  remove_outliers = TRUE,
  outlier_method = c("rpca", "mad"),
  ...
)
```

## Arguments

- ids:

  Optional character vector of study IDs overriding `preset`.

- preset:

  Catalog preset (`"curated"`, `"extra"`, `"all"`, `"recount3"`, or
  `"EA"`). Defaults to `"curated"`.

- cache_dir:

  Cache root directory (defaults to
  `tools::R_user_dir("gensbm", "cache")`).

- catalog_path:

  Optional custom catalog CSV path.

- keep_raw:

  Logical; keep raw downloaded counts in `<cache_dir>/raw/` (default
  `TRUE`).

- force:

  Logical; re-download raw data even if present (default `FALSE`).

- reprocess:

  Logical; re-run preprocessing/residualization from raw cache even if
  processed `.rds` already exists (default `FALSE`).

- control_only, remove_outliers, outlier_method, ...:

  Forwarded to
  [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md).

## Value

A list with `manifest` (`data.frame`) and `failed` (character vector of
IDs that errored), invisibly.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- build_expression_cache(ids = c("STAD", "LIHC"))
list_cached_expression()
} # }
```
