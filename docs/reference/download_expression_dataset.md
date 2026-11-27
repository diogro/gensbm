# Download and raw-cache a public RNA-seq study from recount3 or Expression Atlas

Downloads raw read counts and sample metadata for any GTEx v8, TCGA, or
SRA project in `recount3`, or any RNA-seq study in `ExpressionAtlas`,
and caches the raw object under `<cache_dir>/raw/<id>.rds`.

## Usage

``` r
download_expression_dataset(
  id,
  source = c("auto", "recount3", "EA"),
  cache_dir = NULL,
  force = FALSE,
  catalog_path = NULL
)
```

## Arguments

- id:

  Study identifier (e.g. `"SALIVARY_GLAND"`, `"BRCA"`, `"SRP035988"`, or
  `"E-GEUV-1"`).

- source:

  Repository backend: `"auto"` (looks up `id` in
  [`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md),
  defaulting to `"EA"` for `E-*` IDs and `"recount3"` otherwise),
  `"recount3"`, or `"EA"`.

- cache_dir:

  Cache root directory (defaults to
  `tools::R_user_dir("gensbm", "cache")`).

- force:

  Logical; if `TRUE`, re-downloads even if cached in `raw/`.

- catalog_path:

  Optional custom catalog CSV path used when `source = "auto"`.

## Value

A list containing `id`, `source`, `file_source`, `counts`, `metadata`,
and `rse`.

## Examples

``` r
if (FALSE) { # \dontrun{
raw <- download_expression_dataset("STAD")
dim(raw$counts)
} # }
```
