# Download a public RNA-seq study from recount3 or Expression Atlas

Downloads the raw counts and sample metadata of any GTEx v8, TCGA or SRA
project in `recount3`, or any RNA-seq study in `ExpressionAtlas`, and
stores them under `<cache_dir>/raw/<id>.rds`.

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

  Source: `"auto"` (looks up `id` in
  [`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md),
  defaulting to `"EA"` for `E-*` IDs and `"recount3"` otherwise),
  `"recount3"`, or `"EA"`.

- cache_dir:

  Cache root directory (defaults to
  `tools::R_user_dir("gensbm", "cache")`).

- force:

  If `TRUE`, re-downloads even if cached in `raw/`.

- catalog_path:

  Optional custom catalog CSV path used when `source = "auto"`.

## Value

A list containing `id`, `source`, `file_source`, `counts`, `metadata`,
`rse` and `count_type` (`"read_counts"`). `recount3` studies also have
`avg_mapped_length`, the per-sample divisor used to recover the counts.

## Details

The counts are read (fragment) counts. For `recount3` studies they are
recovered from the base-pair coverage and each sample's average mapped
read length, so library sizes are the real sequencing depths. Versions
before 0.13.1 stored
[`recount3::transform_counts()`](https://rdrr.io/pkg/recount3/man/transform_counts.html),
which rescales every sample to 40 million reads; such a cached file
gives a warning and should be downloaded again with `force = TRUE`.

## Examples

``` r
if (FALSE) { # \dontrun{
raw <- download_expression_dataset("STAD")
dim(raw$counts)
} # }
```
