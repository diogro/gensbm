# List curated public RNA-seq studies supported by gensbm

Reads the curated catalog of GTEx v8, TCGA, SRA (`recount3`), and
Expression Atlas studies bundled with `gensbm` (or a custom catalog CSV)
and optionally filters by preset or repository source.

## Usage

``` r
expression_dataset_catalog(preset = NULL, source = NULL, catalog_path = NULL)
```

## Arguments

- preset:

  Optional preset filter: `"curated"`, `"extra"`, `"all"`, `"recount3"`,
  or `"EA"`.

- source:

  Optional repository filter (`"recount3"` or `"EA"`).

- catalog_path:

  Optional path to a custom catalog CSV matching the bundled schema
  (`id,source,group,tissue,class,columns_to_ignore,preset,name`).

## Value

A `data.frame` of matching public RNA-seq study entries.

## Examples

``` r
cat_curated <- expression_dataset_catalog(preset = "curated")
head(cat_curated[, c("id", "source", "group", "tissue")])
#>         id   source group   tissue
#> 1    BLOOD recount3  GTEx    blood
#> 2    COLON recount3  GTEx    colon
#> 3     LUNG recount3  GTEx     lung
#> 4   BREAST recount3  GTEx   breast
#> 5    LIVER recount3  GTEx    liver
#> 6 PANCREAS recount3  GTEx pancreas
```
