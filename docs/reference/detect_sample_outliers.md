# Detect outlier samples

Scores each sample by its robust distance on the top `n_pcs` principal
components (each centred by its median and scaled by its MAD) and by its
mean correlation with the other samples (`z_k`), and flags samples
beyond `z_threshold`.

## Usage

``` r
detect_sample_outliers(
  expr,
  col_data = NULL,
  assay = NULL,
  n_pcs = 5L,
  z_threshold = 3.5
)
```

## Arguments

- expr:

  Expression matrix (`genes x samples`), `SummarizedExperiment`, or
  `DGEList`.

- col_data, assay:

  Passed to container extraction when `expr` is a Bioconductor object.

- n_pcs:

  Maximum number of principal components inspected (default `5L`).

- z_threshold:

  Robust MAD z-score cutoff for outlier flagging (default `3.5`).

## Value

An S3 object of class `"gensbm_outliers"` containing `table`, `outliers`
(character vector of flagged sample IDs), `scores` (PC coordinates), and
`z_threshold`.

## Examples

``` r
data(example_expression)
qc <- detect_sample_outliers(example_expression$expr)
qc
#> <gensbm_outliers: 240 samples tested, 1 flagged (|z| > 3.50)>
#>   Flagged: S013 
```
