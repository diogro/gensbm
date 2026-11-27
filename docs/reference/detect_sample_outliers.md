# Detect sample outliers via robust PCA distances and sample connectivity

Evaluates robust Mahalanobis-style PCA scores (using coordinate-wise
median and MAD across the top `n_pcs` sample PCs) alongside mean
inter-sample Pearson correlation connectivity (`z_k`), flagging samples
whose deviation exceeds `z_threshold`.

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
