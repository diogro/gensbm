# Size factors of a count matrix

Estimates the relative sequencing depth of each sample by the median of
ratios (Anders and Huber 2010): each sample's counts are divided by the
genes' geometric means, and the size factor is the median of those
ratios. Unlike the total count it is not driven by a few highly
expressed genes.

## Usage

``` r
estimate_size_factors(
  counts,
  method = c("auto", "ratio", "poscounts", "total")
)
```

## Arguments

- counts:

  Count matrix (`genes x samples`) or sparse `Matrix`.

- method:

  One of:

  - `"auto"` (default): `"ratio"` when at least 50 genes have a positive
    count in every sample, otherwise `"poscounts"`.

  - `"ratio"`: geometric means over the genes with a positive count in
    every sample.

  - `"poscounts"`: geometric means over the positive counts of each
    gene, and each sample's median over its positive counts. For sparse
    data such as pseudobulk of rare cell types.

  - `"total"`: total counts.

## Value

A numeric vector with one size factor per sample, scaled to a geometric
mean of 1, with the method used in attribute `"method"`.

## Details

Estimate size factors from every gene that was counted, before choosing
the genes to analyse. Genes of one co-expression module rise and fall
together, and size factors estimated from them alone absorb part of that
signal.

## References

Anders S, Huber W (2010). Differential expression analysis for sequence
count data. *Genome Biology* 11:R106.

## Examples

``` r
set.seed(1)
depth <- c(0.5, 1, 2, 4)
counts <- matrix(rpois(200 * 4, rep(depth, each = 200) * 50), 200, 4)
estimate_size_factors(counts)
#> [1] 0.3500889 0.7025658 1.4195649 2.8640424
#> attr(,"method")
#> [1] "ratio"
```
