# How much of each gene's variation is not counting noise

Counts vary between samples for two reasons: the expression of the gene
differs (the signal that networks and modules describe) and reads are
sampled (counting noise). For a low-count gene, or in shallow samples,
counting noise can be nearly all of the variation. Such a gene has no
recoverable co-expression: its correlations with other genes are shrunk
towards zero by the square root of its reliability.

## Usage

``` r
gene_reliability(counts, size_factors = NULL, dispersion = NULL, group = NULL)
```

## Arguments

- counts:

  Count matrix (`genes x samples`) or sparse `Matrix` of read counts at
  their real depth.

- size_factors:

  Optional size factors, one per sample. By default they are estimated
  from `counts` with
  [`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md),
  so `counts` should then hold every counted gene.

- dispersion:

  Optional dispersion of the deviance residuals. By default it is
  estimated from `counts`.

- group:

  Optional condition of each sample. The test is then run within each
  condition, around that condition's own gene levels, and the table has
  one row per gene and condition, with a `group` column. Use it to see
  which genes each condition can detect before comparing conditions.

## Value

A data frame with one row per gene:

- `gene`

- `mean`: mean count at size factor 1

- `bio_cv2`: squared biological coefficient of variation (can be
  negative by chance when there is none)

- `reliability`: biological share of the variance, between 0 and 1

- `z`, `pvalue`, `padj`: one-sided test of `bio_cv2 > 0`, with
  Benjamini-Hochberg adjustment over the genes with counts

## Details

Counts are modelled as Poisson around
`size factor x gene level x exp(biological effect)`, so a gene's
variance is `mu + bio_cv2 * mu^2`. `bio_cv2` is estimated by moments,
and tested against zero with the score test for overdispersion (Dean and
Lawless 1989). `reliability` is the share of the gene's variance that is
biological on the scale of the deviance residuals
(`prepare_expression(normalize = "deviance")`), where every observation
is weighted by its own variance.

The test takes the size factors as exact. An error of 1% in the size
factors is itself variation beyond Poisson, visible in genes with
thousands of counts, so a high-count gene can pass the test with no
biological variation at all. Use the test to drop genes that are mostly
counting noise, not as evidence that a high-count gene varies.

## References

Dean C, Lawless JF (1989). Tests for detecting overdispersion in Poisson
regression models. *JASA* 84:467-472.

## Examples

``` r
set.seed(1)
depth <- exp(rnorm(60, 0, 0.5))
level <- rep(c(2, 200), each = 50)
bio <- matrix(rnorm(100 * 60, 0, 0.3), 100, 60)
counts <- matrix(rpois(100 * 60, outer(level, depth) * exp(bio)), 100, 60)
rel <- gene_reliability(counts)
tapply(rel$reliability, level, median)
#>         2       200 
#> 0.1722798 0.9493351 
```
