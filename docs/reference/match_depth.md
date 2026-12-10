# Thin counts to the same depth in every condition

A shallower condition has more counting noise, so weaker correlations
and lower modularity with no change in biology. Tests that compare the
co-expression of conditions then report differences that are only depth
(see
[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)).
`match_depth()` removes reads at random from the deeper conditions until
every condition has the same distribution of depths.

## Usage

``` r
match_depth(counts, group, size_factors = NULL, seed = NULL)
```

## Arguments

- counts:

  Matrix (`genes x samples`) or sparse `Matrix` of integer read counts,
  with every counted gene.

- group:

  Condition of each sample.

- size_factors:

  Optional size factors, one per sample, comparable between conditions.
  By default
  [`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md)
  on `counts`. Conditions with very different composition (distinct cell
  types) may be better served by total counts: `colSums(counts)`.

- seed:

  Optional integer seed for the thinning. The state of the random number
  generator is restored afterwards.

## Value

A list with `counts`, the thinned counts, and `samples`, a data frame
with one row per sample (`sample`, `group`, `size_factor`, and `keep`,
the probability with which each read was kept). A message of class
`"gensbm_depth_match"` reports the share of reads kept in each
condition.

## Details

Depth is the size factor. Within each condition the samples are ranked
by depth, and the sample at each rank is thinned to the smallest depth
found at that rank among the conditions (by quantile, when the
conditions have different numbers of samples). Each read of a thinned
sample is kept with the same probability, which keeps Poisson counts
Poisson and leaves relative expression unchanged. The shallowest samples
are not changed.

Reads are discarded, so fewer genes will be told from counting noise
afterwards. That is the cost of a comparison that depth does not drive.
Thin before normalizing, and normalize each condition from the thinned
counts.

## See also

[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md),
which can do this for cell types (`match_depth = TRUE`).

## Examples

``` r
set.seed(1)
cond <- rep(c("a", "b"), each = 20)
depth <- exp(rnorm(40, 0, 0.3)) * ifelse(cond == "b", 0.25, 1)
counts <- matrix(rpois(200 * 40, outer(rep(20, 200), depth)), 200, 40)
thinned <- match_depth(counts, cond, seed = 1)
#> Counts thinned to the same depth in every condition, so that depth does not drive differences between them. Reads kept: a 23%, b 100%.
tapply(colSums(thinned$counts), cond, median)
#>     a     b 
#> 945.0 976.5 
```
