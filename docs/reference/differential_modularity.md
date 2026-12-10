# Test whether modularity differs between two conditions

For the shared modules of a
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
fit, tests whether the modularity of the squared-correlation graph, and
each module's contribution to it, differ between two conditions.

## Usage

``` r
differential_modularity(
  fit,
  layers = NULL,
  n_perm = 1000L,
  seed = NULL,
  padj_method = "BH",
  split = FALSE
)
```

## Arguments

- fit:

  A `"gensbm_layered_functional_modules"` fit, made with
  `keep_residuals = TRUE`.

- layers:

  Two condition names or indices to compare (default: the first two).

- n_perm:

  Number of permutations of the condition labels (default `1000L`).

- seed:

  Optional integer seed for the permutations.

- padj_method:

  Adjustment of the module p-values (default `"BH"`).

- split:

  If `TRUE`, also run the split-sample test of the global difference
  (see Details). Default `FALSE`.

## Value

An object of class `"gensbm_differential_modularity"`:

- `global`:

  One row: the modularity in each condition, their difference `delta`,
  the permutation mean and standard deviation of the difference, `z` and
  `pvalue`; with `split = TRUE` also `z_split` and `pvalue_split`.

- `halves`:

  With `split = TRUE`, one row per half: the number of modules found on
  the fitting half, and the difference, its permutation mean and
  standard deviation, `pvalue` and `z` on the tested half.

- `modules`:

  The same per module, for its contribution to the modularity, with
  `padj`.

- `layers`, `n_perm`:

  The compared conditions and the number of permutations.

## Details

The statistics are the differences, second condition minus first, of the
modularity \\Q\\ and of every module's contribution \\q_r\\ (see
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)).
The null distribution comes from permuting the condition labels over the
pooled residuals of the two conditions, each condition having been
residualized and scaled by itself. The permuted groups keep the sizes of
the conditions, so a difference in sample size, which changes how much
chance correlation dilutes the modularity, is part of the null.

P-values are two-sided, and the module p-values are adjusted over the
modules.

The modules stay fixed over the permutations, although they were found
on the same samples with the condition labels known. That makes the test
mildly anti-conservative. In simulations with no difference between the
conditions (`tools/calibration/calib-differential-modularity.R`), up to
8.5% of the global p-values and up to 8% of the module p-values were
below 0.05, varying between designs from 3% upwards. With modules that
do not depend on the tested samples, the rates were 4 to 6%. So treat
p-values near 0.05 as weak evidence.

`split = TRUE` adds a test of the global difference in which the tested
samples have no part in choosing the modules. The samples of each
condition are split in two at random. The modules are fitted again on
one half, with the settings of `fit`, and the difference in modularity
is tested on the other half; then the halves swap. The two tests are
combined by Stouffer's z (`z_split`, `pvalue_split`). In the same
simulations its rate was 5 to 5.5% with conditions of equal size, with
or without a covariate, and 7% with 70 and 30 samples, where a half of
the smaller condition has 15. Its power was a little lower than the
fixed-module test's (0.23 against 0.31 for one module of four lost). It
costs two more fits. The modules of the two halves differ from each
other and from the reported ones, so the module table always comes from
the fixed-module test. Each half's z comes from its permutation p-value,
so it cannot exceed what `n_perm` resolves; use more permutations for a
sharper combined p-value. With a design, its columns are projected out
again within every half, so the halves share no fitted coefficients.

A module's contribution is a share of the total weight, so the
contributions are not independent: when one module loses its coherence
in a condition, the contributions of the others shift a little too. For
a test of one module by itself, use
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md).

With counts, the conditions must have the same sequencing depth. A
shallower condition has more counting noise, so weaker correlations and
lower modularity with no change in biology, and permuting the condition
labels does not replay that. In simulated counts with the same
co-expression in both conditions and one of them at a quarter of the
depth, the global test rejected at 0.05 in 85% of datasets (37% at half
the depth, 7% at 0.8). Thin the deeper condition's counts first with
[`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md),
or `aggregate_pseudobulk(match_depth = TRUE)` for cell types: the rate
was then 1% (`tools/calibration/calib-count-layered.R`).

## See also

[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md);
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
for tests of the correlation within and between modules.

## Examples

``` r
set.seed(1)
M <- 80
cond <- rep(c("a", "b"), each = M / 2)
f <- matrix(rnorm(3 * M), 3, M)
# module 3 holds together in condition "a" only
strength <- rbind(rep(0.8, M), rep(0.8, M), ifelse(cond == "a", 0.8, 0))
b <- rep(1:3, each = 12)
expr <- strength[b, ] * f[b, ] + sqrt(1 - strength[b, ]^2) * matrix(rnorm(36 * M), 36, M)
dimnames(expr) <- list(paste0("g", 1:36), paste0("s", 1:M))
lfm <- fit_layered_functional_modules(expr, condition = cond, chains = 3, sweeps = 60,
                                      independent = FALSE)
differential_modularity(lfm, n_perm = 200, seed = 1)
#> Differential modularity, b against a (200 permutations of the condition labels)
#>   modularity: a 0.527, b 0.419; difference -0.108 (z = -2.62, p = 0.00995)
#>   modules: 1 of 3 differ at padj <= 0.05
#>  module size modularity_a modularity_b    delta      z  pvalue   padj
#>       3   12        0.144       0.0237 -0.12100 -3.670 0.00498 0.0149
#>       1   12        0.185       0.1960  0.01160  0.715 0.43800 0.6570
#>       2   12        0.198       0.1990  0.00162  0.135 0.92000 0.9200
```
