# Functional modules across conditions

Finds one set of co-expression modules and programs for several
conditions, and describes how strongly each module holds together in
each condition. It is the correlation-scale counterpart of
[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md).

## Usage

``` r
fit_layered_functional_modules(
  expr,
  condition = NULL,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  transform = c("zscore", "nonparanormal", "none"),
  levels = 3L,
  positive = FALSE,
  chains = 8L,
  sweeps = 1000L,
  burnin = sweeps,
  thin = 10L,
  cores = NULL,
  min_module_size = 5L,
  min_robustness = 0.8,
  independent = TRUE,
  null_check = NULL,
  keep_posterior = TRUE,
  keep_residuals = TRUE
)
```

## Arguments

- expr:

  Expression for all conditions (a matrix, `SummarizedExperiment` or
  `DGEList`, split by `condition`), or a named list with one expression
  object per condition. Only genes measured in every condition are used.

- condition:

  Name of the column of `col_data` that holds the condition, or a vector
  with one value per sample. Not needed when `expr` is a list.

- col_data:

  Sample metadata, or a list of them when `expr` is a list.

- design:

  Nuisance design projected out within each condition (a formula or
  matrix, or a list with one per condition). Do not include the
  condition.

- assay:

  Optional assay name or index when `expr` is a `SummarizedExperiment`.

- transform:

  Residual scaling/transformation (see
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)):
  `"zscore"` (default), `"nonparanormal"`, or `"none"`. Without a
  `design`, an intercept-only design is projected out, so one residual
  degree of freedom is spent on each gene's mean.

- levels:

  Levels of the hierarchy above the genes (default 3: modules, programs,
  and one level above).

- positive:

  If `TRUE`, gene loadings are positive, so anti-correlated genes fall
  in different modules, joined by a program. The default keeps a free
  sign: anti-correlated genes may share a module.

- chains:

  Independent chains (default 8). Robustness is measured between them,
  so use at least 4.

- sweeps, burnin, thin:

  Sweeps kept per chain after `burnin` (default: as many as `sweeps`);
  every `thin`-th is stored.

- cores:

  Forked workers for the chains.

- min_module_size:

  Smallest module reported and scored (default 5).

- min_robustness:

  Robustness at which a module counts as robust (default 0.8).

- independent:

  If `TRUE` (default), also fit each condition alone.

- null_check:

  Run short chains on matched noise (same genes and residual df) and
  report the share of genes it groups. `NULL` (default) does so when
  there are more than 10 genes per residual df, where noise forms pairs
  of genes; `TRUE` or `FALSE` forces it.

- keep_posterior:

  Keep the `block_factor_posterior` in the result.

- keep_residuals:

  If `TRUE` (default), keep each condition's residuals
  (`layer_residuals`, genes x samples), which
  [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
  needs.

## Value

An object of class
`c("gensbm_layered_functional_modules", "gensbm_functional_modules")`:
the elements of a
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
fit for the shared modules, plus

- `genes`:

  with `loading_<condition>` (loading on the module's latent factor in
  that condition) and `kme_<condition>` (correlation with the module
  eigengene of that condition) per condition, in place of `loading`.
  `factor_loadings` holds the full matrices.

- `condition_summary`:

  One row per condition: residual `df`, `modularity` (\\Q\\ of the
  shared modules on the squared correlations of that condition),
  `variance_explained` (mean squared loading over all genes, with genes
  in no module counted as 0) and `variance_explained_in_modules` (over
  the genes in modules).

- `condition_modules`:

  One row per reported module: `module`, `size`, `robustness`,
  `coherence_<condition>`, `modularity_<condition>` (the module's
  contribution to the modularity of that condition), and
  `found_<condition>` when `independent = TRUE`.

- `module_cor`:

  A list with one matrix per condition: correlations between the module
  eigengenes within that condition.

- `independent`:

  The fit of each condition alone, or `NULL`.

- `layer_names`, `layer_samples`, `layer_df`:

  The conditions, their samples (rows of `eigengenes$eigengenes`, in
  this order) and residual degrees of freedom.

## Details

Every condition is residualized and scaled by itself, so differences in
mean or variance between conditions do not enter. The conditions are
then the layers of one model
([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
with `rgraphtool::sample_block_factor(layers = )`): they share the
modules and the programs above them, and every gene has one loading per
condition. A gene that follows a module in one condition and not in
another stays in the module, with a loading near zero where it does not
follow. So the modules are a common reference for all conditions, and
what differs between conditions is read from the loadings, not from the
partition.

On that shared set of modules, each condition gets its own description,
read from the model: each gene's loading on the module's latent factor
in that condition (`loading_<condition>`, the posterior mean over the
kept sweeps), and the module's coherence (`coherence_<condition>`), the
mean over its genes of the squared loading, which is the share of their
variance that the module's factor explains there. A module that exists
in one condition only shows a high coherence there and a low one
elsewhere. The loadings of unrelated genes are not zero: a factor finds
whatever direction a few unrelated genes share by chance. In a simulated
module of 12 genes that is noise in one condition of 50 samples,
coherence was 0.12, against 0.16 for the share of variance on the first
principal component. The modularity below has no such floor.
`kme_<condition>` keeps the correlation with the module eigengene
computed in the condition, and `module_cor` the correlations between
module eigengenes.

With `independent = TRUE` the model is also fitted to each condition
alone, and `found_<condition>` gives the best Jaccard overlap of each
shared module with a module of that fit. Compare it with `robustness`,
the same overlap between chains of the shared fit: a module that
independent chains agree on but a condition's own fit does not find is
not supported by that condition alone.

These are descriptions, not tests. To test whether coordination within
or between modules differs between conditions, pass the fit to
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md) as
`blocks`. The fit is also accepted wherever a
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
fit is.

Whether one condition is more modular than another is answered by the
modularity of the shared modules in each condition. The genes form a
weighted graph whose edge weights are the squared correlations within
the condition, and each module contributes \\q_r = e\_{rr} / 2E - (e_r /
2E)^2\\, where \\e\_{rr}\\ is twice the weight inside the module,
\\e_r\\ the total weight on its genes and \\2E\\ the total weight. This
is the per-group assortativity of Zhang and Peixoto (2020) up to the
factor \\B\\, and what
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
calls `modularity_contrib`. The contributions (`modularity_<condition>`)
sum to the modularity \\Q\\ of the condition
(`condition_summary$modularity`), together with the small negative terms
of the genes in no module.
[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
tests whether they differ between two conditions. The expected weight
\\(e_r / 2E)^2\\ takes out the correlation that unrelated genes show by
chance, so modularity has no noise floor of the kind coherence has.

`variance_explained` is the share of the genes' variance that the
modules' factors explain in that condition (the mean squared loading,
with genes in no module counted as zero).

## References

Zhang, L. and Peixoto, T. P. (2020). Statistical inference of
assortative community structures. *Physical Review Research* 2, 043271.

## See also

[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md),
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md),
[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md).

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
lfm <- fit_layered_functional_modules(expr, condition = cond, chains = 3, sweeps = 60)
lfm
#> Functional modules across 2 conditions (a: 39 df, b: 39 df)
#> Functional modules (nested block-factor model): 36 genes, 78 residual df, 3 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 3 modules holding 100% of genes; 3 robust across chains (too few for a stable share)
#>   level 2: no programs
#>   level 3: no groups
#>   chains: log posterior spread 2 between chains, 9 within; agreement with the reported modules 1.00
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: a 0.527, b 0.419
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q; found: best overlap with that condition's own fit):
#>  module size robustness coherence_a modularity_a coherence_b modularity_b
#>       1   12          1        0.55        0.185        0.66        0.196
#>       2   12          1        0.58        0.198        0.56        0.199
#>       3   12          1        0.45        0.144        0.12        0.024
#>  found_a found_b
#>        1    0.71
#>        1    0.63
#>        1    0.29
lfm$condition_modules
#>   module size robustness coherence_a modularity_a coherence_b modularity_b
#> 1      1   12          1   0.5492444    0.1846684   0.6555111   0.19630215
#> 2      2   12          1   0.5797630    0.1978564   0.5626815   0.19947463
#> 3      3   12          1   0.4455407    0.1444988   0.1239556   0.02365592
#>   found_a   found_b
#> 1       1 0.7058824
#> 2       1 0.6315789
#> 3       1 0.2916667
```
