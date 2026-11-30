# Functional modules from correlations (nested block-factor model)

Finds modules of co-varying genes, and programs of co-varying modules,
directly from the correlations of expression residuals. No network is
built and nothing is thresholded.

## Usage

``` r
fit_functional_modules(
  expr,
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
  null_check = NULL,
  keep_posterior = TRUE,
  keep_residuals = TRUE
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix (genes x samples), a
  `SummarizedExperiment` (including `DESeqTransform`), or a `DGEList`.

- col_data:

  Optional `data.frame` of sample metadata when `design` is a formula.
  Extracted automatically from Bioconductor containers when omitted.

- design:

  Optional nuisance formula or `M x p` design matrix to project out via
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
  before inference.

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

- null_check:

  Run short chains on matched noise (same genes and residual df) and
  report the share of genes it groups. `NULL` (default) does so when
  there are more than 10 genes per residual df, where noise forms pairs
  of genes; `TRUE` or `FALSE` forces it.

- keep_posterior:

  Keep the `block_factor_posterior` in the result.

- keep_residuals:

  If `TRUE` (default), keep the residuals (`residuals`, genes x
  samples), which `plot(type = "correlation")` needs. Set `FALSE` to
  save memory.

## Value

An object of class `gensbm_functional_modules`:

- `genes`:

  A data frame, one row per gene: `gene`, `module` (level 1; `NA` when
  the gene shares no driver or its module is smaller than
  `min_module_size`), `module_robust`, one column per higher level
  (`level2`, ...; `NA` when the gene's module stands alone at that
  level), `loading`, the gene's loading on the latent factor of its
  module (the posterior mean over the kept sweeps of all chains,
  counting a sweep in which the gene is outside the module as zero), and
  `kme`, the correlation of the gene with its module eigengene. The sign
  of `loading` is relative within a module and is oriented to agree with
  `kme`.

- `factor_loadings`:

  The output of
  [`rgraphtool::block_factor_loadings()`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.html)
  for the reported modules: `loading`, `loading_sq` (posterior mean of
  the squared loading, the share of the gene's variance that the
  module's factor explains) and `membership`.

- `levels`:

  A list of data frames, one per level: `group`, `size` (genes),
  `children` (groups of the level below), `robustness` and `robust`.
  Above level 1 only groups with at least two children are listed.

- `summary`:

  One row per level: groups, robust groups, and the share of genes in
  robust groups (`NA` with fewer than five groups).

- `modules`:

  Named integer vector of level-1 labels for every gene (singletons
  included), usable as `blocks` elsewhere.

- `eigengenes`:

  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  of the reported modules.

- `residuals`:

  The scaled residuals the model was fitted to (genes x samples), with
  `keep_residuals = TRUE`.

- `shared`:

  Share of genes that share a driver, averaged over the kept sweeps;
  `noise_shared` is the same on matched noise.

- `chain_diagnostics`:

  One row per chain, over the kept sweeps: `log_posterior` (mean,
  relative to the best chain), `rise` (its mean in the second half minus
  the first), `sd` (its spread within a half), `blocks` and `agreement`
  (overlap of the chain's own consensus with the reported modules).
  Chains that sample the same distribution differ in `log_posterior` by
  about `sd` and have no `rise`. Printing the fit says so when the mean
  `rise` exceeds the mean `sd`: the chains were still improving, and
  more sweeps would change the modules.

- `chain_agreement`:

  Mean pairwise overlap of the chains' level-1 consensus partitions.

## Details

The model is a tree of hidden drivers. Every gene in a module is a noisy
copy of the module's driver, with its own strength (a loading between -1
and 1). Every module driver is in turn a noisy copy of a program's
driver, and so on up the levels. Two genes correlate by the product of
the strengths along the path between them. Loadings are averaged over,
and the number of modules and programs is sampled from the posterior
([`rgraphtool::sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.html)).

Use this for the *functional* question: which genes co-vary, whatever
the cause (a shared regulator, a pathway, cell-type composition).
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
answers the *regulatory* question of direct links between genes. Partial
correlations remove the shared driver that defines a co-expression
module, so modules of this kind are largely invisible to it.

What the result says:

- A gene that shares no driver with any other gene is left unassigned
  (`module` is `NA`). On pure noise every gene is.

- Posterior chains of this model rarely move between modes, and they
  settle at different values of the log posterior (`chain_diagnostics`).
  The reported modules are therefore the consensus over the kept samples
  of all chains together, which is more reproducible between runs than
  the consensus of any one chain. It summarizes the chains; it is not an
  average over the posterior, because the chains do not mix.

- Robustness is measured against the chains: a module is robust when the
  chains' own consensus partitions hold a group with Jaccard overlap of
  at least `min_robustness` on average. Report robust modules, not one
  partition.

- Agreement between chains cannot tell discrete modules from a continuum
  that every chain cuts the same way.

- A level with fewer than five groups to score has no robustness
  summary: one group changing would move it by tens of points.

## See also

[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
for the regulatory network.

## Examples

``` r
set.seed(1)
M <- 60
drivers <- matrix(rnorm(3 * M), 3, M)
b <- rep(1:3, each = 15)
expr <- 0.8 * drivers[b, ] + 0.6 * matrix(rnorm(45 * M), 45, M)
rownames(expr) <- paste0("g", 1:45)
fm <- fit_functional_modules(expr, chains = 4, sweeps = 50)
fm
#> Functional modules (nested block-factor model): 45 genes, 59 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 3 modules holding 100% of genes; 3 robust across chains (too few for a stable share)
#>   level 2: no programs
#>   level 3: no groups
#>   chains: log posterior spread 1 between chains, 7 within; agreement with the reported modules 1.00
#>   -> report the robust modules; chain agreement does not prove modules are discrete
table(fm$genes$module, b)
#>    b
#>      1  2  3
#>   1 15  0  0
#>   2  0 15  0
#>   3  0  0 15
```
