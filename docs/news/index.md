# Changelog

## gensbm 0.13.1

- **Deviance residuals for counts: `normalize = "deviance"`** in
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  and
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md).
  Counting noise is larger in shallow samples and low-count genes. Log
  transforms leave that in the data, and the models read it as shared
  structure. Deviance residuals of a negative binomial model with one
  dispersion scale every count by its own noise, and behave like a log
  at high counts. On simulated counts with four planted modules
  (`tools/calibration/calib-count-transform.R`, 300 genes, functional
  modules):
  - low counts (median 8, depths varying several-fold): pure noise was
    called modular in every fit after a log transform and in none after
    deviance residuals. Agreement with the planted modules (NMI) was
    0.89 against 0.59, with 4 modules found against 16.
  - bulk counts (median 300): the two agree (NMI 0.88 to 1.00), and both
    are better than Pearson residuals, which split modules when genes
    differ in variability (0.67 to 0.72 where the others reach 0.88 to
    0.94).
  - `log1p_cpm`, `log2p1` and the `DESeq2` transform stay available.
    They gave the same correlations, edges and modules as each other.
- **Noise filter for counts.** New
  [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
  estimates, per gene, the share of its variation between samples that
  is biological and not counting noise, and tests whether there is any
  (score test for overdispersion). With `normalize = "deviance"`,
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  now keeps only the genes detected at FDR 0.05 (`max_noise_padj`,
  `NULL` to keep all). Dropped genes are reported in a message, or in a
  warning when more than half are dropped (class `gensbm_noise_filter`),
  and the result has the reliability table of every gene with a `kept`
  column. `min_reliability` sets a fixed threshold instead or as well.
  - Simulated counts (`tools/calibration/calib-count-reliability.R`):
    agreement with the planted modules rose from 0.63 to 0.82 in the
    low-count profile at 200 samples and from 0.81 to 0.91 in the bulk
    profile at 50 samples. The test adapts to the number of samples, and
    was at or near the best of the criteria tried in every setting.
  - Single-cell pseudobulk (OneK1K, six cell types): 22% to 89% of genes
    are kept. Left in, the dropped genes are placed in modules, and that
    placement does not reproduce between halves of the donors (adjusted
    Rand index at most 0.06). The gain for the kept genes is not
    consistent across cell types.
  - Bulk (three datasets, 2 to 28 million reads per sample): no gene is
    dropped.
  - The test takes the size factors as exact, so a high-count gene can
    pass with no biological variation. It errs towards keeping genes.
- **Noise filter per cell type.**
  `aggregate_pseudobulk(normalize = "deviance")` runs the same filter
  within each cell type, so each matrix of `by_cell_type` keeps the
  genes that cell type can detect, and its result has the `reliability`
  table of every gene and cell type. One report lists the genes kept per
  cell type (a warning when a cell type loses more than half, or all, in
  which case it is left out).
  [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
  gains `group`, to run the test within each condition.
- **Conditions with different genes are reported.**
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  with `genes = "intersect"` and
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  now say how many genes are dropped for not being in every condition,
  and which condition limits the set (class `gensbm_gene_sets`: a
  message, or a warning when more than half are dropped). A gene absent
  from a condition is not evidence of lost co-expression.
- **[`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)**
  thins read counts so that every condition has the same distribution of
  depths: within each condition samples are ranked by size factor, and
  each is thinned to the smallest depth at its rank among the
  conditions. `aggregate_pseudobulk(match_depth = TRUE)` does it between
  cell types before normalizing. Without it,
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  now returns the relative `depth` of each cell type and gives a message
  when they differ by more than 20%.
- **New vignette `single-cell`**: the workflow from cells to modules per
  cell type on simulated data with a known answer (pseudobulk, depth of
  each cell type, noise filter, modules of one cell type, and the
  comparison of cell types with and without matched depth).
- **Comparing conditions on counts needs equal depth.** New
  `tools/calibration/calib-count-layered.R` (100 simulated datasets per
  setting, same co-expression in both conditions, rejection rate at
  0.05):
  - Equal depth, noise filter per condition:
    [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
    0.03 (modules 0.07),
    [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
    0.05. Selecting genes with the filter does not disturb either test.
  - One condition at a quarter of the depth:
    [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
    0.85 (modules 0.34), with or without the filter. The shallower
    condition has weaker correlations with no change in biology.
    [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
    stays at 0.05.
  - At half the depth
    [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
    rejects at 0.37, at 0.8 of the depth at 0.07.
  - After
    [`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md):
    0.01 for
    [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
    and 0.05 for
    [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md),
    with fewer genes kept (47 against 64 shared).
  - A module lost in one condition is found in 95% of datasets at equal
    depth.
- New vignette “Count data: normalization and counting noise”.
- New
  [`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md):
  median-of-ratios size factors without `DESeq2` (equal to
  [`DESeq2::estimateSizeFactorsForMatrix()`](https://rdrr.io/pkg/DESeq2/man/estimateSizeFactorsForMatrix.html)),
  for dense and sparse counts.
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  estimates them from all genes, before filtering.
- In `aggregate_pseudobulk(normalize = "deviance")`, each `by_cell_type`
  matrix holds residuals around that cell type’s own gene means.
- The warning for count-like input now points to
  `prepare_expression(normalize = "deviance")`.
- **`recount3` studies are now cached as read counts.**
  [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
  stored
  [`recount3::transform_counts()`](https://rdrr.io/pkg/recount3/man/transform_counts.html),
  which rescales every sample to 40 million reads. Library sizes were
  then nearly equal whatever the real sequencing depth, and the counting
  noise of a gene could not be worked out from its count. The counts are
  now recovered from the base-pair coverage and each sample’s average
  mapped read length, so they are fragment counts at the real depth.
  Expression Atlas studies already held read counts and do not change.
  - Raw files and datasets carry `count_type` (`"read_counts"`).
  - A raw file cached by an earlier version gives a warning. Download it
    again with `force = TRUE`, or rebuild with
    `build_expression_cache(force = TRUE)`.
  - Processed datasets change after a rebuild: the gene filters use
    counts and CPM, and the normalization sees the real library sizes.

## gensbm 0.13.0

Functional modules change with this version: refit before comparing with
earlier results.

- **Better sampler (rgraphtool \>= 0.7.0, now required).** The sampler
  behind
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  and
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  could hardly split or merge modules once programs had formed, so
  chains kept the coarse modules they first reached. It now splits and
  merges modules inside and across programs and moves groups of genes
  between two modules. On three TCGA cohorts (BRCA, KIRC, LUAD; paired
  tumour and normal, 1000 genes):
  - the log posterior is 1300 to 5300 nats higher;
  - modules are finer: 71 to 82 modules of five or more genes holding 80
    to 84% of genes, where earlier versions reported 40 to 55 larger
    modules holding about 93%;
  - on simulated data with six planted modules the fit reports 6.0 to
    6.1 modules on average, where the old sampler reported 6.4 to 6.8;
  - a fit takes about 10 minutes at the defaults (8 chains, 1000
    sweeps), up from 5 to 7.
- **The reported modules are the consensus over all chains together**,
  no longer the consensus of the one chain that agreed most with the
  others. Chains still do not mix, and pooling them is what makes a fit
  reproducible. Two fits with different seeds on the same cohorts agree
  with an adjusted Rand index of 0.75 to 0.89 over all reported modules
  (0.87 to 0.88 with 3000 sweeps) and 0.98 to 1.00 over the robust
  modules. The consensus summarizes the chains; it is not an average
  over the posterior.
- Robustness is scored against every chain’s own consensus (before:
  against the chains other than the reported one). `reference_chain` is
  gone from the fit.
- `chain_diagnostics` in the fit: per chain, the mean log posterior
  relative to the best chain, its rise between the halves of the kept
  sweeps, its spread, the number of blocks and the agreement of the
  chain’s consensus with the reported modules. Printing a fit adds a
  line on the chains and says when they were still improving. At the
  default 1000 sweeps they were in all three cohorts; with 3000 sweeps
  one cohort’s chains levelled off (spread between chains 53, within
  42).
- With `positive = TRUE` and two gene sets that are exact mirror images,
  one side can now come back as two modules: each side’s driver is
  almost its program’s driver, so splitting a side costs little. The old
  sampler did not reach those states.
- What was tried and did not help the chains mix: longer runs with the
  old moves (agreement flat from 500 to 8000 sweeps), a deeper hierarchy
  (levels above the fourth stay empty) and replicas on fewer coordinates
  (no exchange accepted at 1000 genes).

## gensbm 0.12.1

- The `ggplot2` hierarchy plots scale their lines, points and labels
  with the number of panels (rgraphtool \>= 0.6.8, now required). The
  panelled view of `plot_rewiring(type = "hierarchy", separate = TRUE)`
  was heavy and crowded. Hub labels that would overlap are dropped.
- A dataset-cache test simulated counts with no correlation, so the
  network fitted to them had no edges and warned. The counts now have
  co-expressed genes and the test checks that the network has edges.

## gensbm 0.12.0

### One name for the smallest group: `min_module_size`

`min_size` and `min_block_size` are now `min_module_size` everywhere, as
in the fitting functions. This renames an argument of
[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md),
[`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md),
[`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md),
[`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md),
[`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md)
and
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md).
Calls that used the old names by name stop with an unused-argument
error.

### Default seeds

[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
(rotations) and
[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
(cross-fitting folds) keep a default seed, so that the same call gives
the same result, and it is now `17L` in both (it was `42L` and `1L`).
Results of calls that relied on the default change slightly.
`seed = NULL` uses the current random state. The permutation tests still
default to `seed = NULL`.

### Plots and tables for functional modules

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  and
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  fits
  ([`plot_functional_modules()`](https://diogro.github.io/gensbm/reference/plot_functional_modules.md)):
  the correlations between genes ordered by program and module
  (`type = "correlation"`, one panel per condition for a layered fit);
  gene loadings by module, or in one condition against another;
  correlations between module eigengenes; and, for a layered fit, the
  coherence of each module in each condition.
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  keeps its residuals for the heatmap (`keep_residuals = TRUE`).
- [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md)
  takes these fits: `"genes"` and `"modules"` (`level = 1L` for
  programs). A layered fit’s module table carries coherence and
  modularity per condition.

### Figures: two engines, one colour scale

- Every figure has a `ggplot2` version and a base R version, chosen by a
  new `engine` argument. This includes the hierarchy plots
  ([`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  and the hierarchy views of
  [`plot_rewiring()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md),
  [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  and
  [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md)),
  [`plot_module_marginals()`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  and
  [`plot_bipartite_modules()`](https://diogro.github.io/gensbm/reference/plot_bipartite_modules.md),
  which were base R only; their `ggplot2` versions come from rgraphtool
  0.6.7, now required.
  [`explore_network()`](https://diogro.github.io/gensbm/reference/explore_network.md)
  stays an interactive HTML view. `"auto"` (default) uses `ggplot2` when
  it is installed and base graphics otherwise, so the plots no longer
  stop without `ggplot2`.
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  and
  [`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
  also default to `"auto"`. Both engines draw the same numbers; the base
  versions return the plotted data invisibly.
- With `ggplot2` installed, the hierarchy plots now return a `ggplot`
  object where they returned the layout. Legends and labels are added
  with `+`; `annotate` applies to base graphics only. Pass
  `engine = "base"` for the previous behaviour.
- Positive is blue and negative is red in every diverging scale:
  module-trait correlations, the block-affinity matrix, CILP shifts, the
  change in hub connectivity, module attributes on the network of
  modules, and the new correlation heatmaps. Several of these were red
  for positive before.
- Plot titles, axis labels and legends are in plain language.

### Documentation

- Help pages rewritten in plain language, with British spelling as in
  the articles.
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  documented `pairs = "pooled"` as the default; the default is
  `"union"`.
- The differential expression article called
  [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
  with an argument it does not have.
- README quick start no longer puts the condition in the design.

## gensbm 0.11.0

### Loadings on the latent factors

[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
and
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
report the model’s own loadings: `loading` (or `loading_<condition>`) is
the posterior mean of the gene’s loading on its module’s latent factor,
over the kept sweeps of all chains
([`rgraphtool::block_factor_loadings()`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.html),
rgraphtool \>= 0.6.4). The correlation with the module eigengene, which
`loading` held before, is now `kme` (`kme_<condition>`).
`factor_loadings` holds the full matrices, with the squared loadings and
each gene’s membership. The noise floor of the model loadings is lower
than that of eigengene correlations but not zero (coherence 0.12 against
0.16 for 12 unrelated genes and 50 samples).

### Functional modules across conditions

[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
finds one set of co-expression modules for several conditions. The
conditions are layers of one model
(`rgraphtool::sample_block_factor(layers = )`, rgraphtool \>= 0.6.3):
they share the modules and programs, and every gene has one loading per
condition. A gene that follows a module in one condition only stays in
the module, so the modules are a common reference and the differences
are read from the loadings.

- Each condition is residualized and scaled by itself.
- Per condition: gene loadings on the module’s latent factor and module
  coherence (their mean square), both read from the sampler;
  correlations with and between module eigengenes; and whether the
  condition’s own fit finds each module.
- Is one condition more modular? Each module’s contribution to the
  modularity of the squared-correlation graph of a condition
  (`modularity_<condition>`, the per-module assortativity of Zhang and
  Peixoto up to a constant), summing to `condition_summary$modularity`.
  It is computed without a gene x gene matrix.
- [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
  tests whether the modularity, and each module’s contribution, differ
  between two conditions, by permuting the condition labels over the
  pooled residuals. The modules stay fixed, which makes it mildly
  anti-conservative: with no true difference, up to 8.5% of the global
  p-values were below 0.05 in simulation (4-6% with modules that do not
  depend on the tested samples). `split = TRUE` adds a split-sample test
  of the global difference: the modules are refitted on half of each
  condition’s samples and the difference is tested on the other half,
  both ways. Its rate was 5-5.5% with conditions of equal size and 7%
  with 70 and 30 samples.
- The fit works wherever a
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  fit does: `fit_cilp(blocks = )` tests changes in coordination, and
  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  tests whether differential expression follows the modules.
- In a simulation with a module present in one of two conditions (50
  samples each), the module was recovered whole in 6 of 6 runs; a fit
  with one loading per gene split it in about half.

### Gene Ontology sets for any species

[`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
builds the `gene_sets` input of
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
from a Bioconductor annotation package (`org.Mm.eg.db`, `org.Dm.eg.db`,
…). It finds the identifier type of the genes, keeps the chosen GO
branches, adds ancestor terms, and names sets by GO id and description.
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
itself was never tied to a species; this removes the manual step.

### Direct and propagated changes are cross-fitted

[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
cross-fits its conditioning neighbours (`cross_fit = TRUE`, the
default). Edges selected on the tested samples have inflated
coefficients, and a gene with no direct effect next to a strongly
changed gene was called a driver or masked far too often: in simulation,
p \< 0.05 for 18-22% of such genes, against 5% with the true edges. Each
half of the samples is now tested with edges re-selected on the other
half (shrinkage partial correlations, `edge_factor = 2` times as many
edges as the network has), and the two tests are combined by Stouffer’s
z. The rate drops to 6-7%, with power at 0.97 against 0.98. Results
change: use `cross_fit = FALSE` only with a network that was not fitted
on the same samples. A change arriving through a link the selection
misses is still read as direct; the extra edges reduce that
(`tools/calibration/calib-direct-de.R`).

### Functional modules from correlations, with no network and no threshold

[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
finds modules of co-varying genes, and programs of co-varying modules,
directly from the correlations of the residuals. It answers the
functional question (which genes co-vary, whatever the cause);
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
keeps answering the regulatory one (direct links). Partial correlations
remove the shared driver that defines a co-expression module, so those
modules were largely invisible to it.

- Functional modules can be the blocks of the block-level tests.
  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
  [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  (methods `"block_eb"` and `"marginal"`) and
  [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
  take the fit in place of the network, and
  [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  and
  [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md)
  take it as `blocks`. Genes in no reported module are in no block.
  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  still needs a network.
- The model is a tree of hidden drivers
  ([`rgraphtool::sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.html),
  rgraphtool \>= 0.6.1): each gene is a noisy copy of its module’s
  driver with its own loading, and each module driver is a noisy copy of
  a program’s. Loadings are averaged over and the number of modules is
  sampled, so there is no density, top-k or soft-power parameter.
  Anti-correlated genes or modules share a driver through loadings of
  opposite sign; `positive = TRUE` keeps them in separate modules.
- A gene that shares no driver is left unassigned. On matched noise for
  three 1000-gene cohorts, 0.1-0.2% of genes shared one; in the cohorts,
  all did.
- Robustness is measured between independent chains, on their consensus
  partitions. With 16 chains, 39-53% of genes sat in modules that every
  chain reproduced (GTEx liver, DMEL head, blood), where the pcor SBM
  had 0-1 reproducible modules. Reproducible programs held 38-47% of
  genes at 694-1126 residual df and 15% at 193. Levels with fewer than
  five groups are not scored.
- With more than 10 genes per residual df, short chains on matched noise
  report how many genes noise groups (`noise_shared`).
- Agreement between chains cannot tell discrete modules from a continuum
  that every chain cuts the same way.
- [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
  accepts the result directly: it tests genes in reported modules
  (`level = 0`) or programs (`level = 1`) against every fitted gene, and
  keeps the module ids.
- New article, *Functional modules from correlations*: why partial
  correlations miss co-expression modules, how to read the results, what
  no structure looks like, and a TCGA breast cancer example.

### Posterior modes: several chains, and what holds across them

[`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
ran one MCMC chain from the fitted partition. On 1000-gene networks of
real cohorts (LIVER, BLOOD, DMEL head), independent fits differed by
55-136 nats, and 4 chains found 2-4 posterior modes that no chain ever
moved between: one chain hid the multimodality.

- `chains = 4` (default) starts chains from independent fits of the same
  model, pools their samples and clusters them into modes. `cores` runs
  them in parallel.
- `mode_table` lists each mode’s sample share, the chains that reached
  it, mean description length, within-mode entropy and an approximate
  evidence (a ranking, not probabilities). `chain_modes` and
  `chains_mix` show whether chains moved between modes.
- What holds across modes: `module_robustness` (each module’s best
  Jaccard overlap with a block of every other substantial mode),
  `gene_certainty$cross_mode_stability`, and `mode_agreement` (NMI
  between mode consensus partitions).
  [`print()`](https://rdrr.io/r/base/print.html) reports how many
  modules are found in every mode. On LIVER none of 8 modules was (best
  mean Jaccard 0.53); on DMEL head one module of 699 genes was (0.89).
  Report robust modules, not one partition.

### What real signal looks like: false modules on noise

`pcor_shrink` networks of pure noise were called modular. Three causes,
three fixes.

- **Weight scale (`weight_scale`, default `"excess"`).** The kept
  weights are the tail of \|z\| above the selection threshold, and a
  normal fits that skewed tail badly. Splitting blocks then paid off as
  a mixture of normals, so pure noise gave 2 blocks with a 55-113 nat
  gain at any sample size, and the gain changed with the units of z.
  `"magnitude"` and `"sign"` now model the excess \|z\| - t as
  exponential, which fits a thresholded tail. On noise this removed
  every false split (raw weights: 2 of 8 at df \>= 60), and on blocks
  carried only by weight magnitudes it kept most of the power (NMI
  0.31-0.43 against 0.28-0.32 raw). `"rank"` (normal scores of ranks)
  also removed the false splits but lost the weight-only blocks; `"raw"`
  keeps the old behaviour.
- **No signal, no edges.** With shrinkage intensity 1 every partial
  correlation is 0, and the top-k of zeros was an arbitrary tie order:
  the first genes became hubs joined to every other gene. Such data now
  give an edgeless network and a warning.
- **Low-df guard (`null_reps`).** With many genes per residual degree of
  freedom, each gene’s residuals live in a low-dimensional space and the
  correlation graph of pure noise is a geometric graph full of
  triangles: 500 noise genes on 10 df gave 20-30 blocks, and noise
  looked modular from about 25 genes per df. Above 10 genes per df the
  pipeline is now refitted to 3 matched noise datasets, and the network
  is called modular only if its gain over one block exceeds the noise
  maximum and the noise mean + 3 sd. The noise gains are returned in
  `null_calibration`, and [`print()`](https://rdrr.io/r/base/print.html)
  shows the gain the modularity call rests on. The noise is shrunk with
  the data’s own intensity (new `pcor_lambda` argument; the fit records
  `shrink_lambda`): noise alone estimates intensity 1 at these sizes,
  which empties its graph and made the first version of the guard
  vacuous (threshold 0 on STAD).

### Hierarchy module arcs

- `plot_expression_hierarchy(arc_level = )` marks the modules of a
  chosen hierarchy level with arcs outside the circle, labelled `M<id>`
  as in `plot_block_network(level = )`. Level-0 arcs take the module
  colours of their genes. With `label_top`, the hub-gene labels move
  outside the arcs. `arc_labels = FALSE` drops the module labels.
  Requires rgraphtool 0.5.6.

### Plot colours

- Hierarchy plots draw the tree in graph-tool’s light blue (`#729fcf` at
  alpha 0.6). It was firebrick. The new `tree_col` argument of
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  sets it.
- Condition-rewiring hierarchy overlays draw the tree in light grey
  (`#d3d7cf`), clear of the edge-status colours. Conserved edges are now
  dark slate (`#475569`), so they stand apart from the tree.
- Hierarchy plots no longer link each gene to its finest module in the
  tree, as in graph-tool’s `draw_hierarchy()`: the tree starts at the
  finest modules, so it no longer covers the edges near the circle.
  `plot_expression_hierarchy(tree_leaves = TRUE)` draws those links
  again. The remaining tree is drawn more prominently (width 2.4, set
  with `tree_lwd`; larger module nodes; a white halo keeps it visible on
  dense edges). Hierarchy plots also look the same at any figure size:
  line widths and point sizes scale with the circle (`size_scale`),
  margins are compact (`mar`), and module labels that would overlap are
  left out. Requires rgraphtool 0.6.2.
- `plot_cilp(type = "hierarchy")` hides the tree by default, since it
  was drawn over the edges and hid the CILP colours. It keeps the module
  arcs. `show_tree = TRUE` brings the tree back in light grey
  (`#d3d7cf`). Stable edges are now drawn at alpha 0.6.
- Edge colours follow the network’s `weight_model`, showing the part of
  the weights the block model used:
  - `"signed"`: a red-grey-blue diverging scale, since sign and size are
    one continuous weight.
  - `"magnitude"`: viridis on `|weight|`, since signs carry no block
    structure.
  - `"sign"`: two hues (`neg_col`, `pos_col`), each darker for larger
    `|weight|`, since the sign is modelled per block pair.
  - `"topology"`: one grey, since weights did not enter the partition.

  Networks without a weight model get viridis when every weight is
  non-negative and the diverging scale otherwise. The scales apply to
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md),
  [`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
  and
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md),
  in both the base and ggplot engines. A palette name in `edge_palette`
  overrides them.
- Edge widths scale with `|weight|` in the same plots (constant under
  `"topology"`). Thin edges are drawn first.
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  gains `edge_lwd` to set them.
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  keeps widths by edge count. Requires rgraphtool 0.5.4.

### Decision: how edge-weight signs enter the block model (`weight_model = "auto"`)

This changes the default, and the reasoning matters for the paper.

**The question.** The sign of a partial correlation has two biological
readings:

- **Edge-level (regulation).** A module can mix activating and
  repressing partners. Sign varies within modules, and only the
  magnitude should depend on blocks.
- **Block-level (broad shifts).** Shifts between modules make module
  pairs anti-correlated. Sign then depends on the block pair.

Which one holds is an empirical question about the data. It shouldn’t be
fixed in advance.

**Why the old default failed.** `weight_model = "signed"` modelled z =
atanh(pcor) with one normal distribution per block pair.

- A thresholded graph keeps only large \|z\|, so the kept z are bimodal:
  positive and negative mass, nothing near zero.
- One normal per block pair fits that badly. The model then rewards
  splitting blocks by sign, regardless of the biology.
- This was hidden until rgraphtool’s weight-informed spectral starts
  (rgraphtool 0.5.3) let the search reach that optimum. On
  `example_expression`, the signed model’s best partition had 27 nats
  less description length than the module partition the old search
  returned. It matched the simulated modules at NMI 0.10, against 0.77
  before.
- The older claim that `"signed"` recovers modules where `"magnitude"`
  does not was partly a search artifact. Also, `"magnitude"` dropped the
  signs, so its description length was never comparable with
  `"signed"`’s.

**What `"auto"` does.** It fits four hypotheses. Each encodes the same
data, every signed weight, so their description lengths can be compared
directly. `"auto"` keeps the shortest, and `weight_model_comparison`
reports all four.

- `"topology"`: blocks shape only which edges exist; the weights follow
  one global distribution. Its weight code is the best block-independent
  code, plus log 3 for choosing it.
- `"magnitude"`: a normal model of \|z\| per block pair. It used an
  exponential, whose mode at 0 doesn’t fit thresholded weights. Signs
  are coded once for the whole graph (sign as edge-level).
- `"sign"`: \|z\| and a sign probability per block pair (sign as
  block-level).
- `"signed"`: the old default.

**Evidence.** Simulations used Gaussian networks of three 30-gene
modules (600 samples, partial correlations about 0.3), turned into
graphs by `fit_expression_network(method = "pcor_shrink")`, with flat
SBMs and best of 3 runs. Each cell gives how far behind the best model
it is (nats), wins out of 3 replicates, and NMI with the true modules:

| Data | signed | magnitude | sign | topology |
|----|----|----|----|----|
| signs mixed within modules | +102, 0/3, 0.93 | +9, 1/3, 0.66 | +12, 0/3, 0.63 | +2, 2/3, 0.95 |
| negative edges between modules 1 and 2 | +38, 0/3, 0.79 | +20, 0/3, 0.62 | 0, 3/3, 0.62 | +68, 0/3, 0.66 |
| positive edges only | +10, 1/3, 0.71 | +17, 0/3, 0.54 | +15, 0/3, 0.66 | +10, 2/3, 0.91 |

- **Each mechanism is identified.** Edge-level signs favour `"topology"`
  or `"magnitude"`, and the modules then come from topology. Block-level
  signs favour `"sign"`, which wins every replicate while `"topology"`
  loses by 68 nats.
- **`example_expression`** (single fit), which has mixed-sign modules:
  - `"magnitude"` wins with the PP block model (NMI 0.78, assortativity
    1);
  - `"sign"` is 1.0 nat behind and `"topology"` 3.4 nats behind;
  - `"signed"` is 195 nats behind.

**Caveats.**

- When weights may shape blocks, partitions can partly follow edge
  strength, which tracks degree in these simulations (NMI 0.54-0.66).
  `"topology"` avoids that when the weights don’t really differ between
  blocks.

- The simulations used flat SBMs; `"auto"` also compares nested SBMs and
  PP.

- `"auto"` costs four structure fits.

- The
  [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
  sample-size cut-offs and the expCovar benchmarks predate this change
  and need rerunning.

- `"unweighted"` is now an alias for `"topology"` (same partition).

- `method = "mdl_cov"` halves PseudoNormal’s pseudo-likelihood
  (rgraphtool’s new `pl_weight = 0.5`, the composite-likelihood
  correction).

  - The pseudo-likelihood counts each edge’s evidence in both endpoint
    conditionals. Together with the cheap quantized weight prior, that
    admitted about 7.5% of null pairs at any sample size.
  - On GMRF chains, false edges went from 13-143 to 0. Recall is
    unchanged when samples outnumber genes: 1.00 at 40 x 1000 and 100 x
    400, 0.94 at 200 x 150.
  - When genes outnumber samples the corrected fit can return no edges
    (as at 200 x 60), and the `auto` guardrail falls back to
    `shrink_cov`, then `pcor_shrink`.
  - Requires rgraphtool \>= 0.5.2.

- `method = "shrink_cov"` no longer returns 0 edges. It shrank the
  residual covariance (Ledoit-Wolf style, intensity 0.4-0.9 at the
  sample sizes where it is used) and then fed it to PseudoNormal as the
  exact second moment of `df_resid` samples. That shrank every partial
  correlation, so no edge was worth its cost. In simulations it returned
  0 edges at every size tried.

  - It now fits the unshrunk residual Gram matrix with continuous
    Laplace (L1) weight priors.
  - On GMRF chains it recovers edges at precision 1.00: recall 0.97 with
    40 genes x 120 samples, 0.74 with 200 x 100, and 0.29 with 200 x 60.
  - It is more conservative than `mdl_cov` (recall 0.75-1.00 at
    precision 0.60-0.86 on the same data).
  - `method = "auto"` used to fall back from it to `pcor_shrink`, so
    auto results change where `80 <= df_resid < 120`.

- [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
  no longer falls back silently when an optional package is missing. It
  warns, and records the method actually used in `qc` (`normalization`,
  `cpm`, `outlier_method`). The fallbacks are:

  - without DESeq2, log2(1 + CPM) instead of VST;
  - without edgeR, library-size CPM instead of TMM;
  - without rrcov, MAD outliers instead of robust PCA.

- [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
  gains arguments for cohorts the automatic covariate rules don’t fit,
  such as non-human data:

  - `covariates` and `continuous_covariates`: a given nuisance design
    (still checked for missingness, a single level or a dominant level);
  - `min_mean_count` and `max_low_cpm_prop`: extra gene filters;
  - `drop_genes`: gene IDs, or a function;
  - `annotate_genes`: may now be a function.

- `qc` also records `covariate_selection` and `design_columns`.

- Automatic nuisance-covariate selection was rewritten. It used to
  regress out biology and drop the covariates that matter. Cached
  datasets other than GTEx and TCGA change.

  - Continuous covariates (RIN, age, …) were always dropped outside
    GTEx/TCGA: any column with 20 or more distinct values was discarded
    before continuous detection ran. Numeric columns with 10 or more
    values, including numbers stored as text, are now continuous.
  - Columns describing the biology (disease, condition, treatment,
    genotype, cell type, …) are no longer regressed out; they are listed
    in `qc$condition_columns`.
  - Rare factor levels (2 or fewer samples) are pooled into “other”,
    instead of dropping the whole factor. One dominance rule applies
    everywhere: a level above 98% (it was 75% outside GTEx/TCGA, which
    dropped e.g. 80/20 sex).
  - A degrees-of-freedom budget replaces the TCGA batch cap: if the
    design would use more than a quarter of the samples, the factors
    with the most levels are dropped, with a warning
    (`qc$budget_dropped`).

- Several samples per `individual` (or `sample`) were summed as
  technical replicates, which merged timepoints and tissues of a donor.
  Only explicit technical-replicate columns are summed now; repeated
  individuals are kept, with a warning.

- The control-sample filter no longer counts missing labels as controls.
  It warns when it skips a column for having too few controls.

- GTEx BLOOD drops the hemoglobin genes by ID, not the three most
  expressed genes. The BLOOD and STOMACH rules apply only to GTEx.

## gensbm 0.10.0

Correctness fixes from the Milestone 9 review. Several change results
that were previously wrong without any error or warning.

### Breaking changes: one residual representation

These change numerical results.

- Results no longer depend on the arbitrary orthonormal basis `Q` used
  by
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md).
  Before, `transform = "zscore"` re-centred the rotated residual
  coordinates, and `"nonparanormal"` ranked them, so gene-gene
  correlations shifted by up to about 0.1 with the choice of basis. Now:
  - `"nonparanormal"` is applied to samples before projection.
  - Scaling after projection uses the exact residual df, with no
    re-centring.
- The network estimators read basis-free statistics:
  - `pcor_shrink` and `shrink_cov` use sample-space residuals.
  - `mdl_cov` uses the Gram backend with a known zero mean (for up to
    4000 genes).
- Without a `design`, an intercept-only design is projected out, so
  `df_resid` is `M - 1`, not `M`, in
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  and
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md).
  `net$projection` is now always present.
- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  and
  [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
  keep the best of `nruns = 5L` SBM minimizations (they used to run
  one). With one run and `weight_model = "signed"`, one seed in six
  stopped at 3 modules with assortativity 0.14 instead of 4 modules at
  0.98. Fits take about 2x longer.
- New `cores` argument (default `getOption("gensbm.cores")`) runs the
  `nruns` independent starts in parallel worker processes, through
  [`rgraphtool::parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.html).
  Results are identical for any `cores`. It is available in:
  - [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  - [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
  - [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md)
    (now `nruns = 5L` by default)
  - [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  - `polish_network(method = "restarts")`
- `fit_expression_network(weight_model = )` now defaults to `"signed"`.
  `"magnitude"` discards the sign of partial correlations. On two
  30-gene rings it returned a single block where `"signed"` recovered
  the modules, because the thresholded topology alone did not support
  the split.
- Module eigengenes are computed on the design residuals by default, so
  they no longer carry the nuisance signal (e.g. batch) that the network
  was fitted without. This affects:
  - `fit_expression_network(eigengenes = "residuals")`; use
    `eigengenes = "raw"` for the old behaviour.
  - Layered fits.
  - [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).
- `build_layered_expression_graph(top_n = )` ranks genes by residual
  variance on the original scale. Before, it ranked by the variance of
  z-scored values, which made the selection effectively random.
- [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md):
  - Fits each training fold on the raw training samples with the
    training design.
  - Maps test folds through the training marginals under
    `"nonparanormal"`.
  - Stratifies folds by the design’s categorical variables.
- [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
  evaluates the test cohort on sample-space residuals.

### Calibrated differential co-expression

- [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md):
  - Shrinks all layers with one common intensity by default
    (`shrinkage = "common"`). Before, per-layer intensities made partial
    correlations of a 25-sample group about 3 times smaller than those
    of a 250-sample group.
  - `method = "auto"` picks one estimator for every layer.
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  replaces the analytic Fisher-z test, which was very conservative for
  shrinkage estimates (about 0.1% of null edges at p \< 0.05, near-zero
  power):
  - It uses a permutation null (`n_perm = 200L`) that replays each
    layer’s edge selection.
  - Edges are only called “gained”, “lost”, “rewired” or “sign_flipped”
    when the change is significant.
  - In simulations, about 5% of null edges have p \< 0.05, the false
    discovery proportion is about 0.04, and power to detect sign flips
    is 0.80 to 0.93.
- [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  adds permutation-calibrated `z_k_in`, `pvalue_k_in` and `padj_k_in`
  (and `k_total` analogues). Before, raw shifts favoured the larger
  condition for most genes.
- [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
  is vectorised.
- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
  adds a permutation-calibrated two-layer Jaccard test: `z_jaccard`,
  `pvalue_rewired` and `padj_rewired`.

### Conditions that measure different genes

- `build_layered_expression_graph(genes = "union")` keeps every gene
  measured in any condition, instead of only the shared ones
  (`"intersect"`, still the default).
  - Each condition’s network is estimated on its own genes.
  - `gene_present` (genes x conditions) records where each gene was
    measured.
- Independent-layers fits treat each condition’s measured genes as a
  known vertex set (rgraphtool’s new `present` argument). A gene missing
  from a condition is then not read as that gene losing all its edges.
- Partial correlations condition on all genes of a condition, so shared
  pairs can differ between conditions only because the gene sets differ.
  Every between-condition analysis therefore re-estimates the compared
  conditions on their shared genes first:
  - [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
    compares conserved and rewired models on the shared genes and
    returns them as `shared_genes`.
  - [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
    chooses the model on the shared genes, then fits the partition on
    all genes.
  - [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
    tests the shared pairs. Edges of genes measured in one condition
    only are reported as `"new"` or `"dropped"`, untested and outside
    the BH family.
  - [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
    appends the one-condition genes with that condition’s connectivity
    and no test.
  - [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
    adds `size_shared` and `n_measured_<layer>`.
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  and
  [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  gain a `measured` column: `"both"`, `"a_only"` or `"b_only"`.
- [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
  gains `nruns` (default `5L`) and `cores`. The explicit-model path now
  keeps the best of `nruns` fits; it used to run one.
- With rgraphtool’s weight-hyperprior fix, the conserved-vs-rewired call
  for weighted layers no longer depends on the units of the weights.
- Calibration (`tools/calibration/calib-differential-edges.R`, new
  `null_union` scenario): with 6 extra genes in each condition, 5.3% of
  null shared-gene edges have p \< 0.05.

### Calibrated DE, CILP, enrichment, preservation and posterior

- `differential_expression(method = "block_eb")`: the local false sign
  rate now includes the uncertainty of the block mean. With zero
  between-gene variance it used to collapse to ~0, putting about half of
  pure-noise genes at `eb_lfsr < 0.05`; that is now about 5%. A new
  `block_prior_mean_se` column reports the block mean’s standard error.
- [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md):
  - Collinear neighbours are dropped and the direct effect refitted
    exactly. The old ridge fallback understated the SE about 2-fold.
    `ridge` is now ignored.
  - Significant genes without neighbours are classed `"unconditioned"`,
    not `"driver"`.
- CILP:
  - Strata with fewer than 3 samples are an error instead of being
    zero-filled.
  - `direction` and
    [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
    use the new `coherence_shift` column
    (`estimate * sign(mean_product)`), so a negative correlation
    weakening towards zero counts as decoherent.
- [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md):
  - `padj` adjusts over every (module, gene set) pair, including zero
    overlaps, before `min_overlap` filtering; `padj_module` is the
    per-module adjustment.
  - It warns when gene IDs barely overlap the universe.
  - It is vectorised.
- [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md):
  - Gains a size-matched random gene-set null (`n_perm`) and the columns
    `z_gene_jaccard`, `z_test_edge_density`, `z_pve_test` and
    `z_summary`.
  - `tier` now follows WGCNA’s Z thresholds (\>= 10 strong, \>= 2
    moderate).
  - The best-match hypergeometric p-value is Bonferroni-corrected.
- [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
  aligns consensus labels, marginal columns and `second_block` to
  `network$blocks`.
- Shrinkage partial correlations now come from
  [`rgraphtool::shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.html),
  so `corpcor` is no longer used.
  - Results are identical to corpcor’s to about 1e-15.
  - `pcor_shrink` fits and the permutation nulls take the strongest
    pairs directly, without forming an N x N matrix.
- [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  defaults to `nruns = 5L`. With a single minimization per model, the
  conserved-vs-rewired call could flip between local optima.

### Scale

- `pcor_shrink` network fits, layered graphs and the permutation nulls
  no longer form N x N matrices. They use
  [`rgraphtool::shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.html)
  top-k and pair queries, and the top-k scan is threaded (`nthreads`, or
  [`rgraphtool::rgraphtool_set_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.html)).
- `fit_cilp(scope = "edges" / "within_blocks")` builds and regresses
  products in bounded row chunks, so memory no longer scales with pairs
  x samples.
- Vectorised:
  - neighbour lists in CV and DE
  - CV gene stability (closed form instead of O(N^2) peer lists)
  - [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
    per-block counts
  - CILP block pairs
  - [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
    counts

### Bug fixes

- `mdl_cov` fits above 4000 genes use rgraphtool’s sample-matrix
  backend. It now pins the per-gene mean at its known value 0, so
  results no longer depend on the residual basis. The dependence was
  small: about 0.002 nats on a 30-gene test.
- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  and
  [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
  gain `cluster`, for paired or repeated designs where several samples
  come from one donor.
  - Standard errors become cluster-robust (CR2, Bell and McCaffrey
    2002), with Satterthwaite degrees of freedom.
  - HC3 treats every sample as independent and is anti-conservative
    there. With 10 donors x 4 samples, 10.2% of null tests had p \<
    0.05, against 2.8% for CR2
    (`tools/calibration/calib-cilp-paired.R`).
- [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  grouped cells by `paste(sample, cell_type)`, so pairs such as
  (“a\_\_b”, “c”) and (“a”, “b\_\_c”) were merged. Groups are now built
  from the pair itself; colliding column names are made unique, with a
  warning.
- `method = "mdl_cov"` returned no edges on clear GMRF structure (two
  8-gene chains, even at M = 400). The greedy reconstruction could not
  pay the weight prior’s one-time entry cost for the first edge. With
  the `rgraphtool` fix it recovers 13 of 14 chain edges at M = 100 and
  all 14 at M = 400. `method = "auto"` picks `mdl_cov` when
  `df_resid >= 120`, so its results change there too.
- `plot_gene_network(engine = "base")` and
  `plot_rewiring(type = "hierarchy")` coloured edges in the wrong order
  (`rgraphtool` stores edges in canonical order). Colours are now read
  from graph edge properties.
- [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md):
  - The unweighted \\B = 1\\ null now honours `degree_prior`.
  - A network fitted with `weight_model = "unweighted"` is no longer
    silently re-weighted.
  - Numeric `weights` vectors are read in `network$edges` row order and
    aligned to the graph.
- Dynamics fits (`mdl_cov`, `shrink_cov`) store their couplings as a
  `"weight"` edge property and record `weight_attr`.
- [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  and the other DE functions:
  - A contrast given as a variable name is resolved through the design
    terms, so `"sample"` no longer matches `sample_typetumor`.
  - `c(var, num, den)` contrasts are averaged over the observed samples
    rather than evaluated at the first sample’s covariates. They now
    work with character covariates,
    [`scale()`](https://rdrr.io/r/base/scale.html) and
    [`poly()`](https://rdrr.io/r/stats/poly.html).
- [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md):
  - The enrichment p-value is now 1 for blocks with no hits.
  - It errors when no genes match.
  - It accepts `gensbm_block_de` input.
- [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
  uses the partition the CILP fit used, so module names and
  assortativity are correct with a `blocks =` override.
- [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md):
  - Clears stale `bs_samples`.
  - No longer overwrites a dynamics fit’s `entropy` with an SBM
    description length when `joint = FALSE`.
- [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  no longer errors on a block of constant genes.
- [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
  aligns trait rows to the eigengene samples and keeps trait names as
  given.
- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
  reports `mean_jaccard = NA` (sorted last) for blocks with no
  within-block edges, instead of 1 (fully conserved).
- [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md):
  - No longer errors when a gene has constant counts.
  - Reorders metadata whose row names are a permutation of the sample
    names, instead of relabelling it.

### Input validation

- `col_data` rows are aligned to `colnames(expr)` by name. Mismatched
  named rows are an error. Default or integer-like row names are assumed
  to be in sample order.
- Design variables with `NA` values now stop with a message naming them.
  This used to fail with “subscript out of bounds”.
- A named `assay` that is missing from a `SummarizedExperiment` is an
  error. It used to fall back to the first assay.
- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md),
  [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
  and the DE/CILP functions warn when the input looks like raw counts.
- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  and
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  reject genes with zero residual variance.
  [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md)
  always drops them.
- `prepare_expression(normalize = "log1p_cpm")` computes library sizes
  from all genes, before filtering.
- [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  sorts `by_cell_type` columns by sample ID.

### Infrastructure

- Requires `rgraphtool (>= 0.5.1)`, the first version with the layered
  planted-partition models, `shrinkage_covariance(center = FALSE)` and
  `shrink_pcor()`.
- `corpcor` is no longer in Suggests.

## gensbm 0.9.0

Milestones 7 & 8 plus per-block assortativity and a curated paired
TCGA-BRCA benchmark dataset:

- Added
  [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
  and
  [`plot_block_assortativity()`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
  (`"profile"`, `"mixing"`, `"scatter"`) decomposing global Newman
  assortativity and modularity across individual blocks, wired into
  [`plot.gensbm_network()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  and
  [`plot.gensbm_layered_network()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md).
- **Milestone 7 (Network- & block-informed differential expression,
  `R/de.R`)**:
  - [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
    separates Markov-blanket direct drivers from network-propagated
    secondary responders and network-masked signals.
  - [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
    supports hierarchical block empirical Bayes (`"block_eb"`), GMRF
    direct perturbations (`"gmrf_direct"`), and `"marginal"` models
    under arbitrary covariate designs.
  - [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
    tests whole SBM modules via eigengene LM and exact
    rotation-invariant shrinkage Hotelling \\T^2\\ (`"coherent"` vs.
    `"discordant"`) with Benjamini-Bogomolov hierarchical gene FDR.
  - [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
    adapts external `DESeq2`, `edgeR`, and `limma` tables onto SBM
    modules, and
    [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
    renders `"direct_vs_marginal"`, `"volcano"`, `"blocks"`, and
    `"hierarchy"` views.
- **Milestone 8 (Block-structured CILP shifted co-expression,
  `R/cilp.R`)**:
  - [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md),
    [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
    [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md),
    and
    [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
    implement Lea et al. (2019, *eLife* 8:e40538) CILP with strata-aware
    rank-INT guardrails, vectorized `HC3` robust inference, SBM
    block/block-pair/edge scopes, hierarchical FDR, and regulatory
    decoherence diagnostics.
- Added `tcga_brca_example` (`150` genes × `200` paired Tumor/Normal
  TCGA-BRCA samples) and two new vignettes (*Network- & Block-Informed
  Differential Expression* and *Block-Structured CILP Detection of
  Shifted Co-Expression*).

## gensbm 0.7.0

Milestone 6 release adding public expression dataset downloading/caching
and MCMC/annealing/multi-start SBM polishing:

- Added curated public RNA-seq dataset pipeline
  ([`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md),
  [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md),
  [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md),
  [`build_expression_cache()`](https://diogro.github.io/gensbm/reference/build_expression_cache.md),
  [`list_cached_expression()`](https://diogro.github.io/gensbm/reference/list_cached_expression.md),
  and
  [`load_cached_expression()`](https://diogro.github.io/gensbm/reference/load_cached_expression.md))
  supporting `recount3` (GTEx v8, TCGA, SRA) and `ExpressionAtlas`, with
  control-sample filtering, technical replicate summing, CPM/MT
  screening, curated covariate selection, DESeq2 VST, rPCA/MAD outlier
  removal, exact QR projection, and Ensembl-to-symbol annotation.
- Added
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
  and
  [`plot_polish_history()`](https://diogro.github.io/gensbm/reference/plot_polish_history.md)
  wrapping
  [`rgraphtool::mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
  [`rgraphtool::mcmc_anneal()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
  [`rgraphtool::mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
  and multi-start restarts (plus optional greedy quench and joint
  dynamics refinement) across single-condition and layered SBM fits, and
  integrated `polish` directly into
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  and
  [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md).
- Extended `.extract_expr_input()` to accept `"gensbm_dataset"` cached
  objects directly across network fitting, preprocessing, and
  cross-validation.

## gensbm 0.6.0

Milestone 5 release completing downstream biological enrichment,
cross-cohort module preservation, preprocessing QC, single-cell
pseudobulk aggregation, Cytoscape interoperability, example data, and
vignettes:

- Added
  [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
  and
  [`plot_enrichment()`](https://diogro.github.io/gensbm/reference/plot_enrichment.md)
  providing exact hypergeometric over-representation testing using the
  exact filtered network universe (supporting both named pathway lists
  and `TERM2GENE` data frames).
- Added
  [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
  quantifying cross-cohort replication via partition similarity
  (NMI/ARI/VI), gene-overlap significance, edge Jaccard, weight
  correlation, test-cohort eigengene variance explained, and held-out
  node-wise ridge \\R^2\\ preservation.
- Added
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  (low-expression screening, optional `log1p_cpm`/`log2p1`/`vst`
  normalization, and nuisance-vs-signal design collinearity checks) and
  [`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)
  (robust PCA + sample connectivity MAD outlier flagging).
- Added
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  supporting sparse `Matrix`, `DGEList`, and
  `SummarizedExperiment`/`SingleCellExperiment` count matrices with
  cell-type stratification (`by_cell_type`) for layered differential
  co-expression.
- Added
  [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md)
  (`"genes"`, `"edges"`, `"modules"`) and
  [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)
  (`"tsv"` and valid XML `"graphml"`).
- Added bundled `example_expression` dataset and three vignettes:
  *Replacing WGCNA with gensbm*, *Automatic Model Selection,
  Cross-Validation & Posterior Uncertainty*, and *Differential
  Co-Expression Across Conditions with Layered SBMs*.

## gensbm 0.5.0

Milestone 4 release adding the `rgraphtool` + `ggplot2` visualization
suite and unified S3
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods:

- Added
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  wrapping
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html)
  for radial edge-bundled co-expression hierarchies across nested,
  flat/PP, `mdl_cov`/`shrink_cov`, and layered SBM fits, with signed
  partial-correlation edge coloring, continuous/categorical vertex
  attributes, and hub labeling.
- Added
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  rendering contracted \\B \times B\\ module meso-graphs
  (`engine = "ggplot"` and `"base"`) via
  [`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html)
  so large gene networks remain readable.
- Added
  [`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
  rendering focused modules or top hub subnetworks with group-attracted
  SFDP layouts, intramodular connectivity (`k_in`) node sizing, and hub
  highlighting (`ggplot_graph()` / `plot_graph()`).
- Added
  [`plot_module_marginals()`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  wrapping
  [`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html)
  to visualize per-gene posterior module uncertainty pie charts and
  bridge genes.
- Added
  [`explore_network()`](https://diogro.github.io/gensbm/reference/explore_network.md)
  wrapping
  [`rgraphtool::interactive_bfs()`](https://diogro.github.io/rgraphtool/reference/interactive_bfs.html)
  for self-contained HTML5 Canvas neighborhood exploration and static
  snapshots.
- Added
  [`plot_bipartite_modules()`](https://diogro.github.io/gensbm/reference/plot_bipartite_modules.md)
  wrapping
  [`rgraphtool::plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.html)
  for gene-set / pathway bipartite block structure.
- Added `ggplot2` statistical and differential co-expression panels:
  [`plot_module_traits()`](https://diogro.github.io/gensbm/reference/plot_module_traits.md),
  [`plot_model_comparison()`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md),
  [`plot_cv()`](https://diogro.github.io/gensbm/reference/plot_cv.md),
  and
  [`plot_rewiring()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)
  (`"modules"`, `"hubs"`, `"edges"`, `"hierarchy"`).
- Added unified S3
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  `gensbm_network`, `gensbm_layered_network`, `gensbm_posterior`,
  `gensbm_cv`, `gensbm_eigengene_traits`, `gensbm_model_comparison`, and
  `gensbm_condition_comparison`.

## gensbm 0.4.0

Milestone 3 release adding leakage-free cross-validation and Bayesian
posterior module uncertainty quantification:

- Added
  [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
  performing sample-split K-fold cross-validation with training-only
  nuisance projection and scaling, computing held-out node-wise ridge
  \\R^2\\, Gaussian pseudo-log-likelihood, cross-fold partition
  stability (NMI, ARI, VI), per-gene co-clustering stability, and
  automated tuning of `density` or `xl1`.
- Added
  [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
  sampling or reusing MCMC posterior block partitions across
  `gensbm_network` and `gensbm_layered_network` objects, clustering
  competing posterior modes (`mode_cluster_state()`), and quantifying
  per-gene marginal probabilities, Shannon entropy, and `"core"`
  vs. `"bridge"` classifications.

## gensbm 0.3.0

Milestone 2 release adding differential co-expression inference and
rewiring attribution via multilayer stochastic block models:

- Added
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  harmonizing shared genes, projecting per-condition nuisance
  covariates, and constructing aligned multilayer weighted graphs from
  `SummarizedExperiment`, `DGEList`, or matrix inputs (either a named
  list or a single object split by `condition`).
- Added
  [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  wrapping
  [`rgraphtool::compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.html)
  to quantify global Bayesian evidence (`log_bf_rewired_vs_conserved`,
  `posterior_rewired`, `is_rewired`) for conserved
  vs. condition-specific co-expression across general and assortative
  layered models.
- Added
  [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
  fitting joint conserved or rewired layered SBMs and computing
  per-layer module eigengenes.
- Added localized rewiring diagnostics:
  [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md),
  [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md),
  and
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  (two-sample Fisher-\\z\\ differential partial-correlation testing with
  BH FDR).

## gensbm 0.2.0

Milestone 1 release adding two-stage automatic model selection and
within-condition Bayesian model comparison:

- Added
  [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
  comparing `"sbm_nested"`, `"sbm_flat"`, `"pp"`, `"pp_uniform"`, and
  the `B = 1` `"null"` model via MAP description length or marginal
  likelihood (`method = "posterior"`), reporting `is_modular` and
  `log_bf_vs_null`.
- Added
  [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md)
  wrapping
  [`rgraphtool::compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.html)
  on `gensbm_network` objects.
- Upgraded
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  with Stage 1 0-edge collapse guardrails (`fallback = TRUE`), semantic
  `blocks = c("auto", "general", "modular")` + `nested = TRUE` community
  structure control across all inference methods, and clearer covariance
  method names (`"mdl_cov"` and `"shrink_cov"` replacing `"mdl_gram"`
  and `"shrink_gram"`).

## gensbm 0.1.0

Initial release splitting transcriptomics-specific co-expression
workflows out of `rgraphtool` into a dedicated companion package.

- Transferred
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md),
  [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md),
  and
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  from `rgraphtool`.
- Added transparent Bioconductor container extraction
  (`SummarizedExperiment` / `DESeqTransform` and `DGEList`) across
  preprocessing, network fitting, and eigengene helpers without hard
  Bioconductor dependencies.
- Added regime-aware
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  and
  [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
  dispatching between `"pcor_shrink"` (`df_resid < 80`), `"shrink_cov"`
  (`80 <= df_resid < 120`), and `"mdl_cov"` (`df_resid >= 120`).
- Added
  [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
  and
  [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
  downstream module diagnostics.
