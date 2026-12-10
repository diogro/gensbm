# gensbm Package Roadmap

## Vision & Architecture

`gensbm` (*Gene Expression Networks with Stochastic Block Models*) is a
principled, Bayesian minimum-description-length (MDL) replacement for
WGCNA built on [`rgraphtool`](https://github.com/diogro/rgraphtool).

- **`rgraphtool`** provides the domain-agnostic C++23 graph, SBM
  (`nested`, `flat`, `weighted`, `layered`, `planted-partition`), MCMC,
  Bayesian model selection, Gaussian graphical model (`PseudoNormal`
  Gram/QuantHist), and visualization primitives.
- **`gensbm`** provides the transcriptomics-specific layer: Bioconductor
  container adapters (`SummarizedExperiment`, `DGEList`),
  nuisance-covariate QR projection, regime-aware network inference,
  within-condition and multi-condition model selection,
  cross-validation, posterior module uncertainty, rich
  network/statistical visualizations, and downstream biological
  diagnostics — while keeping `rgraphtool` dependency-clean and avoiding
  hard Bioconductor runtime dependencies.

------------------------------------------------------------------------

## Current state (2026-11-30)

Read this first when returning to the project. The milestones below are
the history and the longer plan.

**Released:** `gensbm` 0.13.0 (tag `v0.13.0`) on `rgraphtool` 0.7.0 (tag
`v0.7.0`). Both pass `R CMD check --no-manual` with `Status: OK`, and
both sites are rebuilt. This is the version meant for collaborators.

**What the last work was about.** Functional modules
([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md),
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md))
differed between seeds on 1000-gene TCGA cohorts. The cause was the
sampler, not the run length:

- Chains of the old sampler sat at log posteriors hundreds of nats apart
  and kept climbing. Agreement between chains was flat from 500 to 8000
  sweeps. A merge was proposed only with a module outside any program
  (fewer than 1 module in 70 once programs form), and a split always
  left the program.
- `rgraphtool` 0.7.0 adds a split whose new part may join any program, a
  merge across programs, a reshuffle of the genes of two modules, and a
  second anchor gene drawn among the first one’s most correlated genes.
  It matches the enumerated posterior and adds a log-probability trace.
- `gensbm` 0.13.0 reports the consensus pooled over all chains (before:
  the chain agreeing most with the others), scores robustness against
  every chain, and adds `chain_diagnostics` and a line on the chains in
  the printed fit.

**Numbers to remember** (BRCA, KIRC, LUAD; paired tumour and normal;
1000 most variable genes; 8 chains at the default 1000 sweeps unless
said):

|                                                | BRCA     | KIRC     | LUAD     |
|------------------------------------------------|----------|----------|----------|
| Log posterior gain over the old sampler (nats) | 5300     | 2900     | 1300     |
| Modules of 5 or more genes                     | 82       | 71       | 74       |
| Genes in them                                  | 84%      | 82%      | 80%      |
| Genes in robust modules                        | 44%      | 36%      | 42%      |
| Two seeds, all modules (ARI)                   | 0.89     | 0.83     | 0.75     |
| Two seeds, robust modules (ARI)                | 1.00     | 0.99     | 0.98     |
| Two seeds, all modules, 3000 sweeps (ARI)      | 0.87     | 0.88     | 0.88     |
| SD of log posterior between chains / within    | 318 / 74 | 230 / 59 | 280 / 82 |

Earlier versions gave 40 to 55 larger modules holding about 93% of
genes, and two fits agreed at about 0.66 to 0.875. A default fit takes
about 10 minutes (5 to 7 before).

**What is not solved.**

- Chains do not mix. They settle near different partitions and their log
  posteriors differ by several times one chain’s spread. At 1000 sweeps
  they are still climbing in all three cohorts; at 3000 sweeps the
  chains of LUAD level off (53 between, 42 within), those of BRCA and
  KIRC do not. The pooled consensus is a reproducible summary of the
  chains, not an average over the posterior.
- Programs are rarely robust (0 or 1 per cohort).
- The default stays at 1000 sweeps (decided 2026-11-30): 3000 sweeps
  raises agreement over all modules to 0.87-0.88, leaves robust modules
  unchanged and triples the time.

**Tried, and no help for mixing.** Do not repeat without a new idea.

- Longer runs of the old sampler (flat from 500 to 8000 sweeps).
- A deeper hierarchy: with six levels, levels 5 and 6 stay empty, level
  4 holds under one group, and modules and programs do not change.
- Replicas on fewer coordinates with exchanges (built, exact on small
  problems, removed before release): no exchange accepted at 1000 genes,
  even between replicas one coordinate apart. A state fitted with a
  coordinate predicts it better than one fitted without it by tens of
  nats. An ordinary temperature ladder would need about 50 replicas per
  chain, and the partially collapsed sampler cannot run one exactly.
- The count prior on active sets (kept in `rgraphtool`, not exposed
  here): no effect on split-half agreement over ten splits.

**Next steps, in suggested order.**

1.  Report posterior modes: cluster the pooled nested partitions with
    [`rgraphtool::mode_cluster_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.html)
    in a `block_factor_modes()`, and give in `gensbm` the modules of the
    leading mode, a table of modes and each module’s robustness across
    modes, with [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
    and
    [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md)
    methods. Mode weights mean something only where chains mix (so far,
    LUAD at 3000 sweeps).
2.  Remeasure agreement between two halves of the donors with the new
    sampler (it was 0.2 to 0.6 with the old one).
3.  Check the finer modules against an outside criterion (enrichment per
    module, old against new).
4.  Noise genes mixed with structured genes join modules with loadings
    near zero under both samplers, because a singleton costs more than a
    weak member. On data that are all noise they stay unassigned. Decide
    whether to report such genes as unassigned (for example by loading).
5.  With `positive = TRUE` and two exactly mirrored gene sets, one side
    can split into two modules (2 of 10 simulated data sets): each
    side’s driver is almost its program’s driver. Free signs are not
    affected.
6.  More sampler work only with a new idea: restricted Gibbs scans
    before the accept step (planned, not built), or a move that frees
    modules of two genes inside a program, whose genes single-gene moves
    must skip (40 to 70 genes per sweep).

**Where things are.**

- Sampler: `rgraphtool/src/block_factor.cpp` (`State::split_merge`,
  `log_joint`), tests in
  `rgraphtool/tests/testthat/test-block-factor.R`.
- Reporting: `.functional_modules_from_residuals()` and
  `.chain_diagnostics()` in `R/functional.R`.
- Experiments: `tools/prototypes/functional-convergence.R` runs the
  chains on one paired TCGA cohort and saves every level’s labels and
  the log-probability trace; `functional-convergence-summary.R` gives
  the agreement tables. They were assembled from the scripts of the runs
  above and have not been rerun in this form.
- The heading of Milestone 12 below still says `v0.13.0`. That number
  went to this release; the joint model has no version yet.

------------------------------------------------------------------------

## Current Foundation (`v0.1.0` — Done)

**Bioconductor-ready container adapters** (`R/containers.R`):
transparent extraction of matrices and `colData` from
`SummarizedExperiment` / `DESeqTransform` and `DGEList` via
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html).

**Exact QR fixed-effects projection & gene filtering**
(`R/preprocess.R`):
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
(\\Z = Y Q\\, \\Q^\top X = 0\\, \\Q^\top Q = I\_{M-r}\\) and
[`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md)
(residual variance + nested ANOVA \\F\\-test with BH FDR).

**Regime-aware network fitting** (`R/network.R`):
[`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
and
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
dispatching across `"pcor_shrink"` (\\df\_{\text{resid}} \< 80\\),
`"shrink_cov"` (\\80 \le df\_{\text{resid}} \< 120\\), and `"mdl_cov"`
(\\df\_{\text{resid}} \ge 120\\), with
`blocks = c("auto", "general", "modular")` and `nested = TRUE`.

**Module summaries** (`R/modules.R`):
[`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md),
[`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md),
and
[`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md).

------------------------------------------------------------------------

## Milestone 1 (`v0.2.0`) — Automatic Model Selection & Model Comparison

Replace ad-hoc parameter choices (soft-thresholding \\\beta\\,
`cutHeight`) with exact Bayesian / MDL model selection and explicit null
calibration:

**Two-stage automatic selection in
`fit_expression_network(..., method = "auto", blocks = "auto")`**:

- *Stage 1 (Graph estimator + collapse guardrail)*: combine the
  `df_resid` regime prior (`pcor_shrink` / `shrink_cov` / `mdl_cov`)
  with an automatic collapse guardrail — if `mdl_cov` or `shrink_cov`
  collapses to `0` edges in transitional sample sizes
  (\\df\_{\text{resid}} \approx 60\text{--}150\\), automatically fall
  back to `shrink_cov` or `pcor_shrink` with an informative diagnostic
  message.
- *Stage 2 (Community class + null check)*: compare general SBMs
  (`sbm_nested`, `sbm_flat`), assortative modules (`pp`, `pp_uniform`),
  and the \\B = 1\\ null model by description length / Bayesian evidence
  via `blocks = c("auto", "general", "modular")` and `nested = TRUE`,
  explicitly reporting when data lack modular structure beyond noise
  (preventing WGCNA’s false-module artifact).

**[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
&
[`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md)**:

- Wrap
  [`rgraphtool::compare_assortative_models()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.html)
  and
  [`rgraphtool::compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.html)
  alongside the exact \\B = 1\\ null model.
- Return a tidy S3 comparison table (\\\Delta\Sigma\\,
  \\\log\text{BF}\\, posterior model weights, `is_modular`,
  `log_bf_vs_null`) testing:
  1.  Modularity (\\B \> 1\\) vs. \\B = 1\\ homogeneous null;
  2.  Purely assortative (planted partition) vs. hierarchical /
      core–periphery (`nested_sbm` / `sbm`);
  3.  Whether partial-correlation weights carry information beyond
      topology.

------------------------------------------------------------------------

## Milestone 2 (`v0.3.0`) — Differential Co-Expression via Layered Networks

Use `rgraphtool`’s combined `LayeredWeightedBlockState` and layered PP
engines to infer shared gene modules and test statistically for
condition/tissue rewiring:

**Multilayer graph construction & joint fitting
([`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md),
[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md))**:

- Accept either a single expression object (`matrix` /
  `SummarizedExperiment` / `DGEList`) + a `condition` factor (projecting
  out nuisance covariates cleanly within each condition) or a named list
  of expression cohorts / tissues / treatments.
- Harmonize shared genes, estimate per-layer networks (`pcor_shrink`,
  `shrink_cov`, or `mdl_cov`), and build an aligned multilayer weighted
  graph (`layer` + `z_pcor` edge properties).
- Fit joint general layered weighted SBMs (`blocks = "general"`,
  `minimize_nested_layered_blockmodel_dl()` /
  `minimize_layered_blockmodel_dl()`), assortative layered weighted PP
  (`blocks = "modular"`,
  `minimize_pp_blockmodel_dl(..., layers = ..., weights = ...)`), or
  automatically compare both (`blocks = "auto"`).

**Global Bayesian rewiring test
([`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md))**:

- Wrap
  [`rgraphtool::compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.html)
  across `edge_covariates`, `independent_layers`, `pp_edge_covariates`,
  and `pp_independent_layers` (both fast MAP and full Bayesian
  `method = "posterior"` evidence).
- Quantify global support (\\\log\text{BF}\\, posterior weights) for
  conserved co-expression vs. condition-specific rewiring.

**Localized rewiring attribution**:

- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md):
  per-module cross-condition edge Jaccard, shared-edge weight
  correlation, density shift, and internal edge fraction.
- [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md):
  per-gene \\\Delta k\_{\text{in}}\\, \\\Delta k\_{\text{total}}\\, and
  degree shifts across conditions.
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md):
  classify edges as conserved, gained, lost, rewired, or sign-flipped,
  with Fisher-\\z\\ differential correlation \\p\\-values and BH FDR
  (`padj`).

------------------------------------------------------------------------

## Milestone 3 (`v0.4.0`) — Cross-Validation & Posterior Module Uncertainty

Operationalize out-of-sample predictive validation and full Bayesian
partition uncertainty quantification:

**Sample-split cross-validation
(`cv_expression_network(expr, ..., k = 5L)`)**:

- Compute held-out GMRF log-likelihood and **held-out node-wise ridge
  \\R^2\\** across folds without train-test nuisance or scaling leakage.
- Support automated CV tuning of `density` (for `pcor_shrink`) and `xl1`
  (for `shrink_cov` / `mdl_cov`), eliminating remaining arbitrary tuning
  knobs.
- Report cross-fold partition stability (pairwise NMI, ARI, VI) and
  per-gene co-clustering stability.

**Posterior module sampling & multimodality
(`sample_module_posterior(net, nsamples = 100L, ...)`)**:

- Wrap
  [`rgraphtool::sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
  `mode_cluster_state()`, `mode_marginals()`, and `mode_consensus()`
  (plus `bs_samples` from `reconstruct_dynamics(nsamples > 0)`).
- Compute **per-gene posterior membership certainty** (distinguishing
  core module genes from bridge/pleiotropic genes) and flag competing
  posterior modes.

------------------------------------------------------------------------

## Milestone 4 (`v0.5.0`) — Visualization Suite (`rgraphtool` + `ggplot2`)

Pair `rgraphtool`’s native C++/R graph renderers and interactive HTML5
Canvas explorers with clean `ggplot2` statistical panels via a unified
`plot(net, ...)` S3 interface:

**Radial hierarchical edge-bundled SBM (`plot(net, type = "hierarchy")`
/
[`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md))**:

- Wrap
  [`rgraphtool::plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.html)
  (supporting both `pcor_shrink` nested states and
  `mdl_cov`/`shrink_cov` `bs` hierarchies).
- Color edges by sign of partial correlation (positive vs. negative
  co-expression), color vertices by module, \\\log_2\text{FC}\\, or
  trait correlation via
  [`rgraphtool::map_colors()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.html),
  and label top hub genes or enriched pathways around the perimeter.

**Contracted module meso-graph (`plot(net, type = "blocks")` /
[`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md))**:

- Render the coarse-grained \\B \times B\\ block graph using
  [`rgraphtool::sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.html) +
  `ggplot_graph()` (node size \\\propto\\ module size, fill = trait
  correlation or assortativity, edge width \\\propto e\_{rs}\\) so
  networks with \\N = 10{,}000+\\ genes remain readable.

**Group-attracted gene network (`plot(net, type = "network")` /
[`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md))**:

- Render whole subnetworks or focused modules using
  `rgraphtool::sfdp_layout(groups = blocks)` + `ggplot_graph()` /
  `plot_graph()`, with `prop_to_size(k_in)` node sizing, `vertex_halo`
  on hubs/DE genes, and `save_graph_plot()` vector/raster export.

**Posterior certainty pie-chart network
([`plot_module_marginals()`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md))**:

- Wrap
  [`rgraphtool::plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.html)
  to draw each gene as a pie chart of posterior module probabilities,
  highlighting core vs. bridge genes.

**Interactive HTML5 gene neighborhood explorer
([`explore_network()`](https://diogro.github.io/gensbm/reference/explore_network.md))**:

- Wrap `rgraphtool::interactive_bfs(..., mode = "html")` to emit a
  self-contained HTML5 Canvas explorer where users click or hover any
  gene to inspect its 1–3 hop co-expression neighborhood and module
  membership.

**Statistical & differential co-expression panels**:

- `plot_module_traits(assoc)`: eigengene–trait correlation heatmap with
  BH significance stars and module sizes.
- `plot_model_comparison(cmp)`: posterior model weights and
  \\\log\text{BF}\\ comparison chart.
- `plot_cv(cv_res)`: held-out ridge \\R^2\\ / NLL and cross-fold NMI
  stability curves across `density` / `xl1`.
- `plot_rewiring(cond_res)`: condition-by-condition block affinity
  shifts, rewired-edge highlights on radial hierarchies, and
  differential hub scatter plots.
- `plot_bipartite()` integration for gene \\\times\\ pathway / TF
  \\\times\\ target block structure.

------------------------------------------------------------------------

## Milestone 5 (`v0.6.0` / `v1.0.0`) — Enrichment, Preservation, Single-Cell & Interop

**Zero-dependency module enrichment
(`enrich_modules(net, gene_sets)`)**: exact hypergeometric
over-representation test per module automatically using the exact
filtered gene set as background universe, plus optional
`clusterProfiler` / `org.*.eg.db` bridge.

**Module preservation & cross-cohort replication
(`module_preservation(net_ref, expr_test)`)**: principled counterpart to
WGCNA’s `modulePreservation()` combining edge Jaccard, hypergeometric
overlap, partition NMI/ARI, weight correlation, and out-of-sample
predictive preservation.

**Preprocessing & QC guardrails
([`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md),
[`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md))**:
low-expression screening, optional VST / log-CPM wrapper (`DESeq2` /
`edgeR` via `Suggests`), robust-PCA sample outlier flagging, and
nuisance-vs-signal design-matrix collinearity checks.

**Single-cell & pseudobulk support
([`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md))**:
donor \\\times\\ cell-type aggregation for `SingleCellExperiment` and
sparse count matrices with minimum-cell filters, feeding cleanly into
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
and
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
(including `nonparanormal` copula and future `rgraphtool` count-native
models).

**Tidy & Cytoscape interoperability
([`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md),
[`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md))**:
tidy gene-level summary tables and GraphML / TSV node+edge exports.

**Bundled dataset & vignettes**: lightweight offline
`example_expression` dataset plus vignettes: 1. *Replacing WGCNA with
`gensbm`* 2. *Automatic Model Selection, Cross-Validation & Posterior
Uncertainty* 3. *Differential Co-Expression Across Conditions with
Layered SBMs*

------------------------------------------------------------------------

## Milestone 6 (`v0.7.0`) — Public Dataset Cache & SBM Polishing

**Public RNA-seq dataset download, curation & cache pipeline
(`R/datasets-cache.R`)**:
[`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)
(58 curated GTEx v8, TCGA, SRA, and Expression Atlas cohorts),
[`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md),
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md),
[`build_expression_cache()`](https://diogro.github.io/gensbm/reference/build_expression_cache.md),
[`list_cached_expression()`](https://diogro.github.io/gensbm/reference/list_cached_expression.md),
and
[`load_cached_expression()`](https://diogro.github.io/gensbm/reference/load_cached_expression.md)
with control filtering, replicate collapsing, CPM/MT screening,
study-specific covariate curation, VST normalization, rPCA/MAD outlier
removal, and exact QR projection.

**SBM partition polishing & simulated annealing (`R/polish.R`)**:
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
supporting `"equilibrate"`, `"anneal"`, `"mcmc"`, and multi-start
`"restarts"` (with greedy quench and optional coupled `joint = TRUE`
dynamics refinement),
[`plot_polish_history()`](https://diogro.github.io/gensbm/reference/plot_polish_history.md),
and integrated `polish` arguments in
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
and
[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md).

**Per-block assortativity & mixing diagnostics (`R/assortativity.R`)**:
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
(exact per-block Newman assortativity, modularity contribution, internal
stub fraction / conductance, observed-to-expected affinity ratio,
configuration-model \\z\\-scores & BH FDR, structural role
classification, and \\B \times B\\ mixing/affinity matrices) and
[`plot_block_assortativity()`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
(`"profile"`, `"mixing"`, `"scatter"` views) wired into
[`plot.gensbm_network()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
and
[`plot.gensbm_layered_network()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md).

------------------------------------------------------------------------

## Milestone 7 (`v0.8.0`) — Network- & Block-Informed Differential Expression

Move beyond gene-by-gene univariate DE by conditioning expression
changes on the inferred co-expression network and sharing statistical
strength across SBM modules:

**Direct vs. propagated differential expression
([`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md),
`differential_expression(..., method = "gmrf_direct")`)**:

- Use the inferred GMRF precision matrix \\\Theta\\ / Markov blanket
  neighborhoods to decompose marginal mean shifts \\\Delta\mu\\ across
  conditions into **direct/canonical perturbations** (\\\Delta\eta =
  \Theta \Delta\mu\\, conditioning each gene on its graph neighbors)
  vs. **network-propagated secondary shifts**, distinguishing upstream
  drivers from downstream responders.

**Block-hierarchical empirical Bayes DE
(`differential_expression(..., method = "block_eb")`)**:

- Borrow strength within inferred SBM blocks and across co-expressed
  neighborhoods via hierarchical block-level priors (\\\beta_i \sim
  \mathcal{N}(\mu\_{b_i}, \tau\_{b_i}^2)\\) and graph-Laplacian /
  precision-guided variance moderation, yielding moderated
  \\t\\-statistics, shrunk \\\log_2\text{FC}\\, and posterior inclusion
  probabilities while respecting full covariate designs
  (`~ condition + batch`).

**Multivariate & hierarchical block-level DE
([`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md))**:

- Covariance-aware multivariate block tests (shrinkage-regularized
  Hotelling \\T^2\\ / GLS per block, avoiding naive independence
  assumptions) paired with eigengene / multi-PC linear models to
  separate **coherent directional module shifts** from **discordant
  internal rewiring or variance shifts**.
- Multi-resolution testing across nested SBM hierarchy levels
  (`level = 0, 1, ...`) with hierarchy-aware / stage-wise selective FDR
  control (block screening followed by within-block gene attribution).

**External DE interoperability & visualization
([`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md),
[`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md))**:

- Optional zero-dependency adapters for pre-computed `DESeq2`, `edgeR`,
  and `limma` result tables (`log2FoldChange`, `stat`, `pvalue`,
  `padj`).
- [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  supporting `"direct_vs_marginal"` driver plots, block-stratified
  volcano/ridge panels, and direct node overlays on
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  and
  [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md).

------------------------------------------------------------------------

## Milestone 8 (`v0.9.0`) — Block-Structured CILP Shifted Co-Expression & Regulatory Decoherence

Detect sample-level shifts in gene-pair coordination driven by
categorical conditions, environmental gradients, or genetic variation
using the **CILP** (*Correlation by Individual Level Product*) framework
([Lea et al. 2019, *eLife*
8:e40538](https://doi.org/10.7554/eLife.40538)), accelerated and
structured by `gensbm`’s SBM blocks and GMRF graph:

**Individual-level co-expression products
([`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md))**:

- Implement **CILP** (Lea et al. 2019): compute per-sample pairwise
  products \\p\_{ij,k} = z\_{ik} z\_{jk}\\ on nuisance-projected,
  standardized / rank-inverse-normal (`rank_int` / `nonparanormal`)
  expression matrices, along with optional Markov-blanket
  partial-product variants (\\\tilde{p}\_{ij,k}\\).
- Include strata-aware centering/scaling guardrails so marginal mean or
  variance differences between conditions are not confounded with
  correlation shifts.

**Block-structured CILP regression
([`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md))**:

- Model individual-level products under arbitrary sample-level designs
  (`~ condition + age + batch`, continuous environmental stressors,
  dosage / pseudotime, or genotype `corQTL` scans) using fast vectorized
  QR/OLS with heteroscedasticity-robust (`HC3`) or permutation standard
  errors (and optional mixed-effects support via `Suggests: lme4` /
  `Matrix`).
- Exploit SBM block structure and GMRF topology via four analysis scopes
  (`scope = c("blocks", "block_pairs", "edges", "within_blocks")`):
  - **Block-level coherence scores** (\\\bar{p}\_{rr,k}\\): test
    individual-level intra-module coherence directly against condition
    or continuous predictors.
  - **Block-pair coupling scores** (\\\bar{p}\_{rs,k}\\): detect
    condition- or predictor-driven shifts in inter-module cross-talk
    across the \\B \times B\\ block matrix.
  - **Edge- & within-block pair testing with hierarchical FDR**: use SBM
    blocks and GMRF edges to prune the \\\binom{N}{2}\\ search space and
    apply two-stage block-then-pair FDR control.

**Regulatory decoherence attribution
([`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md))**:

- Quantify global and per-block **regulatory decoherence** (systematic
  weakening of coordinated co-expression, negative \\\beta\\) vs.
  **hyper-coherence** (gain of coordination, positive \\\beta\\),
  summarize edge-direction concordance per block, and cross-reference
  decoherence with
  [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md),
  hub centrality
  ([`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)),
  and posterior bridge genes
  ([`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)).

**CILP visualization suite
([`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md))**:

- Per-block decoherence lollipop/forest profile (`type = "blocks"`), \\B
  \times B\\ block-pair shifted-coexpression heatmap
  (`type = "matrix"`), individual-level module coherence trajectories
  against continuous predictors (`type = "trajectory"`), and decoherent
  edge/module overlays on
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  (`type = "hierarchy"`).

------------------------------------------------------------------------

## Milestone 9 (`v0.10.0`) — Correctness, Calibration & Scale Hardening

A five-way code review (2026-11-27) found the package passes
`R CMD check` cleanly, but has silent statistical bugs that the current
tests cannot catch. This milestone fixes them in dependency order:
contained bugs first, then a shared input-validation layer, then a
single consistent residual representation (which changes numerical
outputs), then null calibration, then scale and structure.

### Phase 0 — Contained bug fixes (each with a regression test)

Edge-ordering (pitfall \#1): base-engine
[`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
edge colours; `plot_rewiring(type = "hierarchy")` overlay colours;
numeric `weights` vectors in
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md).

[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md):
unweighted \\B = 1\\ null ignores `degree_prior`; an unweighted fit is
silently re-weighted with `abs_z_pcor`.

Contrast resolution in `R/de.R` (pitfall \#5): prefix matching over all
`col_data` columns (`"sample"` → `sample_typetumor`).

[`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md):
`phyper(max(0, n - 1))` gives p \< 1 for blocks with no hits; silent
zero matches on default rownames.

[`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md):
`blocks =` override mislabels modules.

[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
leaves stale `bs_samples`; `joint = FALSE` on a dynamics fit overwrites
`entropy` with a different DL.

Constant-gene crashes:
[`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
(`if (NA < 0)`),
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
(row mismatch).

[`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
mangles trait names (`check.names`) and never aligns trait rows to
samples.

[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
scores blocks with no edges in either layer as `mean_jaccard = 1`.

Infra: require `rgraphtool (>= 0.5.1)` (the version with layered PP
models); fix the documented test command; remove machine-specific paths
from `DEVELOPMENT.md`; README export to
[`tempdir()`](https://rdrr.io/r/base/tempfile.html).

Pin `Remotes: diogro/rgraphtool@v0.5.1`.

### Phase 1 — One input-validation layer (`R/containers.R`)

NA covariates in `col_data` stop with a message naming the columns
(currently “subscript out of bounds”).

Align `col_data` / metadata / trait rows to sample names everywhere
(containers,
[`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md),
dataset cache).

A missing named `assay` is an error, not a fallback to assay 1.

Warn on count-like input reaching Gaussian models (DGEList, SE
`counts`).

Drop / reject zero-variance genes before `shrink_cov`.

[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md):
library sizes from all genes; align `by_cell_type` columns by donor.

[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md):
`paste(sample, cell_type, sep = "__")` group keys could collide; groups
now use the pair itself.

### Phase 2 — One consistent residual representation (changes outputs)

Apply `nonparanormal` before projection and scale rows after projection
without re-centring, so results are invariant to the QR basis.
`pcor_shrink` / `shrink_cov` use sample-space residuals
(`rgraphtool::shrinkage_covariance(center = FALSE)`); `mdl_cov` uses the
Gram backend with a known zero mean for \\N \le 4000\\.

`mdl_cov` with \\N \> 4000\\ uses the sample-matrix backend, whose
per-gene mean term depended on the basis: the mean is now pinned at 0
(`theta_range`), so the fit sees the residuals only through their Gram
matrix (the dependence was ~0.002 nats in a 30-gene test).

`df_resid = M - 1` when no design (single and layered paths).

Module eigengenes on sample-space residuals by default.

Layered `top_n` ranks genes by pre-transform residual variance.

CV: map test folds through training marginals; stratify folds by design
factors.

### Phase 3 — Null calibration

Null-simulation harness (`tools/calibration/`); first script covers
[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
(null with equal and 25-vs-250 groups, sign-flip power).

[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md):
common shrinkage intensity across layers; permutation null that replays
each layer’s edge selection (selection bias put about 45% of null
one-layer edges at p \< 0.05); “gained” / “lost” gated on significance.
Calibrated: about 0.05 of null edges at p \< 0.05, FDP about 0.04, power
0.80-0.93.

[`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md):
permutation null for `delta_k_in` / `delta_k_total` (raw shifts leaned
to the larger group for 75% of genes even with common shrinkage); one
network estimator for all layers under `method = "auto"`.

[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md):
permutation null for the two-layer within-module Jaccard (`z_jaccard`,
one-sided `pvalue_rewired` / `padj_rewired`).

Compiled
[`rgraphtool::shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.html)
/ `shrink_pcor_lambda()` (Woodbury in observation space, fixed or
estimated lambda, `center`, selected pairs or streamed top-k without an
N x N matrix; matches
[`corpcor::pcor.shrink()`](https://rdrr.io/pkg/corpcor/man/pcor.shrink.html)
to ~1e-15). `corpcor` dropped from Suggests; `pcor_shrink` fits and the
permutation nulls use top-k / pairs.

`compare_condition_networks(nruns = 5L)`: with one minimization the
conserved-vs-rewired call flipped between local optima (log BF -1.64 vs
+0.62 on the same data).

`block_eb` lfsr includes uncertainty in the block mean (random-effects
block means shrunk to a global mean): null genes with lfsr \< 0.05 went
from 53% to 5%; wrong-sign rate among called genes 1.9%
(`tools/calibration/calib-block-eb.R`).

[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md):
collinear neighbours dropped and refitted exactly (SE matches `lm`);
“unconditioned” class for genes without neighbours.

CILP: strata with fewer than 3 samples are an error; directions use
`coherence_shift = estimate * sign(mean_product)`.

`c(var, num, den)` contrasts evaluated on the full `col_data` (Phase 0).

Enrichment BH family fixed before filtering (all module x set pairs);
ID-mismatch warning; vectorised overlaps.

Preservation: size-matched random gene-set null, WGCNA-style `z_summary`
and tiers; best-match p-value Bonferroni-corrected.

Posterior consensus labels aligned to `network$blocks`.

Paired designs in CILP: `cluster` gives CR2 standard errors with
Satterthwaite df (`tools/calibration/calib-cilp-paired.R`: HC3 0.102,
CR2 0.028 of null tests at p \< 0.05 with 10 donors x 4 samples).

Layered model normalisation and weight units (`rgraphtool`): given
per-layer vertex sets (`present`, exact normalisation), weight
hyperprior pooled over layers (conserved-vs-rewired no longer depends on
weight units).

Conditions measuring different genes:
`build_layered_expression_graph(genes = "union")`, shared-gene views for
every between-condition test, `"new"` / `"dropped"` edges (calibrated:
`null_union` scenario).

[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
/ hubs / rewiring for dynamics-estimated (`mdl_cov` / `shrink_cov`)
layers: no selection-replay null yet.

Investigated `weight_model = "magnitude"` returning \\B = 1\\: not a
bug. On two 30-gene rings (M = 64, 180 edges) the unweighted topology
gives DL 649 at the true partition vs 617 for \\B = 1\\; `"signed"`
recovers modules (B = 3, DL 372 vs null 413) because true edges share a
sign. `"signed"` is now the default, with best-of-`nruns = 5L` SBM fits
(single signed runs hit a poor optimum in 1 of 6 seeds).

`mdl_cov` returned 0 edges on two 8-gene GMRF chains even at M = 400:
graph-tool’s quantized weight prior charges a one-time ~170-nat entry
cost for the first edge, which trapped the greedy reconstruction at E =
0. Fixed in `rgraphtool` (first edge judged without the entry cost,
empty-graph fallback): now 13/14 (M = 100) and 14/14 (M = 400) true
edges. `shrink_cov` was unaffected.

### Phase 4 — Scale (5k–20k genes)

Scale benchmark (`tools/benchmark/bench-scale.R`).

No \\N \times N\\ matrices in `pcor_shrink` fits, layered graphs or
permutation nulls:
[`rgraphtool::shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.html)
top-k / pair queries, with a threaded top-k scan (5.4x on 8 threads,
identical results); `nthreads` now applies to `pcor_shrink` fits too.

CILP `edges` / `within_blocks` scopes regress products in bounded row
chunks (identical to the materialized fit); `block_pairs` indexes edges
by block pair once.

Vectorised loops: `hub_genes`, CV and DE neighbour lists, closed-form CV
gene stability, `module_rewiring` per-block counts,
`plot_block_network`, enrichment overlaps.

### Phase 5 — Structure

Shared helpers: partial correlation, hierarchical BB FDR, strata
parsing, block labelling.

Tests split by module with shared `helper-*.R` fixtures; polish tests
that can fail.

“Get started” vignette (`gensbm.Rmd`); NEWS 0.8.0 entry; DESCRIPTION
description update.

`rgraphtool` S3 generics (`description_length()`, `state_blocks()`,
`is_nested_state()`, `is_block_state()`) replacing class checks in
`gensbm`.

------------------------------------------------------------------------

## Milestones 10-12 — Threshold-free regulatory and functional networks

Two network types from the same residuals `Z`, each answering its own
question. They are complementary layers, not competing models.

- **Regulatory network (conditional).** Sparse direct effects: two genes
  are linked when they depend on each other given every other gene
  (partial correlation, Gaussian graphical model). Captures wiring.
- **Functional network (marginal).** How genes co-vary, whatever the
  cause: shared drivers, cell-type composition, pathway programs.
  Captures modules, including non-assortative relations (anti-correlated
  block pairs, core-periphery structure).

Design rules for both:

- **No thresholds.** No density, top-k or soft-power parameter decides
  which relations exist; the description length does. A candidate set is
  allowed only when results are shown not to change when it doubles.
- **Few parameters.** Prefer models whose parameter count grows with the
  number of blocks or factors, not with the number of gene pairs.
- **Must beat noise** (AGENTS.md rule 13), at every genes-to-df ratio.
- **Report what holds across posterior modes**, not one partition. Every
  new state type needs posterior sampling, not only a greedy fit.
- **Say when there is no answer.** In regimes where a layer cannot be
  estimated (few df for the regulatory layer), return none; never fall
  back to a thresholded estimate.

**Why** (benchmarks of 2026-11-28):

- `pcor_shrink` needs a density threshold, and its modules were not
  identifiable on real cohorts: on 1000-gene GTEx liver no module
  survived across four posterior modes, though every gene looked
  confident within its mode.
- Partial correlation removes the shared factor that defines a
  co-expression module: in a one-factor block of `p` genes with
  correlation rho, the pairwise partial correlation is rho / (1 +
  (p - 2) rho), about 0.07 for 15 genes at rho = 0.72. The CILP
  simulation’s three strong modules showed as one block.
- `mdl_cov` is threshold-free but gave one block on 4855 DMEL head
  genes, and took 13-30 minutes per fit there.

**End target:** one latent-variable graphical model of `Z`, whose
precision is a sparse part (regulation) minus a low-rank,
block-structured part (functional factors). One likelihood, both layers
fitted jointly. Milestones 10 and 11 build and test the two parts;
milestone 12 joins them.

**Prerequisite:** resolve the forked-worker deadlock seen in the WGCNA
benchmark (`cores > 1` with `nthreads > 1`; not reproduced in
isolation).

### Milestone 10 (`v0.11.0`) — Harness, go/no-go, regulatory diagnosis

#### Phase A — Ground truth and calibration harness

Simulators with known truth, in `tools/calibration/`:

- sparse GGM whose precision has SBM structure (regulatory truth);
- block-factor covariance with assortative, disassortative and
  core-periphery block correlations and gene loadings (functional
  truth);
- both at once: factor-driven modules plus sparse residual regulation;
- pure noise across genes-to-df ratios (1 to 50).

Misspecified truth, so models are not only tested on their own
assumptions: genes loading on several factors, a global factor shared by
all genes, continuous gradients (no blocks), heavy tails.

Metrics: edge precision and recall, partition NMI, module robustness
across posterior modes, false structure on noise (zero beyond the
matched-noise threshold), runtime and memory at 1k, 5k and 20k genes.

Acceptance tables written by the scripts; later phases are judged on the
same numbers.

#### Phase B — Go/no-go for correlation-scale modules (R prototype)

The central empirical question, answered before any C++ is written: are
modules identifiable on the correlation scale where the `pcor_shrink`
ones were not?

R prototype of the block-factor model on 1000 genes: EM for loadings and
factor correlations given a partition, plus a simple partition search;
several independent starts.

Run on DMEL head, GTEx liver and blood, and on the Phase A simulators;
measure module robustness across starts the same way as
[`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md).

General factor check (an explicit general factor was unstable and
unnecessary: with `Theta` free it shows as correlation among block
factors): fit with and without an explicit general factor (every gene
loads on it, plus its own block’s factor: a bifactor model), and compare
module robustness on liver and blood. A factor that correlates
everything adds a dense background to every gene pair; if that is what
smears the modules, robustness improves once it is modelled. The result
decides whether Phase D needs the general factor as its own term or the
nested hierarchy is enough.

Decision (below):

- robust modules on real cohorts: build the block-factor state
  (milestone 11, Phase D);
- not robust, but the misspecified simulators point to multi-membership
  or gradients: skip to sparse loadings (milestone 11, Phase E);
- robust nowhere: stop and report that gene-level functional modules are
  not identifiable in these data; keep factor-level summaries only.

**Phase B result (2026-11-28; `tools/prototypes/block-factor*.R`).** The
prototype has an exact Woodbury likelihood, EM with classification
moves, a divisive path for B, a data-augmentation Gibbs sampler, and
robustness measured between 4 chains started from randomized paths
(pooled mode clustering lumped chains with different B into one mode, so
it is not used). On simulated truth it recovers factor modules exactly,
finds no structure in noise (also at 20 genes per df), and partly
recovers overlapping membership; like the SBM, it cuts a gradient into
blocks that chains agree on (between-chain NMI 0.92), so robustness does
not prove discreteness. On 1000 genes:

| cohort (df) | B per chain | fine level: robust modules (\>= 5 genes) | 10 factor groups | 20 factor groups |
|----|----|----|----|----|
| DMEL head HS (1126) | 60-89 | 7 of 74, 9% of genes | 3 robust, 68% of genes | 7 robust, 78% |
| BLOOD (694) | 100 (cap) | 28 of 71, 39% | 3 robust, 55% | 6 robust, 37% |
| LIVER (193) | 72-98 | 13 of 63, 16% | 1 robust (7 genes) | 3 robust (22 genes) |

(Factor groups: average linkage on `1 - Theta` per chain.) The pcor SBM
posterior on the same genes had 0 robust modules in LIVER, 0-1 in BLOOD,
and 1 of ~700 genes in DMEL head. Allowing a second loading, 87-96% of
genes took one: the loadings are dense, not sparse.

**Decision: go for Phase D with the nested hierarchy as its core.**
Groups of correlated factors (functional programs) reproduce across
independent fits in DMEL head and BLOOD; the fine blocks under them
mostly do not. Report robustness per level. Phase E (sparse loadings) is
deprioritized: the data show dense loadings. LIVER (193 df) is robust at
no level; low df per gene may support only a few programs.

#### Phase C — Regulatory layer: diagnose before changing defaults

The one-block result at ~5000 genes (`mdl_cov` and `shrink_cov`): decide
on the regulatory simulator whether it is a failure (prior balance on
very sparse graphs) or honest (modules undetectable at mean degree 3-4).
Both outcomes are acceptable; only a failure is fixed.

The pseudo-likelihood and its 0.5 composite weight: check edge
calibration against the full Gaussian likelihood on small problems, and
replace the fixed weight if it does not hold across N and df.

Scale: profile the 13-30 minute fits at 5k genes; lift the Gram backend
limit (4000 genes). Candidate screening with `shrink_pcor()` top-k only
if the fitted network is unchanged when k doubles.

Regime statement: the df below which no regulatory network is returned,
from the noise and simulator results.

Multi-chain posterior for dynamics states, with module robustness.

`mdl_cov` becomes the default conditional estimator only after the items
above; `pcor_shrink`’s density stays as an exploratory option.

### Milestone 11 (`v0.12.0`) — Functional layer

Built according to the Phase B decision.

#### Phase D — Block-factor (block covariance) state

No graph: the correlation of genes `i` and `j` depends on their blocks
and two gene loadings,

``` R
cor(i, j) = lambda_i * lambda_j * Theta[b_i, b_j]    (i != j)
```

so each gene is `lambda_i` times its block’s latent factor plus noise,
and `Theta` is the correlation matrix of the block factors. The
covariance analogue of a degree-corrected SBM: `lambda` plays the
degree, `Theta` the block-pair rates. Non-assortative by construction
(off-diagonal `Theta` is free).

**Design (2026-11-28; R reference
`tools/prototypes/nested-block-factor.R`).** The hierarchy and the
integrated loadings come from one model: a forest of latent factors on
the correlation scale. Each gene is `lambda` times its block factor plus
noise, each block factor is `a` times its parent factor plus noise, and
roots are independent. The covariance at every level has the
block-factor form above, so `Theta` is itself a block-factor model of
the factors below it (a higher-order factor model). Choices:

- Loadings uniform on a grid in (-1, 1), and in (0, 1) for positive gene
  loadings: no hyperparameters. Loadings are integrated out by the
  sampler, not fitted.
- graph-tool’s nonparametric partition prior at every level, plus root
  indicators. B is sampled, not chosen by a penalty, and the prior’s
  log(n^2 / 2) nats per pair are a built-in multiplicity correction.
- Singleton gene groups are noise genes, z ~ N(0, I): on noise every
  gene stays a singleton. That is “no shared factor”, distinct from one
  block (one general factor). Above the genes, every group has at least
  two children, since a single-child group only rescales its child.
- No N x N or B x B matrix: given the tree, every latent is isotropic
  Gaussian, with a scalar precision and a d-vector per node.
- Sampler: a partially collapsed Gibbs sweep that draws the latents
  top-down, then moves items level by level with that level’s latents
  integrated out. Groups above the genes form by pair moves. At the gene
  level, merge-split moves use sequential allocation (Dahl), which fixed
  single-gene moves being unable to split a block.
- Exactness checked against full enumeration (4 genes, one and two
  levels): total variation 0.008-0.012 at 20k sweeps, which is Monte
  Carlo error.

Simulators (`tools/prototypes/nested-block-factor-check.R`, 2 chains):

- Exact recovery (NMI 1.0) of the assortative, disassortative,
  core-periphery and global-factor truths. Disassortative pairs share a
  level-2 parent with opposite-sign loadings.
- Nested truth (12 factors in 3 programs): level 1 at NMI 0.99, level 2
  at 0.93-0.96, also with anti-correlated modules inside a program.
- Noise: 1.4% of genes in transient pairs at df 200, 3.8% at df 50, and
  9% at 20 genes per df.
- Gradient: tiled consistently (chains agree, NMI 0.96). Dense loadings:
  chains disagree (NMI 0.69), so the robustness check flags it.

Cohorts, 1000 genes (16 chains of 1000 sweeps, consensus partitions; the
two values in brackets are the same measure on two halves of 8 chains):

| cohort (df) | modules | genes in robust modules | programs | genes in robust programs |
|----|----|----|----|----|
| BLOOD (694) | ~107 | 53% (53, 51) | ~24 | 38% (33, 42) |
| DMEL head HS (1126) | ~42 | 43% (44, 42) | ~10 | 47% (43, 48) |
| LIVER (193) | ~114 | 39% (38, 41) | ~19 | 15% (19, 14) |

Every gene shares a driver in the cohorts; on matched noise 0.1-0.2% do,
with no module of 5 genes.

The pcor SBM had 0-1 reproducible modules on the same genes.

The top level (2-4 groups) cannot be scored: one group changing moves
the share by tens of points.

Positive gene loadings give about the same shares in BLOOD and LIVER and
lower ones in DMEL head (32% modules, 33% programs): sign-free is the
default.

Chains barely move (samples stay 93-99% similar to the chain’s last
state), and program-level merge-split is accepted 10-40 times in 8000
sweeps: modes are sharp and separate, so robustness is between chains.

With 4 chains and last samples the shares moved by 5-10 points between
identical runs; consensus partitions and 8 or more chains fixed that for
modules.

Likelihood without N x N matrices: the model covariance is diagonal plus
rank `B`, so the Gaussian likelihood of `Z` follows from the Woodbury
identity in O(N df + B^2 df + B^3), with rank-one updates when one gene
moves. Positive definite by construction (`Theta` positive definite,
`|lambda_i| < 1`). (Done through the tree: isotropic latents, O((N + B)
df) memory.)

Nested hierarchy over factors as the core, not an add-on (phase B: the
robust structure is at the level of factor groups): each level groups
the factors of the level below, `Theta` structured by the groups,
robustness reported per level. Zeros in `Theta` chosen by MDL as a
secondary mechanism (real data rarely have uncorrelated block pairs).
Fits a global factor naturally. (Done: every level is the block-factor
model of the level below.)

B is large and unsettled at the fine level (60-100 per 1000 genes, and
variable between chains): the proper MDL, with loadings integrated out,
must decide it; the BIC-style prototype penalty is likely too weak.

Loadings integrated out or under a per-block hierarchical prior, not
free parameters: with more genes than df, noise has large leading
eigenvalues that free loadings can fit. (Done: uniform grid prior,
sampled jointly with the partition.)

Sign of loadings, decided like `weight_model = "auto"`: fit with
`lambda` free in sign (anti-correlated genes share a block) and with
`lambda > 0` (they separate), and keep the shorter description.

Greedy and merge-split moves plus MCMC, so the multi-chain robustness
check applies. (Done: Gibbs, pair moves, gene-level merge-split; exact
on enumeration.)

Placement:
[`rgraphtool::sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.html)
(0.6.0; consensus partitions in 0.6.1), a C++ port of the R reference,
exact on the same enumeration tests and about 100x faster. In gensbm,
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md):
a function of its own, not a `method` of
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
because there is no graph to return. It reports modules, programs,
robustness between chains, module eigengenes and loadings.

Scale: a move scores every group (O(N B df) per sweep), and on noise B
is close to N, so 1000 genes take 0.5 s per sweep and 20k genes would
not finish. Use candidate groups drawn from a cheap proposal, accepted
by Metropolis-Hastings.

Merge-split above the gene level (programs moved only by pair and single
moves). Done in the C++ sampler for every level; with the move on or off
the posterior over program partitions is the same (total variation 0.052
against 0.055 between two runs without it).

Acceptance: Phase A tables (including disassortative and misspecified
truth), no shared factor on noise at every genes-to-df ratio (beyond the
matched-noise baseline), robust modules on the Phase B cohorts.

#### Phase E — Gene-level functional network: sparse loadings (deprioritized)

Phase B found dense loadings (87-96% of genes take a second factor), so
this phase waits until Phase D shows a need for it.

The sparse network from correlations: a bipartite gene-by-factor graph,
where each gene connects to the few factors it loads on. Genes may
belong to several modules; a gene pair is functionally related when it
shares a factor. Parameters grow with the number of gene-factor edges,
chosen by MDL.

Extend the block-factor state (or build directly, per the Phase B
decision) so a gene can load on more than one factor, each extra loading
paid for in description length.

SBM prior on the bipartite gene-factor graph (reuse the bipartite
state), so factors group into higher-level programs.

Acceptance: multi-membership simulator; no extra loadings on the
single-membership and noise simulators.

Not planned: a covariance graph (zeros in the covariance matrix)
selected by MDL. It is the direct marginal analogue of `mdl_cov`, but
its likelihood is non-convex and has no cheap pseudo-likelihood; sparse
loadings give a sparse marginal network with far fewer parameters.

### Milestone 12 (`v0.13.0`) — Joint model and downstream use

#### Phase F — Joining the layers

Sequential approximation first: fit the functional layer, then `mdl_cov`
on the residuals with the factors removed. Documented as an
approximation: it ignores factor uncertainty, spends df on the factors,
and its edges are conditional on the factors too.

Joint model: precision = sparse (regulation) - low-rank block-structured
(functional), one Gaussian likelihood of `Z`. Needs the full likelihood
for the sparse part; a pseudo-likelihood is never mixed with a
likelihood.

One `gensbm` object holding both layers; plots: `Theta` or the loadings
as a block matrix, regulatory edges on the functional hierarchy (module
arcs).

#### Phase G — Downstream integration

CILP and block-level DE on functional blocks:
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
[`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
and
[`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
take a
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
fit as their blocks.

[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
on null genes. In the simulation of the network DE vignette, genes of
the untouched group were classed “masked” at padj \<= 0.05. Cause
(`tools/calibration/calib-direct-de.R`, 100 reps): the edges were
selected on the tested samples. A selected edge has an inflated
regression coefficient, and the direct effect subtracts that coefficient
times the neighbour’s mean shift. Genes with no direct effect and a
shifted neighbour reached p \< 0.05 at a rate of 0.18-0.22 (true edges:
0.05; edges from an independent sample: 0.05-0.07). Fixed by
cross-fitting (`cross_fit = TRUE`): 0.06 for genes of an untouched
group, power unchanged at 0.98.

[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md),
missed links: genes with no direct effect whose true neighbours are
shifted stayed at 0.09-0.12 (p \< 0.05) under cross-fitting, because a
half-sample network misses true links (it recovers 40-80% of them) and
the missed propagation is read as direct. Tried on four designs (48-100
genes, 60-200 samples): - More folds make it worse: 5 and 10 folds give
0.09-0.15 even for genes of an untouched group. - Re-selecting twice as
many edges as the network has: 0.06-0.09, for 0-8 points of power. Four
or eight times as many gain little more and cost more power. - Combining
the folds by Stouffer’s z instead of inverse variance: about 0.01-0.02
lower, same power. Built in: `edge_factor = 2` and Stouffer’s z. On the
vignette design the rate is 0.07 (was 0.11), with power 0.97.

[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md),
residual inflation (about 0.065 at p \< 0.05 with the defaults). Not a
separate cause: it is still missed links, in two steps (two designs, 100
reps each). - Each fold’s test alone is close to nominal: 0.056-0.058
with twice the edges, 0.048 with eight times, 0.050 with the true
edges. - A link missed in both folds biases both fold tests in the same
direction, so their z-scores correlate (0.06-0.09; 0.00 with the true
edges), and combining them adds the bias: 0.064-0.065 after Stouffer. -
The earlier 0.07-0.09 at eight times the edges came from the
`max_neighbors` cap (a third of the residual df), which dropped true
neighbours once genes had more selected edges than the cap. Without the
cap it is 0.054-0.058. A larger `edge_factor` with a larger
`max_neighbors` trades power for calibration; the defaults stay at 2 and
a third of the residual df.

Conditions:
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
fits one tree to all conditions, each residualized and scaled by itself,
with one loading per gene and per node in every condition
(`rgraphtool::sample_block_factor(layers = )`, 0.6.3). Given the tree
the layers are independent, so evidences sum over layers; the sampler
matches the enumerated two-layer posterior. A gene coherent in one
condition only stays in its module. Per condition it reports coherence,
loadings, eigengene correlations, variance explained, and overlap with
the condition’s own fit. Differences are tested with CILP and
block-level DE on the fit.

Per-condition loadings from the model: `loading_<condition>` and
coherence are the sampler’s loadings, averaged over the kept sweeps of
all chains
([`rgraphtool::block_factor_loadings()`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.html),
0.6.4); eigengene correlations moved to `kme`. The noise floor is lower
but not gone (0.12 against 0.16 for 12 unrelated genes and 50 samples),
because loadings have a uniform prior and a factor fits whatever a few
unrelated genes share by chance. A prior that favours zero loadings
would remove it.

Spike at zero for gene loadings per condition. Built in rgraphtool 0.6.5
as an opt-in (`sample_block_factor(layers = , spike = )`): zero with a
fixed prior probability, uniform otherwise, not zero in every condition;
exact against enumeration at one and two levels;
`block_factor_loadings()$active` gives the probability that an item
follows its block in a layer. Not used in gensbm, because it does
worse: - Two unrelated modules, each present in a different condition,
have the same likelihood and loading prior merged as apart, so the
partition prior merges them (seen on the CILP vignette’s simulation: the
control-only and treated-only groups became one module). - On pure noise
more genes pair up by chance (6% against 2% at 300 genes and 30 samples
per condition; no group reached five genes). - Activity of a noise
module stays around 0.3-0.4. What it did give, on TCGA with
`spike = 0.5`: four genes changing membership between tumour and normal
tissue (GRB7, BCL2, COL11A1, DHRS2).

Count prior on each module’s active set per condition
(`sample_block_factor(spike = "count")`, rgraphtool 0.6.6): the number
of active genes is uniform on 0..n and the set uniform given the number,
so all-or-none patterns are cheap and a half-and-half module of 30 genes
pays about 22 nats. Tried in
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
and left out of gensbm, because on real data it is a choice with no
measurable effect: - It stops the merge above in simulation (5 of 5
datasets recovered against 4 of 5 without a spike) and gives absent
modules an activity of 0.14-0.32. - Six TCGA cohorts (BRCA, COAD, KIRC,
LIHC, LUAD, STAD; paired tumour and normal, 1000 genes, 4 chains of 500
sweeps), ten random splits of the donors each: split-half ARI 0.39 with
and without it (difference 0.00, s.e. 0.02; better in 30 of 60 splits).
Better in STAD (+0.09), worse in LUAD (-0.05). About ten fewer modules
per fit, 1-7% more genes assigned, same speed. - The modules it switches
off in tumour (one each in BRCA and KIRC) show without the spike as
modules with coherence below 0.1 in tumour. - Too conservative for a few
genes leaving a module (activity 0.4-0.7), and more chance pairs on pure
noise (3.4% against 0.7% at 300 genes and 60 samples per condition; no
reported module). Reconsider if the merge is found on real data, or if a
version is good enough to be the only setting.

Convergence of the functional modules at 1000 genes (0.13.0). On BRCA,
KIRC and LUAD (paired tumour and normal): - Longer runs of the old
sampler did not help (agreement between chains flat from 500 to 8000
sweeps). The chains sat at log posteriors hundreds of nats apart: merges
were proposed only with modules outside any program, and splits left the
program. - New moves in rgraphtool 0.7.0 (split and merge inside and
across programs, reshuffle of two modules, correlated pairs) raise the
log posterior by 1300-5300 nats and give finer modules. Chains still
differ (SD between chains about 250-320 against 60-80 within, at 1000
sweeps), and LUAD levels off at 3000 sweeps (53 against 42). - The fit
reports the consensus pooled over chains: two seeds agree at ARI
0.75-0.89 over all modules and 0.98-1.00 over robust ones. - Did not
help: six levels (levels 5 and 6 stay empty), replicas on fewer
coordinates (no exchange accepted, even one coordinate apart).

Functional modules, open after 0.13.0: - Report posterior modes (cluster
the pooled partitions with
[`rgraphtool::mode_cluster_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.html)),
with each module’s robustness across modes. Weights mean something only
where chains mix. - Split-half agreement between donors has not been
remeasured with the new sampler (it was 0.2-0.6). - Noise genes mixed
with structured genes join modules with loadings near zero (a singleton
costs more than a weak member); on data that are all noise they stay
unassigned. - Whether the finer modules are better by an outside
criterion (enrichment) is not checked.

Conditions, test of modularity:
[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
permutes condition labels over the pooled residuals, for the modularity
and for each module’s contribution
(`tools/calibration/calib-differential-modularity.R`, 200 reps). With
the true modules it is at the nominal rate (0.04-0.06 at 0.05).

[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
and the selection of the modules: with modules fitted on the tested
samples the fixed-module test runs at up to 0.085 globally and 0.08 per
module (0.03-0.085 across designs). `split = TRUE` refits the modules on
half of each condition’s samples and tests the global difference on the
other half, both ways (Stouffer): 0.05-0.055 with equal sizes (with or
without a covariate), 0.07 with 70 + 30 samples; power 0.23 against
0.31. Each half has the design projected out within itself. Refitting in
every permutation was not built: one fit per permutation (about 30
minutes serial for 200 permutations on 150 genes, days at 1000 genes).

[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md),
per module: the module table still uses the fixed modules, since the
halves find different modules. And the split test is at 0.07 with very
unequal conditions.

Conditions, model comparison: shared against independent partitions
needs a description length or a held-out likelihood from the sampler;
today only overlaps are reported.

Enrichment, preservation and eigengenes on functional blocks.

Benchmarks and vignettes on the threshold-free estimators; density
thresholds out of the defaults.

### Order and open questions

A, then B and C in parallel. B’s decision selects D or E. F and G last.

- Identifiability of factor signs: fix one convention per block.
- Cost of partition moves at 20k genes: incremental Woodbury updates.
- Heavy tails and outliers under a Gaussian likelihood: nonparanormal or
  rank transforms before projection (AGENTS.md rule 1).
