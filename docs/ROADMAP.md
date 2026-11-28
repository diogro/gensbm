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
