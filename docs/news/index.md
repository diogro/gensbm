# Changelog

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
    rotation-invariant shrinkage Hotelling \\(T^2\\) (`"coherent"` vs.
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
  node-wise ridge \\(R^2\\) preservation.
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
  rendering contracted \\(B \times B\\) module meso-graphs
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
  \\(R^2\\), Gaussian pseudo-log-likelihood, cross-fold partition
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
  (two-sample Fisher-\\(z\\) differential partial-correlation testing
  with BH FDR).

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
