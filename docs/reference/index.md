# Package index

## Preprocessing & filtering

- [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  : Screen low-expression genes, normalize counts, and validate design
  rank
- [`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)
  : Detect sample outliers via robust PCA distances and sample
  connectivity
- [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
  : Exact QR fixed-effects projection for Gaussian network
  reconstruction
- [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md)
  : Design-aware gene filtering via residual variance and nested-model
  ANOVA
- [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  : Aggregate single-cell counts into donor x cell-type pseudobulk
  profiles

## Network inference

- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  : Fit a regime-aware gene co-expression network and SBM hierarchy
- [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  : Functional modules from correlations (nested block-factor model)
- [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  : Functional modules across conditions
- [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
  : Test whether modularity differs between two conditions
- [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
  : Select the recommended co-expression network inference regime
- [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
  : Polish SBM block partitions with MCMC equilibration, simulated
  annealing, or restarts
- [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
  : Compare stochastic block model classes and the B = 1 null model
- [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md)
  : Compare edge-weight likelihood models on a co-expression graph

## Differential co-expression

- [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  : Build an aligned multilayer co-expression graph across conditions or
  cohorts
- [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  : Compare conserved vs. rewired layered co-expression models
- [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
  : Fit a joint layered co-expression network across conditions or
  cohorts
- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
  : Summarize per-module co-expression rewiring across conditions
- [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  : Identify differential hub genes between two conditions
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  : Test for differential partial correlations per edge between two
  conditions

## Network-informed differential expression

- [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  : Network- and block-informed gene-level differential expression
- [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  : Decompose marginal differential expression into direct vs.
  network-propagated shifts
- [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  : Covariance-aware multivariate and eigengene differential expression
  per SBM block
- [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
  : Summarize external DESeq2, edgeR, limma, or gensbm DE results by SBM
  block
- [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_direct_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_block_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  : Visualize network- and block-informed differential expression

## CILP shifted co-expression

- [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md)
  : Compute individual-level co-expression products (CILP) structured by
  SBM blocks
- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  : Fit block-structured CILP regression for shifted co-expression
- [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
  : Attribute regulatory decoherence across SBM modules and edge
  structure
- [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  [`plot(`*`<gensbm_cilp>`*`)`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  [`plot(`*`<gensbm_decoherence>`*`)`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  : Visualize block-structured CILP shifted co-expression and regulatory
  decoherence

## Cross-validation & uncertainty

- [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
  : Cross-validate co-expression network prediction and module stability
- [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
  : Sample posterior module partitions and quantify gene membership
  certainty

## Modules & diagnostics

- [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  : Compute sign-aligned module eigengenes (PC1) for SBM blocks
- [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
  : Rank hub genes per SBM module by intramodular connectivity
- [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
  : Correlate module eigengenes with sample traits
- [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
  : Exact hypergeometric gene-set enrichment per SBM module
- [`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
  : Gene Ontology gene sets for any species with an annotation package
- [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
  : Evaluate module preservation and predictive replication in an
  external cohort
- [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
  : Compute per-block assortativity and mixing diagnostics for a graph
  partition
- [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md)
  : Convert a fitted gensbm network into a tidy data.frame
- [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)
  : Export a co-expression network to Cytoscape (TSV or GraphML)

## Visualization

- [`plot(`*`<gensbm_network>`*`)`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  : Plot a radial edge-bundled co-expression SBM hierarchy
- [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  : Plot the coarse-grained B x B module meso-graph
- [`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
  : Plot a group-attracted co-expression gene network or module
  subnetwork
- [`plot_block_assortativity()`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
  [`plot(`*`<gensbm_block_assortativity>`*`)`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
  : Plot per-block assortativity profiles, mixing matrices, or
  observed-vs-null scatter
- [`plot(`*`<gensbm_posterior>`*`)`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  [`plot_module_marginals()`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  : Plot posterior module membership uncertainty as pie-chart vertices
- [`explore_network()`](https://diogro.github.io/gensbm/reference/explore_network.md)
  : Launch an interactive HTML5 BFS co-expression neighborhood explorer
- [`plot_bipartite_modules()`](https://diogro.github.io/gensbm/reference/plot_bipartite_modules.md)
  : Plot gene-by-pathway / regulator bipartite module structure
- [`plot_module_traits()`](https://diogro.github.io/gensbm/reference/plot_module_traits.md)
  [`plot(`*`<gensbm_eigengene_traits>`*`)`](https://diogro.github.io/gensbm/reference/plot_module_traits.md)
  : Plot a module-eigengene vs. trait correlation heatmap
- [`plot_model_comparison()`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  [`plot(`*`<gensbm_model_comparison>`*`)`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  [`plot(`*`<gensbm_condition_comparison>`*`)`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  : Plot Bayesian/MDL model comparison across SBM classes or condition
  layers
- [`plot_cv()`](https://diogro.github.io/gensbm/reference/plot_cv.md)
  [`plot(`*`<gensbm_cv>`*`)`](https://diogro.github.io/gensbm/reference/plot_cv.md)
  : Plot cross-validation predictive accuracy and partition stability
- [`plot_rewiring()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)
  [`plot(`*`<gensbm_layered_network>`*`)`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)
  : Visualize condition-specific co-expression rewiring diagnostics
- [`plot_enrichment()`](https://diogro.github.io/gensbm/reference/plot_enrichment.md)
  [`plot(`*`<gensbm_enrichment>`*`)`](https://diogro.github.io/gensbm/reference/plot_enrichment.md)
  : Plot gene-set enrichment results across modules
- [`plot_polish_history()`](https://diogro.github.io/gensbm/reference/plot_polish_history.md)
  : Plot SBM polishing trajectory (description length and inverse
  temperature)

## Public dataset cache

- [`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)
  : List curated public RNA-seq studies supported by gensbm
- [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
  : Download and raw-cache a public RNA-seq study from recount3 or
  Expression Atlas
- [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
  : Filter, normalize, remove outliers, and QR-residualize an RNA-seq
  cohort
- [`build_expression_cache()`](https://diogro.github.io/gensbm/reference/build_expression_cache.md)
  : Download, residualize, remove outliers, and cache public expression
  cohorts
- [`list_cached_expression()`](https://diogro.github.io/gensbm/reference/list_cached_expression.md)
  : List cached processed expression datasets
- [`load_cached_expression()`](https://diogro.github.io/gensbm/reference/load_cached_expression.md)
  : Load a cached preprocessed expression dataset

## Datasets

- [`example_expression`](https://diogro.github.io/gensbm/reference/example_expression.md)
  : Synthetic multi-condition RNA-seq benchmark dataset with batch
  effects
- [`tcga_brca_example`](https://diogro.github.io/gensbm/reference/tcga_brca_example.md)
  : Curated paired TCGA-BRCA Tumor vs. Normal RNA-seq benchmark dataset
