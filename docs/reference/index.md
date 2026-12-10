# Package index

## Preprocessing & filtering

- [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  : Filter genes, normalize, and check the design
- [`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md)
  : Size factors of a count matrix
- [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
  : How much of each gene's variation is not counting noise
- [`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)
  : Thin counts to the same depth in every condition
- [`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)
  : Detect outlier samples
- [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
  : Project a design out of expression data
- [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md)
  : Filter genes by residual variance and by a test of the signal terms
- [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
  : Sum single-cell counts by donor and cell type

## Network inference

- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  : Fit a gene co-expression network and its blocks
- [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
  : Choose the network estimator from the sample size
- [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
  : Refine a fitted partition with MCMC, annealing or restarts
- [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
  : Compare block models, including a single block with no modules
- [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md)
  : Compare edge-weight models on a co-expression graph

## Functional modules

- [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  : Functional modules from correlations (nested block-factor model)
- [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  : Functional modules across conditions
- [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
  : Test whether modularity differs between two conditions
- [`plot_functional_modules()`](https://diogro.github.io/gensbm/reference/plot_functional_modules.md)
  [`plot(`*`<gensbm_functional_modules>`*`)`](https://diogro.github.io/gensbm/reference/plot_functional_modules.md)
  : Plot functional modules

## Differential co-expression

- [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  : Build a layered co-expression graph, one layer per condition
- [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  : Compare layered models with shared or separate conditions
- [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
  : Fit one block model to the networks of several conditions
- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
  : Rewiring of each module between conditions
- [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  : Genes whose connectivity differs between two conditions
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  : Edges that differ between two conditions

## Network-informed differential expression

- [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  : Gene-level differential expression using the network and its blocks
- [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
  : Separate direct changes from changes that arrive through the network
- [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  : Differential expression of whole blocks
- [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
  : Summarize a differential expression table by block
- [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_direct_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  [`plot(`*`<gensbm_block_de>`*`)`](https://diogro.github.io/gensbm/reference/plot_network_de.md)
  : Plot network-informed differential expression

## CILP shifted co-expression

- [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md)
  : Per-sample co-expression products (CILP)
- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  : Test for shifted co-expression with CILP
- [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
  : Classify each block as decoherent, hypercoherent, mixed or stable
- [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  [`plot(`*`<gensbm_cilp>`*`)`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  [`plot(`*`<gensbm_decoherence>`*`)`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
  : Plot CILP results

## Cross-validation & uncertainty

- [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
  : Cross-validate a co-expression network
- [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
  : Sample partitions from the posterior and measure each gene's
  certainty

## Modules & diagnostics

- [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  : Module eigengenes (first principal component, sign-aligned)
- [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
  : Hub genes of each module, by connectivity within the module
- [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)
  : Correlate module eigengenes with sample traits
- [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
  : Gene-set enrichment of modules
- [`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
  : Gene Ontology gene sets for any species with an annotation package
- [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
  : Test whether modules are preserved in a second dataset
- [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
  : Assortativity of each block of a partition
- [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md)
  : Tables of genes, edges or modules from a fit
- [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)
  : Export a co-expression network to Cytoscape (TSV or GraphML)

## Visualization

- [`plot(`*`<gensbm_network>`*`)`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  [`plot_expression_hierarchy()`](https://diogro.github.io/gensbm/reference/plot_expression_hierarchy.md)
  : Plot the network on its block hierarchy
- [`plot_block_network()`](https://diogro.github.io/gensbm/reference/plot_block_network.md)
  : Plot the network of modules
- [`plot_gene_network()`](https://diogro.github.io/gensbm/reference/plot_gene_network.md)
  : Plot the gene network, or one module of it
- [`plot_block_assortativity()`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
  [`plot(`*`<gensbm_block_assortativity>`*`)`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)
  : Plot the assortativity of each block
- [`plot(`*`<gensbm_posterior>`*`)`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  [`plot_module_marginals()`](https://diogro.github.io/gensbm/reference/plot_module_marginals.md)
  : Plot the uncertainty of each gene's module
- [`explore_network()`](https://diogro.github.io/gensbm/reference/explore_network.md)
  : Explore a gene's neighbourhood interactively
- [`plot_bipartite_modules()`](https://diogro.github.io/gensbm/reference/plot_bipartite_modules.md)
  : Plot genes against gene sets as a bipartite graph
- [`plot_module_traits()`](https://diogro.github.io/gensbm/reference/plot_module_traits.md)
  [`plot(`*`<gensbm_eigengene_traits>`*`)`](https://diogro.github.io/gensbm/reference/plot_module_traits.md)
  : Heatmap of correlations between module eigengenes and traits
- [`plot_model_comparison()`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  [`plot(`*`<gensbm_model_comparison>`*`)`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  [`plot(`*`<gensbm_condition_comparison>`*`)`](https://diogro.github.io/gensbm/reference/plot_model_comparison.md)
  : Plot a comparison of block models
- [`plot_cv()`](https://diogro.github.io/gensbm/reference/plot_cv.md)
  [`plot(`*`<gensbm_cv>`*`)`](https://diogro.github.io/gensbm/reference/plot_cv.md)
  : Plot cross-validation results
- [`plot_rewiring()`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)
  [`plot(`*`<gensbm_layered_network>`*`)`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)
  : Plot differences between conditions
- [`plot_enrichment()`](https://diogro.github.io/gensbm/reference/plot_enrichment.md)
  [`plot(`*`<gensbm_enrichment>`*`)`](https://diogro.github.io/gensbm/reference/plot_enrichment.md)
  : Plot gene-set enrichment results across modules
- [`plot_polish_history()`](https://diogro.github.io/gensbm/reference/plot_polish_history.md)
  : Plot the description length during polishing

## Public dataset cache

- [`expression_dataset_catalog()`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)
  : Catalog of public RNA-seq studies
- [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
  : Download a public RNA-seq study from recount3 or Expression Atlas
- [`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
  : Filter, normalize and residualize an RNA-seq study
- [`build_expression_cache()`](https://diogro.github.io/gensbm/reference/build_expression_cache.md)
  : Download, process and cache public expression studies
- [`list_cached_expression()`](https://diogro.github.io/gensbm/reference/list_cached_expression.md)
  : List the processed datasets in the cache
- [`load_cached_expression()`](https://diogro.github.io/gensbm/reference/load_cached_expression.md)
  : Load a processed dataset from the cache

## Datasets

- [`example_expression`](https://diogro.github.io/gensbm/reference/example_expression.md)
  : Simulated expression data with two conditions and three batches
- [`tcga_brca_example`](https://diogro.github.io/gensbm/reference/tcga_brca_example.md)
  : TCGA breast cancer example: paired tumour and normal samples
