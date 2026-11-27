# `gensbm` Package Roadmap

## Vision & Architecture

`gensbm` (*Gene Expression Networks with Stochastic Block Models*) is a
principled, Bayesian minimum-description-length (MDL) replacement for WGCNA
built on [`rgraphtool`](https://github.com/diogro/rgraphtool).

- **`rgraphtool`** provides the domain-agnostic C++23 graph, SBM (`nested`,
  `flat`, `weighted`, `layered`, `planted-partition`), MCMC, Bayesian model
  selection, Gaussian graphical model (`PseudoNormal` Gram/QuantHist), and
  visualization primitives.
- **`gensbm`** provides the transcriptomics-specific layer: Bioconductor
  container adapters (`SummarizedExperiment`, `DGEList`), nuisance-covariate
  QR projection, regime-aware network inference, within-condition and
  multi-condition model selection, cross-validation, posterior module
  uncertainty, rich network/statistical visualizations, and downstream biological
  diagnostics — while keeping `rgraphtool` dependency-clean and avoiding hard
  Bioconductor runtime dependencies.

---

## Current Foundation (`v0.1.0` — Done)

- [x] **Bioconductor-ready container adapters** (`R/containers.R`): transparent
      extraction of matrices and `colData` from `SummarizedExperiment` /
      `DESeqTransform` and `DGEList` via `requireNamespace()`.
- [x] **Exact QR fixed-effects projection & gene filtering** (`R/preprocess.R`):
      `project_fixed_effects()` ($Z = Y Q$, $Q^\top X = 0$, $Q^\top Q = I_{M-r}$)
      and `filter_expression_genes()` (residual variance + nested ANOVA
      $F$-test with BH FDR).
- [x] **Regime-aware network fitting** (`R/network.R`):
      `select_network_method()` and `fit_expression_network()` dispatching across
      `"pcor_shrink"` ($df_{\text{resid}} < 80$), `"shrink_cov"`
      ($80 \le df_{\text{resid}} < 120$), and `"mdl_cov"`
      ($df_{\text{resid}} \ge 120$), with `blocks = c("auto", "general", "modular")`
      and `nested = TRUE`.
- [x] **Module summaries** (`R/modules.R`): `module_eigengenes()`,
      `hub_genes()`, and `correlate_eigengenes()`.

---

## Milestone 1 (`v0.2.0`) — Automatic Model Selection & Model Comparison

Replace ad-hoc parameter choices (soft-thresholding $\beta$, `cutHeight`) with
exact Bayesian / MDL model selection and explicit null calibration:

- [x] **Two-stage automatic selection in `fit_expression_network(..., method = "auto", blocks = "auto")`**:
  - *Stage 1 (Graph estimator + collapse guardrail)*: combine the `df_resid`
    regime prior (`pcor_shrink` / `shrink_cov` / `mdl_cov`) with an automatic
    collapse guardrail — if `mdl_cov` or `shrink_cov` collapses to `0` edges
    in transitional sample sizes ($df_{\text{resid}} \approx 60\text{--}150$),
    automatically fall back to `shrink_cov` or `pcor_shrink` with an
    informative diagnostic message.
  - *Stage 2 (Community class + null check)*: compare general SBMs
    (`sbm_nested`, `sbm_flat`), assortative modules (`pp`, `pp_uniform`), and
    the $B = 1$ null model by description length / Bayesian evidence via
    `blocks = c("auto", "general", "modular")` and `nested = TRUE`, explicitly
    reporting when data lack modular structure beyond noise (preventing
    WGCNA's false-module artifact).
- [x] **`compare_expression_models()` & `compare_expression_weights()`**:
  - Wrap `rgraphtool::compare_assortative_models()` and
    `rgraphtool::compare_weight_models()` alongside the exact $B = 1$ null
    model.
  - Return a tidy S3 comparison table ($\Delta\Sigma$, $\log\text{BF}$,
    posterior model weights, `is_modular`, `log_bf_vs_null`) testing:
    1. Modularity ($B > 1$) vs. $B = 1$ homogeneous null;
    2. Purely assortative (planted partition) vs. hierarchical / core–periphery
       (`nested_sbm` / `sbm`);
    3. Whether partial-correlation weights carry information beyond topology.

---

## Milestone 2 (`v0.3.0`) — Differential Co-Expression via Layered Networks

Use `rgraphtool`'s combined `LayeredWeightedBlockState` and layered PP engines
to infer shared gene modules and test statistically for condition/tissue rewiring:

- [x] **Multilayer graph construction & joint fitting (`build_layered_expression_graph()`, `fit_layered_expression_network()`)**:
  - Accept either a single expression object (`matrix` / `SummarizedExperiment` /
    `DGEList`) + a `condition` factor (projecting out nuisance covariates
    cleanly within each condition) or a named list of expression cohorts /
    tissues / treatments.
  - Harmonize shared genes, estimate per-layer networks (`pcor_shrink`,
    `shrink_cov`, or `mdl_cov`), and build an aligned multilayer weighted
    graph (`layer` + `z_pcor` edge properties).
  - Fit joint general layered weighted SBMs
    (`blocks = "general"`, `minimize_nested_layered_blockmodel_dl()` /
    `minimize_layered_blockmodel_dl()`), assortative layered weighted PP
    (`blocks = "modular"`, `minimize_pp_blockmodel_dl(..., layers = ..., weights = ...)`),
    or automatically compare both (`blocks = "auto"`).
- [x] **Global Bayesian rewiring test (`compare_condition_networks()`)**:
  - Wrap `rgraphtool::compare_layered_models()` across
    `edge_covariates`, `independent_layers`, `pp_edge_covariates`, and
    `pp_independent_layers` (both fast MAP and full Bayesian
    `method = "posterior"` evidence).
  - Quantify global support ($\log\text{BF}$, posterior weights) for conserved
    co-expression vs. condition-specific rewiring.
- [x] **Localized rewiring attribution**:
  - `module_rewiring()`: per-module cross-condition edge Jaccard, shared-edge
    weight correlation, density shift, and internal edge fraction.
  - `differential_hubs()`: per-gene $\Delta k_{\text{in}}$, $\Delta k_{\text{total}}$,
    and degree shifts across conditions.
  - `differential_edges()`: classify edges as conserved, gained, lost, rewired,
    or sign-flipped, with Fisher-$z$ differential correlation $p$-values and BH
    FDR (`padj`).

---

## Milestone 3 (`v0.4.0`) — Cross-Validation & Posterior Module Uncertainty

Operationalize out-of-sample predictive validation and full Bayesian partition
uncertainty quantification:

- [x] **Sample-split cross-validation (`cv_expression_network(expr, ..., k = 5L)`)**:
  - Compute held-out GMRF log-likelihood and **held-out node-wise ridge $R^2$**
    across folds without train-test nuisance or scaling leakage.
  - Support automated CV tuning of `density` (for `pcor_shrink`) and `xl1` (for
    `shrink_cov` / `mdl_cov`), eliminating remaining arbitrary tuning knobs.
  - Report cross-fold partition stability (pairwise NMI, ARI, VI) and per-gene
    co-clustering stability.
- [x] **Posterior module sampling & multimodality (`sample_module_posterior(net, nsamples = 100L, ...)`)**:
  - Wrap `rgraphtool::sample_posterior()`, `mode_cluster_state()`,
    `mode_marginals()`, and `mode_consensus()` (plus `bs_samples` from
    `reconstruct_dynamics(nsamples > 0)`).
  - Compute **per-gene posterior membership certainty** (distinguishing core
    module genes from bridge/pleiotropic genes) and flag competing posterior
    modes.

---

## Milestone 4 (`v0.5.0`) — Visualization Suite (`rgraphtool` + `ggplot2`)

Pair `rgraphtool`'s native C++/R graph renderers and interactive HTML5 Canvas
explorers with clean `ggplot2` statistical panels via a unified `plot(net, ...)`
S3 interface:

- [x] **Radial hierarchical edge-bundled SBM (`plot(net, type = "hierarchy")` / `plot_expression_hierarchy()`)**:
  - Wrap `rgraphtool::plot_hierarchy()` (supporting both `pcor_shrink` nested
    states and `mdl_cov`/`shrink_cov` `bs` hierarchies).
  - Color edges by sign of partial correlation (positive vs. negative
    co-expression), color vertices by module, $\log_2\text{FC}$, or trait
    correlation via `rgraphtool::map_colors()`, and label top hub genes or
    enriched pathways around the perimeter.
- [x] **Contracted module meso-graph (`plot(net, type = "blocks")` / `plot_block_network()`)**:
  - Render the coarse-grained $B \times B$ block graph using
    `rgraphtool::sfdp_layout()` + `ggplot_graph()` (node size $\propto$ module
    size, fill = trait correlation or assortativity, edge width $\propto e_{rs}$)
    so networks with $N = 10{,}000+$ genes remain readable.
- [x] **Group-attracted gene network (`plot(net, type = "network")` / `plot_gene_network()`)**:
  - Render whole subnetworks or focused modules using
    `rgraphtool::sfdp_layout(groups = blocks)` + `ggplot_graph()` / `plot_graph()`,
    with `prop_to_size(k_in)` node sizing, `vertex_halo` on hubs/DE genes, and
    `save_graph_plot()` vector/raster export.
- [x] **Posterior certainty pie-chart network (`plot_module_marginals()`)**:
  - Wrap `rgraphtool::plot_marginals()` to draw each gene as a pie chart of
    posterior module probabilities, highlighting core vs. bridge genes.
- [x] **Interactive HTML5 gene neighborhood explorer (`explore_network()`)**:
  - Wrap `rgraphtool::interactive_bfs(..., mode = "html")` to emit a
    self-contained HTML5 Canvas explorer where users click or hover any gene to
    inspect its 1–3 hop co-expression neighborhood and module membership.
- [x] **Statistical & differential co-expression panels**:
  - `plot_module_traits(assoc)`: eigengene–trait correlation heatmap with BH
    significance stars and module sizes.
  - `plot_model_comparison(cmp)`: posterior model weights and $\log\text{BF}$
    comparison chart.
  - `plot_cv(cv_res)`: held-out ridge $R^2$ / NLL and cross-fold NMI stability
    curves across `density` / `xl1`.
  - `plot_rewiring(cond_res)`: condition-by-condition block affinity shifts,
    rewired-edge highlights on radial hierarchies, and differential hub scatter
    plots.
  - `plot_bipartite()` integration for gene $\times$ pathway / TF $\times$
    target block structure.

---

## Milestone 5 (`v0.6.0` / `v1.0.0`) — Enrichment, Preservation, Single-Cell & Interop

- [x] **Zero-dependency module enrichment (`enrich_modules(net, gene_sets)`)**:
      exact hypergeometric over-representation test per module automatically
      using the exact filtered gene set as background universe, plus optional
      `clusterProfiler` / `org.*.eg.db` bridge.
- [x] **Module preservation & cross-cohort replication (`module_preservation(net_ref, expr_test)`)**:
      principled counterpart to WGCNA's `modulePreservation()` combining edge
      Jaccard, hypergeometric overlap, partition NMI/ARI, weight correlation,
      and out-of-sample predictive preservation.
- [x] **Preprocessing & QC guardrails (`prepare_expression()`, `detect_sample_outliers()`)**:
      low-expression screening, optional VST / log-CPM wrapper (`DESeq2` /
      `edgeR` via `Suggests`), robust-PCA sample outlier flagging, and
      nuisance-vs-signal design-matrix collinearity checks.
- [x] **Single-cell & pseudobulk support (`aggregate_pseudobulk()`)**:
      donor $\times$ cell-type aggregation for `SingleCellExperiment` and sparse
      count matrices with minimum-cell filters, feeding cleanly into
      `project_fixed_effects()` and `fit_expression_network()` (including
      `nonparanormal` copula and future `rgraphtool` count-native models).
- [x] **Tidy & Cytoscape interoperability (`as_data_frame()`, `export_cytoscape()`)**:
      tidy gene-level summary tables and GraphML / TSV node+edge exports.
- [x] **Bundled dataset & vignettes**:
      lightweight offline `example_expression` dataset plus vignettes:
      1. *Replacing WGCNA with `gensbm`*
      2. *Automatic Model Selection, Cross-Validation & Posterior Uncertainty*
      3. *Differential Co-Expression Across Conditions with Layered SBMs*

---

## Milestone 6 (`v0.7.0`) — Public Dataset Cache & SBM Polishing

- [x] **Public RNA-seq dataset download, curation & cache pipeline (`R/datasets-cache.R`)**:
      `expression_dataset_catalog()` (58 curated GTEx v8, TCGA, SRA, and
      Expression Atlas cohorts), `download_expression_dataset()`,
      `residualize_expression_dataset()`, `build_expression_cache()`,
      `list_cached_expression()`, and `load_cached_expression()` with
      control filtering, replicate collapsing, CPM/MT screening, study-specific
      covariate curation, VST normalization, rPCA/MAD outlier removal, and
      exact QR projection.
- [x] **SBM partition polishing & simulated annealing (`R/polish.R`)**:
      `polish_network()` supporting `"equilibrate"`, `"anneal"`, `"mcmc"`, and
      multi-start `"restarts"` (with greedy quench and optional coupled
      `joint = TRUE` dynamics refinement), `plot_polish_history()`, and
      integrated `polish` arguments in `fit_expression_network()` and
      `fit_layered_expression_network()`.
