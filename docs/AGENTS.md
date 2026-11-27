# Agent & Contributor Guide (gensbm)

Rules, architecture map, and hard-won guardrails for extending `gensbm`
without introducing silent statistical bugs, broken plots, or
`R CMD check` failures.

## 1. Repository Boundary & Dependencies

- **Role**: Transcriptomics and gene-expression network workflow layer
  built on [`rgraphtool`](https://github.com/diogro/rgraphtool). All
  domain-agnostic graph, SBM, MCMC, GMRF, and layout algorithms live in
  `rgraphtool`; `gensbm` adds fixed-effect QR projection,
  RNA-seq/single-cell container adapters, model/regime selection, CV,
  posterior certainty, network DE, CILP, enrichment, preservation, and
  `pkgdown` vignettes.
- **No hard Bioconductor dependencies**: Only `graphics`, `grDevices`,
  `rgraphtool`, `stats`, and `utils` may appear in `DESCRIPTION`
  `Imports`. All Bioconductor and visualization packages
  (`SummarizedExperiment`, `DESeq2`, `edgeR`, `recount3`,
  `ExpressionAtlas`, `rrcov`, `AnnotationDbi`, `org.Hs.eg.db`,
  `corpcor`, `ggplot2`) must stay in `Suggests` behind explicit
  [`requireNamespace(..., quietly = TRUE)`](https://rdrr.io/r/base/ns-load.html)
  checks and fallbacks.
- **Do not commit or push automatically** unless explicitly requested by
  the user.

## 2. Module Map (`R/`)

- `R/containers.R`: `.extract_expr_input()`, `.build_design_matrix()`,
  `.transform_rows()` (`matrix`, `SummarizedExperiment`, `DGEList`,
  `gensbm_dataset`).
- `R/preprocess.R` & `R/qc-pseudobulk.R`:
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md),
  [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md),
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md),
  [`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md),
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md).
- `R/network.R` & `R/compare.R`:
  [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md),
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
  [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md),
  [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md).
- `R/layered.R`:
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md),
  [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md),
  [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md),
  [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md),
  [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md),
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md).
- `R/cv.R`, `R/posterior.R`, `R/polish.R`:
  [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md),
  [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md),
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).
- `R/modules.R` & `R/assortativity.R`:
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md),
  [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md),
  [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md),
  [`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md),
  [`plot_block_assortativity()`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md).
- `R/de.R` & `R/cilp.R`:
  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md),
  [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md),
  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
  [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md),
  [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md),
  [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md),
  [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
  [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md),
  [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md).
- `R/enrichment.R`, `R/preservation.R`, `R/export.R`,
  `R/datasets-cache.R`:
  [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md),
  [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md),
  [`as_data_frame()`](https://diogro.github.io/gensbm/reference/as_data_frame.md),
  [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md),
  public RNA-seq dataset cache pipeline.
- `R/plot-network.R`, `R/plot-diagnostics.R`, `R/data.R`: S3 plot
  methods and offline benchmark datasets (`example_expression`,
  `tcga_brca_example`).

## 3. Critical Pitfalls & Invariants Checklist

1.  **Canonical edge ordering in `rgraphtool`**:
    [`rgraphtool::graph_add_edges()`](https://diogro.github.io/rgraphtool/reference/graph.html)
    reorders edges canonically by `(source, target)` inside Boost
    adjacency lists and permutes stored edge properties to match. Never
    compare `rgraphtool::assortativity(..., weights = w_raw)` against a
    raw unsorted edge-weight vector; pass `weights = "weight"` (property
    name) or read `rgraphtool::graph_edge_property(g, "weight")`.
2.  **Vertex index vs. unique-block index**:
    `.resolve_partition_labels()` returns `part$index` of length `N`
    (vertices in `1..B`) and `part$block` / `part$module` of length `B`.
    Always index unique block tables with `part$block[idx_b[u]]`, never
    `part$block[u]`.
3.  **Multi-plot chunks inside
    `if (requireNamespace("ggplot2", ...)) { ... }`**: Inside `{ ... }`,
    R only returns and auto-prints the **last** expression, so earlier
    `ggplot()` calls silently vanish in `knitr` / `pkgdown` HTML. Put
    each plot in its own named chunk, or wrap every plot inside the `if`
    block with an explicit `print(...)`.
4.  **ggplot2 typography, legends, and NSE checks**:
    - Initialize every data-frame column symbol referenced inside
      `aes()` to `NULL` right before `ggplot()` (e.g.,
      `x <- y <- grp <- NULL`) so `R CMD check` never flags
      `no visible binding for global variable`.
    - Use `plot.title.position = "plot"` and keep subtitles compact
      (`size = 9.5`) so titles/subtitles do not clip on narrow heatmaps
      or panels.
    - Use `drop = TRUE` on discrete role/status scales so unused
      categories do not clutter the legend.
    - Avoid Cairo `expression(log[2](omega))` in small legend titles
      (glyph overlap risk); prefer clean ASCII/Unicode strings such as
      `"log2\naffinity"`.
    - Give diverging lollipop charts extra horizontal expansion (e.g.
      `expand = expansion(mult = c(0.32, 0.32))`) when annotating effect
      sizes and stars outside endpoints.
    - For finite-log metrics (`log2_affinity`), replace `-Inf` with a
      display floor before `ggplot()` so rows are never dropped.
5.  **Contrast & predictor name matching on `col_data`**: Never scan
    `names(col_data)` in raw order with `startsWith(contrast, col)`:
    columns like `sample` will falsely shadow `sample_type`! Always
    intersect with `all.vars(formula)` first and sort candidates by
    [`nchar()`](https://rdrr.io/r/base/nchar.html) descending.
6.  **GMRF simulation hygiene**: When constructing synthetic precision
    matrices `Om`, zero the diagonal first before computing
    `diag(Om) <- rowSums(abs(Om)) + margin`; adding to an existing
    identity diagonal inflates `diag(Om)` by +1 and weakens partial
    correlations.
7.  **CILP mean/variance confounding**: Always keep
    `adjust_marginal = TRUE` or pass `strata = "<condition>"` when
    testing binary/categorical perturbations with
    [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
    /
    [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md),
    and compute vectorized `HC3` SEs rather than assuming homoscedastic
    OLS variance on product outcomes \\(z\_{ik} z\_{jk}\\).
8.  **SBM label reproducibility & prose**: Numerical SBM block IDs
    (`M1`, `M2`, …) can permute across platforms/runs. Set
    [`set.seed()`](https://rdrr.io/r/base/Random.html) before
    [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
    in vignettes and describe results using pathway/biological names or
    computed summaries rather than hardcoding brittle arbitrary block
    IDs.
9.  **Build, check, and site cleanups**:
    - Run
      [`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html)
      twice when introducing new cross-referenced topics so all
      `\link{}` targets resolve cleanly.
    - Register every new exported function, dataset, and vignette in
      `_pkgdown.yml`.
    - Run `R CMD build` / `R CMD check --no-manual` inside a temporary
      directory in `/tmp`, then `cd` back to the package root **before**
      `rm -rf` on `/tmp` so subsequent commands do not fail with
      `getcwd()` errors.
    - Add non-package root markdown docs (`AGENTS.md`, `DEVELOPMENT.md`,
      `ROADMAP.md`) to `.Rbuildignore`.
    - Visually inspect newly generated PNGs under
      `docs/articles/*_files/figure-html/` and `docs/reference/` after
      rebuilding the site.
