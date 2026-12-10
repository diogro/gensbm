# Agent & Contributor Rules (gensbm)

Rules and invariants for changing `gensbm` without introducing silent
statistical bugs. This file says *what must stay true*. How to build,
test, check and release is in
[`DEVELOPMENT.md`](https://diogro.github.io/gensbm/DEVELOPMENT.md).
Advice for people *using* the package belongs in the README, the
vignettes and the roxygen docs, not here.

## 1. Scope and dependencies

- **Package boundary.** `gensbm` is the gene-expression layer on top of
  [`rgraphtool`](https://github.com/diogro/rgraphtool). Domain-agnostic
  graph, SBM, MCMC, GMRF, shrinkage and layout algorithms belong in
  `rgraphtool`. `gensbm` adds:
  - expression containers, design projection, and preprocessing / QC
  - estimator and model selection, CV, and posterior certainty
  - differential co-expression and network DE
  - CILP, enrichment and preservation
  - plots, datasets and vignettes

  If a helper does not depend on genes or samples, consider putting it
  upstream.
- **Imports.** Only `graphics`, `grDevices`, `rgraphtool`, `stats`,
  `tools` and `utils` may appear in `Imports`. For parallel starts use
  [`rgraphtool::parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.html)
  (it handles seeds, forked workers and re-attaching graphs to returned
  states) rather than calling `parallel` directly. Bioconductor and
  plotting packages (`SummarizedExperiment`, `DESeq2`, `edgeR`,
  `recount3`, `ExpressionAtlas`, `rrcov`, `AnnotationDbi`,
  `org.Hs.eg.db`, `GO.db`, `ggplot2`) stay in `Suggests`, used behind
  [`requireNamespace(..., quietly = TRUE)`](https://rdrr.io/r/base/ns-load.html).
- **Silent fallbacks.** When a Suggests package is missing, either stop
  or warn. Never change method silently.
- **Version.** Bump the `rgraphtool (>= x.y.z)` requirement whenever
  gensbm starts using a newer rgraphtool API.
- **Git.** Do not commit or push unless the user asks.

## 2. Module map (`R/`)

- `containers.R`: input extraction and validation. Covers sample
  alignment (`.align_metadata_to_samples()`), design matrices,
  count-like and zero-variance guards, and the shared residual helper
  `.residualize()`.
- `preprocess.R`, `qc-pseudobulk.R`:
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md),
  [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md),
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md),
  [`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md),
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md).
- `counts.R`:
  [`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md),
  the negative binomial deviance residuals behind
  `normalize = "deviance"`, and
  [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
  with the noise filter.
- `network.R`, `compare.R`, `weight-models.R`:
  [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md),
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
  [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md),
  [`compare_expression_weights()`](https://diogro.github.io/gensbm/reference/compare_expression_weights.md),
  and the edge-weight models of the SBM.
- `layered.R`:
  - building:
    [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md),
    [`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md),
    [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
  - permutation-calibrated tests:
    [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md),
    [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md),
    [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
- `functional.R`:
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  (one set of modules for several conditions, described per condition),
  [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
  (permutation test of the modularity difference between conditions) and
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md),
  modules and programs from the nested block-factor model
  ([`rgraphtool::sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.html)),
  with robustness between chains.
- `cv.R`, `posterior.R`, `polish.R`:
  [`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md),
  [`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md),
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).
- `modules.R`, `assortativity.R`: eigengenes, hub genes, trait
  correlation, vectorised vertex strengths and neighbour lists, and
  block assortativity.
- `de.R`, `cilp.R`:
  - DE:
    [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md),
    [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md),
    [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
    [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
  - CILP:
    [`cilp_products()`](https://diogro.github.io/gensbm/reference/cilp_products.md),
    [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
    [`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
  - plots:
    [`plot_network_de()`](https://diogro.github.io/gensbm/reference/plot_network_de.md),
    [`plot_cilp()`](https://diogro.github.io/gensbm/reference/plot_cilp.md)
- `enrichment.R`, `preservation.R`, `export.R`, `datasets-cache.R`:
  enrichment, preservation, export, and the public dataset cache.
- `plot-network.R`, `plot-diagnostics.R`, `plot-base.R`, `data.R`: S3
  plot methods, the base-graphics versions of the figures with the
  helpers both engines share, and the bundled datasets.

## 3. Statistical invariants

1.  **One residual representation.** Use `.residualize()`, which returns
    three forms:

    - `Z` (`N x df`, orthonormal basis): for exact likelihoods and Gram
      statistics.
    - `R` (`N x M`, scaled, sample space): for shrinkage and partial
      correlations.
    - `E` (`N x M`, unscaled): for eigengenes and variance ranking.

    Never centre, rank or z-score the columns of `Z`. They are rotated
    coordinates, and doing so makes results depend on the arbitrary
    basis `Q`. Apply rank transforms before projecting. Without a
    design, an intercept is projected out (`df_resid = M - 1`).

2.  **No `N x N` matrices in R.** Use
    [`rgraphtool::shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.html)
    with `top_k` or `pairs`, and use `matrix = TRUE` only for small `N`.
    One dense double matrix at 20k genes is 3.2 GB.

3.  **Graph edge order.**
    [`rgraphtool::graph_add_edges()`](https://diogro.github.io/rgraphtool/reference/graph.html)
    stores edges in source-major order (insertion order within a source,
    orientation as given) and permutes edge properties to match.

    - Positions change after every `graph_add_edges()` call.
    - Never pair a graph with a weight vector built in another order, or
      before the last add.
    - Attach values as edge properties and read them back with
      `graph_edge_property()`, or realign with
      `.align_edge_weights_to_graph()`.
    - `network$edges` is *not* in graph order.

4.  **Vertex index vs block index.** `.resolve_partition_labels()`
    returns `index` (length `N`, values in `1..B`) and `block` /
    `module` (length `B`). Index block tables with
    `part$block[part$index[u]]`, never with `part$block[u]`.

5.  **Contrasts.** Resolve contrasts only through
    `.resolve_contrast_vector()`.

    - Map a variable name to its columns via the `model.matrix` `assign`
      attribute, never by prefix matching (a prefix match lets
      `"sample"` capture `"sample_typetumor"`).
    - Evaluate level contrasts on the full `col_data`, not on a two-row
      copy.

6.  **Sample alignment.** Align every per-sample table (`col_data`,
    metadata, traits) to `colnames(expr)` with
    `.align_metadata_to_samples()`. Never overwrite row names to make
    them match.

7.  **Permutation nulls must replay selection.** Edges compared between
    conditions were selected for being large in one layer, and a null
    that ignores this is badly anti-conservative (about 45% of null
    edges reached p \< 0.05). Inside every permutation:

    - permute condition labels over the pooled per-layer residuals
    - use one shared shrinkage intensity
    - rerun the same thresholding

    Before relying on any new test, check it with a script in
    `tools/calibration/`.

8.  **Shrinkage needs every variance term.** Shrinking towards an
    estimated mean adds that mean’s sampling variance to the posterior.
    Without it, `block_eb` lfsr collapsed to about 0 whenever tau^2 = 0.

9.  **CILP.**

    - Use vectorised HC3 standard errors on the products.
    - Standardize within strata: a stratum smaller than 3 samples is an
      error, never zero-filled.
    - Classify directions by
      `coherence_shift = estimate * sign(mean_product)`, not by the sign
      of the slope.

10. **Multiple testing.** Fix the test family before any
    result-dependent filtering. For example, enrichment adjusts over
    every (module, set) pair, then filters on `min_overlap`.

11. **Per-condition gene sets.** In a layered graph built with
    `genes = "union"`, layer `l`’s residual rows are the genes
    `.layer_gene_index(lg, l)`, not `lg$genes`. Never index a layer’s
    residuals by graph vertex.

    - Compare conditions only through `.shared_view()`, which
      re-estimates the compared layers on their shared genes. Partial
      correlations condition on the whole gene set, so different sets
      shift them even without rewiring.
    - Edges of genes measured in only one condition are reported, never
      tested.

12. **Compare weight models only on the same data.** Description lengths
    of different edge-weight models are comparable only when each
    encodes every weight in full. For example, a magnitude model must
    also code the signs (`.weight_model_offset()` in
    `R/weight-models.R`).

13. **Modularity must beat noise, not just one block.** A
    description-length gain over a single block is not evidence of
    modules by itself: misfitting weight models and low-dimensional
    residuals both produce gains on pure noise.

    - Weight models must fit the weights’ overall distribution (the
      excess \|z\| over the threshold is exponential, not normal), so
      that blocks gain only from differences between block pairs.
    - When genes far outnumber residual df, compare against matched
      noise (`null_reps`).
    - Check any new weight model or estimator on pure noise at several
      df before relying on it.

14. **Synthetic GMRFs in tests.** Build the off-diagonal of `Om` first,
    then set `diag(Om) <- rowSums(abs(Om)) + margin`. Adding to an
    existing identity diagonal inflates it and weakens partial
    correlations.

15. **Never test on the samples that selected the edges.** An edge kept
    for its large partial correlation has an inflated coefficient in the
    same samples.
    [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
    conditioned on such edges, and genes with no direct effect next to a
    strongly changed gene reached p \< 0.05 about 20% of the time. Any
    test that conditions on, or regresses on, selected edges must
    cross-fit (select on some samples, test on the others) or replay the
    selection in its null, and be checked with a script in
    `tools/calibration/`.

16. **Counts.** Counting noise is larger in shallow samples and
    low-count genes, and only that noise is noise: biological dispersion
    is signal.

    - Standardize every observation by its own variance
      (`normalize = "deviance"`). Log transforms of low counts with
      unequal depths gave modules on pure noise, and regressing out log
      depth did not remove them.
    - Estimate size factors from every counted gene, before choosing
      genes. Size factors from the genes of a few modules absorb their
      signal.
    - Counts must be read counts at the real depth, never counts
      rescaled to a common library size.
    - Check any change to count normalization with
      `tools/calibration/calib-count-transform.R`, in the bulk and the
      pseudobulk profile and on the noise scenarios.
    - A gene whose variation is no more than counting noise explains has
      no recoverable co-expression, but a module model still assigns it.
      The noise filter (`max_noise_padj`, from
      [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md))
      drops such genes, and must always report how many and why
      (`.noise_filter()`). The reliability table keeps the dropped
      genes: they are part of the enrichment background.
    - The reliability test takes size factors as exact, so it is liberal
      for high-count genes. Use it to drop noise, never as evidence that
      a gene varies. Check changes with
      `tools/calibration/calib-count-reliability.R`.
    - Score agreement between partitions with a chance-corrected measure
      (adjusted Rand index). NMI among 170 genes in about 45 groups was
      0.38 for pure noise. And compare any agreement between sample
      halves against matched noise: artefacts tied to a gene’s
      expression level reproduce in any set of samples.
    - Conditions compared on counts must have the same depth. A
      shallower condition has weaker correlations with no change in
      biology, and permuting condition labels does not replay it: with
      one condition at a quarter of the depth,
      [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
      rejected a true null in 85% of datasets, with or without the noise
      filter.
      [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
      kept its level.
      [`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)
      thins the deeper condition and restores the level; any new test
      comparing co-expression between conditions must be checked at
      unequal depth, with and without it. The noise filter applied per
      condition did not change the level of either test at equal depth.
      Check with `tools/calibration/calib-count-layered.R`.
    - A gene dropped by the noise filter in one condition could not be
      told from noise there. Never read that as lost co-expression:
      report it (`.report_gene_sets()`), and compare on the genes kept
      in every compared condition.

## 4. Plot and vignette conventions

- Every figure has a `ggplot2` and a base R version, chosen by `engine`
  (`.plot_engine()`; `"auto"` prefers `ggplot2` when installed). Prepare
  the data once and hand the same numbers to both. Base versions restore
  [`par()`](https://rdrr.io/r/graphics/par.html) on exit and return the
  plotted data invisibly.

- Diverging colour scales are negative red, positive blue, everywhere
  (`.diverging_cols()`, `.gg_fill_diverging()`,
  `.gg_colour_diverging()`).

- Inside `if (requireNamespace("ggplot2", ...)) { ... }` only the last
  expression auto-prints. Put each plot in its own chunk or wrap it in
  [`print()`](https://rdrr.io/r/base/print.html).

- Set every column symbol used in `aes()` to `NULL` just before
  `ggplot()` (e.g. `x <- y <- grp <- NULL`) so `R CMD check` finds no
  undefined globals.

- Titles and legends:

  - Use `plot.title.position = "plot"` with compact subtitles
    (`size = 9.5`).
  - Use `drop = TRUE` on discrete status scales.
  - Use plain-string legend titles instead of
    [`expression()`](https://rdrr.io/r/base/expression.html).

- Replace `-Inf` in finite-log metrics with a display floor before
  plotting.

- SBM block IDs can permute across platforms and runs. Set
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before fits in
  vignettes, and describe results with computed summaries or biological
  names rather than hard-coded IDs.
