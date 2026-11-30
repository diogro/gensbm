# gensbm: Gene Expression Networks with Stochastic Block Models

`gensbm` reconstructs gene co-expression networks, with the estimator
chosen from the sample size, finds modules with Bayesian stochastic
block models (SBMs), tests for differential co-expression and
network-informed differential expression across conditions, and
describes the modules (hub genes, eigengenes, enrichment). It is built
on [`rgraphtool`](https://github.com/diogro/rgraphtool).

It answers two questions about co-expression:

- **Which genes are directly linked?**
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  builds a sparse network from partial correlations and finds its
  blocks.
- **Which genes co-vary, whatever the cause?**
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  finds modules and programs of co-varying genes directly from
  correlations, with no network and no threshold. These are
  co-expression modules in the usual sense, which partial correlations
  largely miss. See the [Functional
  modules](https://diogro.github.io/gensbm/articles/functional-modules.html)
  article.
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  finds one set of modules for several conditions, with a loading per
  gene and condition, so that conditions can be compared on the same
  modules.

## Installation

``` r

# Install rgraphtool first (requires a C++23 toolchain), then gensbm:
# remotes::install_github("diogro/rgraphtool")
remotes::install_github("diogro/gensbm")
```

Optional packages:

- `ggplot2`, for the `ggplot2` versions of the plots. Without it every
  plot is drawn with base graphics (`engine = "base"` forces that).
- `SummarizedExperiment` and `edgeR`, for those containers.
- `DESeq2` (VST) and `rrcov` (robust outlier detection), for
  normalization and QC.
- `recount3`, `ExpressionAtlas`, `AnnotationDbi` and `org.Hs.eg.db`, for
  the public dataset cache.
- `AnnotationDbi`, `GO.db` and an organism annotation package such as
  `org.Hs.eg.db`, for Gene Ontology sets with
  [`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md).

## Quick start

``` r

library(gensbm)
data(example_expression)

# 1. QC screening, outlier check, and exact QR batch projection
prep <- prepare_expression(
  example_expression$expr,
  col_data = example_expression$col_data,
  check_design = ~ batch
)
qc <- detect_sample_outliers(prep$expr)

# 2. Network + SBM inference with exact QR nuisance projection
net <- fit_expression_network(
  prep$expr,
  col_data = example_expression$col_data,
  design = ~ batch,
  method = "pcor_shrink",
  density = 0.025,
  blocks = "auto"
)

# 3. Diagnostics, enrichment, uncertainty & visualization
hubs <- hub_genes(net, top_n = 5L)
traits <- example_expression$col_data[, c(
  "growth_rate", "metabolic_score", "proliferation_index",
  "inflammation_score", "stress_index"
)]
assoc <- correlate_eigengenes(net, traits = traits)
enr <- enrich_modules(net, example_expression$gene_sets)

plot(net, type = "hierarchy", label_top = 8L, arc_level = 0L)
plot(net, type = "blocks")
plot(assoc)
plot(enr)

# 4. Differential co-expression across conditions & Cytoscape export
lnet <- fit_layered_expression_network(
  prep$expr,
  condition = "condition",
  col_data = example_expression$col_data,
  design = ~ batch
)
rew <- module_rewiring(lnet)
plot(lnet, type = "rewiring")
export_cytoscape(net, file.path(tempdir(), "coexpression_net"), format = "graphml")
```

All entry points accept plain numeric matrices (`genes x samples`),
`SummarizedExperiment` (including `DESeqTransform` and
`SingleCellExperiment`), and `DGEList` objects. See the [Get
started](https://diogro.github.io/gensbm/articles/gensbm.html) article.

## Good practice

- **Normalize first.** The network and DE models assume log-scale
  expression, such as VST or log-CPM, and warn when the input looks like
  raw counts.
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  can normalize the data.
- **Put nuisance covariates in `design`.** They are projected out
  exactly before inference. Module eigengenes are computed on the same
  residuals, so they carry no batch signal; use `eigengenes = "raw"` to
  keep it. Do not put the variable you want to study in `design`:
  projecting it out also removes it from the eigengenes.
- **Sample metadata are matched by name.** `col_data` rows are aligned
  to `colnames(expr)`, and mismatched names are an error.
- **Module numbers are arbitrary.** Block IDs can change between runs
  and platforms. Call [`set.seed()`](https://rdrr.io/r/base/Random.html)
  before fitting, and refer to modules by their genes, enrichment or
  hubs.
- **Differential tests use permutations.**
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md),
  [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md)
  and
  [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
  calibrate against condition-label permutations (`n_perm`, default
  200). Speed them up with threads, via
  [`rgraphtool::rgraphtool_set_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.html)
  or the `nthreads` arguments.
- **CILP needs stratification for categorical contrasts.** Keep
  `adjust_marginal = TRUE` or pass `strata` so that changes in mean or
  variance are not read as changes in coordination. Paired or repeated
  samples, such as tumour/normal pairs from one donor, are treated as
  independent.
- **Multiple starts in parallel.** SBM fits keep the best of `nruns`
  starts (default 5). Run them in parallel with `cores = 4` (or
  `options(gensbm.cores = 4)`); results are identical for any `cores`.
  Total CPU use is `cores` x `nthreads`.
- **Large networks.** Partial correlations are computed without dense
  gene x gene matrices, so 20,000 genes do not need much memory. Keep
  `density` at an average degree of a few tens of edges per gene.
