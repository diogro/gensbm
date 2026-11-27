# gensbm: Gene Expression Networks with Stochastic Block Models

`gensbm` provides regime-aware gene co-expression network reconstruction,
Bayesian stochastic block model (SBM) module discovery, differential
co-expression across conditions, and downstream functional diagnostics built on
[`rgraphtool`](https://github.com/diogro/rgraphtool).

## Installation

```r
# Install rgraphtool first (requires a C++23 toolchain), then gensbm:
# remotes::install_github("diogro/rgraphtool")
remotes::install_github("diogro/gensbm")
```

## Quick start

```r
library(gensbm)
data(example_expression)

# 1. QC screening, outlier check, and exact QR batch projection
prep <- prepare_expression(
  example_expression$expr,
  col_data = example_expression$col_data,
  check_design = ~ batch
)
qc <- detect_sample_outliers(prep$expr)

# 2. Regime-aware network + two-stage SBM model selection
net <- fit_expression_network(
  prep$expr,
  col_data = example_expression$col_data,
  design = ~ batch,
  blocks = "auto"
)

# 3. Diagnostics, enrichment, uncertainty & visualization
hubs <- hub_genes(net, top_n = 5L)
assoc <- correlate_eigengenes(net, example_expression$col_data[, "trait", drop = FALSE])
enr <- enrich_modules(net, example_expression$gene_sets)

plot(net, type = "hierarchy", label_top = 8L)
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
export_cytoscape(net, "coexpression_net", format = "graphml")
```

All entry points accept plain numeric matrices (`genes x samples`),
`SummarizedExperiment` (including `DESeqTransform` and `SingleCellExperiment`),
and `DGEList` objects.
