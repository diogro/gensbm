# gensbm: Gene Expression Networks with Stochastic Block Models

`gensbm` provides regime-aware gene co-expression network reconstruction,
Bayesian stochastic block model (SBM) module discovery, and module-level
downstream diagnostics built on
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

# 1. Remove nuisance covariates via exact QR orthogonal projection
proj <- project_fixed_effects(expr, ~ batch + sex, col_data = sample_meta)

# 2. Optional design-aware gene filtering
flt <- filter_expression_genes(expr, col_data = sample_meta,
                               nuisance = ~ batch, signal = ~ condition,
                               top_n = 1000L)

# 3. Regime-aware network + SBM inference (auto-selects method by df_resid)
net <- fit_expression_network(flt$expr, col_data = sample_meta,
                              design = ~ batch)

# 4. Module eigengenes, hub genes, and trait associations
hubs <- hub_genes(net, top_n = 5L)
assoc <- correlate_eigengenes(net, traits = sample_meta[, c("age", "trait")])
```

`fit_expression_network()`, `project_fixed_effects()`, `filter_expression_genes()`,
and `module_eigengenes()` accept plain numeric matrices (`genes x samples`),
`SummarizedExperiment` (including `DESeqTransform`), and `DGEList` objects.
