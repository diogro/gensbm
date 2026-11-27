# gensbm: Gene Expression Networks with Stochastic Block Models

`gensbm` provides regime-aware gene co-expression network
reconstruction, Bayesian stochastic block model (SBM) module discovery,
differential co-expression across conditions, and downstream functional
diagnostics built on
[`rgraphtool`](https://github.com/diogro/rgraphtool).

## Installation

\
`# Install rgraphtool first (requires a C++23 toolchain), then gensbm:`\
`# remotes::install_github("diogro/rgraphtool")`\
`remotes``::`[`install_github`](https://remotes.r-lib.org/reference/install_github.html)`(``"diogro/gensbm"``)`

## Quick start

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`# 1. QC screening, outlier check, and exact QR batch projection`\
`prep`` ``<-`` `[`prepare_expression`](https://diogro.github.io/gensbm/reference/prepare_expression.md)`(`\
`  ``example_expression``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  check_design ``=`` ``~`` ``batch`\
`)`\
`qc`` ``<-`` `[`detect_sample_outliers`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)`(``prep``$``expr``)`\
\
`# 2. Network + SBM inference with exact QR nuisance projection`\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``prep``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch`` ``+`` ``condition``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` ``0.025``,`\
`  blocks ``=`` ``"auto"`\
`)`\
\
`# 3. Diagnostics, enrichment, uncertainty & visualization`\
`hubs`` ``<-`` `[`hub_genes`](https://diogro.github.io/gensbm/reference/hub_genes.md)`(``net``, top_n ``=`` ``5L``)`\
`traits`` ``<-`` ``example_expression``$``col_data``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"growth_rate"``, ``"metabolic_score"``, ``"proliferation_index"``,`\
`  ``"inflammation_score"``, ``"stress_index"`\
`)``]`\
`assoc`` ``<-`` `[`correlate_eigengenes`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)`(``net``, traits ``=`` ``traits``)`\
`enr`` ``<-`` `[`enrich_modules`](https://diogro.github.io/gensbm/reference/enrich_modules.md)`(``net``, ``example_expression``$``gene_sets``)`\
\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"hierarchy"``, label_top ``=`` ``8L``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"blocks"``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``assoc``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``enr``)`\
\
`# 4. Differential co-expression across conditions & Cytoscape export`\
`lnet`` ``<-`` `[`fit_layered_expression_network`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)`(`\
`  ``prep``$``expr``,`\
`  condition ``=`` ``"condition"``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch`\
`)`\
`rew`` ``<-`` `[`module_rewiring`](https://diogro.github.io/gensbm/reference/module_rewiring.md)`(``lnet``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``lnet``, type ``=`` ``"rewiring"``)`\
[`export_cytoscape`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)`(``net``, ``"coexpression_net"``, format ``=`` ``"graphml"``)`

All entry points accept plain numeric matrices (`genes x samples`),
`SummarizedExperiment` (including `DESeqTransform` and
`SingleCellExperiment`), and `DGEList` objects.
