# Replacing WGCNA with gensbm

`gensbm` replaces ad-hoc WGCNA heuristics (arbitrary soft-thresholding
powers \\(\beta\\), topological overlap transformations, and dynamic
tree-cut heights) with Gaussian graphical model reconstruction and
Bayesian Minimum Description Length (MDL) stochastic block models (SBMs)
built on `rgraphtool`.

## 1. Load data & screen quality

The bundled `example_expression` dataset contains 60 genes across 60
samples with two conditions (`control`, `treated`), a technical `batch`
covariate, a sample `trait`, and six pathway gene sets.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`prep`` ``<-`` `[`prepare_expression`](https://diogro.github.io/gensbm/reference/prepare_expression.md)`(`\
`  ``example_expression``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  check_design ``=`` ``~`` ``batch`\
`)`\
`prep`\
`#> <gensbm_prepared: 60 / 60 genes kept (0 removed), 60 samples, normalize = 'none'>`\
`#>   design check: rank 2 / 2 (df_resid = 58, kappa = 2.5)`\
\
`qc`` ``<-`` `[`detect_sample_outliers`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)`(``prep``$``expr``)`\
`qc`\
`#> <gensbm_outliers: 60 samples tested, 0 flagged (|z| > 3.50)>`

We can also run design-aware ANOVA gene filtering
([`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md))
or project nuisance covariates directly inside
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md).

## 2. Exact QR batch projection & network inference

Because `df_resid` after removing `~ batch` is `46 < 80`,
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
automatically selects shrinkage partial correlations (`"pcor_shrink"`)
paired with two-stage SBM / planted-partition model selection
(`blocks = "auto"`):

\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``prep``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch`` ``+`` ``condition``,`\
`  blocks ``=`` ``"auto"``,`\
`  density ``=`` ``0.06`\
`)`\
`net`\
`#> <gensbm_network (pcor_shrink, pp): 60 genes, 106 edges, B0 = 3, df_resid = 57, DL = 286.58>`

## 3. Radial hierarchy & module meso-graph

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"hierarchy"``, label_top ``=`` ``8L``)`

![](replacing-wgcna_files/figure-html/plots-1.png)

\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"blocks"``)`\
`}`

![](replacing-wgcna_files/figure-html/plots-2.png)

## 4. Hub genes, eigengene-trait associations & functional enrichment

\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`hub_genes`](https://diogro.github.io/gensbm/reference/hub_genes.md)`(``net``, top_n ``=`` ``3L``)``)`\
`#>   gene block      k_in     k_out   k_total k_in_frac deg_in deg_total`\
`#> 1  G03     1 0.4634672 0.0000000 0.4634672         1      5         5`\
`#> 2  G02     1 0.4199487 0.0000000 0.4199487         1      4         4`\
`#> 3  G12     1 0.4186468 0.0000000 0.4186468         1      5         5`\
`#> 4  G15     2 0.0000000 0.2746244 0.2746244         0      0         3`\
`#> 5  G20     2 0.0000000 0.2772243 0.2772243         0      0         3`\
`#> 6  G39     2 0.0000000 0.3215473 0.3215473         0      0         3`\
\
`assoc`` ``<-`` `[`correlate_eigengenes`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)`(`\
`  ``net``,`\
`  traits ``=`` ``example_expression``$``col_data``[``, ``"trait"``, drop ``=`` ``FALSE``]`\
`)`\
`assoc`\
`#> <gensbm_eigengene_traits (pearson): 3 modules x 1 traits (0 pairs with BH padj <= 0.05)>`\
`#>  module trait         cor    pvalue      padj n_obs`\
`#>     ME1 trait -0.17654794 0.1772105 0.5316316    60`\
`#>     ME3 trait -0.08193383 0.5337093 0.5917726    60`\
`#>     ME2 trait  0.07063129 0.5917726 0.5917726    60`\
\
`enr`` ``<-`` `[`enrich_modules`](https://diogro.github.io/gensbm/reference/enrich_modules.md)`(``net``, ``example_expression``$``gene_sets``)`\
`enr`\
`#> <gensbm_enrichment: 15 tested pairs across 3 modules & 6 gene sets (universe = 60, 1 with padj <= 0.05)>`\
`#>  module           term overlap module_size set_size fold_enrichment   pvalue`\
`#>      M1     Pathway_M1      17          34       18            1.67 0.000068`\
`#>      M3     Pathway_M3       9          17       18            1.76 0.018300`\
`#>      M2     Pathway_M3       5           9       18            1.85 0.081300`\
`#>      M3     Pathway_M2       7          17       18            1.37 0.190000`\
`#>      M3 Pathway_Noise1       4          17       10            1.41 0.295000`\
`#>      M3 Pathway_Noise2       4          17       10            1.41 0.295000`\
`#>      M1   Pathway_Core       9          34       12            1.32 0.134000`\
`#>      M3   Pathway_Core       3          17       12            0.88 0.733000`\
`#>      padj`\
`#>  0.000408`\
`#>  0.091700`\
`#>  0.325000`\
`#>  0.369000`\
`#>  0.369000`\
`#>  0.369000`\
`#>  0.401000`\
`#>  0.733000`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``assoc``)`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``enr``)`\
`}`

![](replacing-wgcna_files/figure-html/downstream-1.png)

## 5. Tidy tables & Cytoscape export

\
`mod_tbl`` ``<-`` `[`as_data_frame`](https://diogro.github.io/gensbm/reference/as_data_frame.md)`(``net``, what ``=`` ``"modules"``)`\
`mod_tbl`\
`#>   block module size edges_in edges_incident assortativity top_hub       pve`\
`#> 1     1     M1   34       47             74     0.6351351     G03 0.2526699`\
`#> 2     2     M2    9        0             29     0.0000000     G15 0.2298541`\
`#> 3     3     M3   17       13             49     0.2653061     G38 0.2452223`\
\
`tmp_prefix`` ``<-`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"gensbm_wgcna_"``)`\
[`export_cytoscape`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)`(``net``, ``tmp_prefix``, format ``=`` ``"graphml"``)`
