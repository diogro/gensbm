# Replacing WGCNA with gensbm

`gensbm` replaces ad-hoc WGCNA heuristics (arbitrary soft-thresholding
powers \\(\beta\\), topological overlap transformations, and dynamic
tree-cut heights) with Gaussian graphical model reconstruction and
Bayesian Minimum Description Length (MDL) stochastic block models (SBMs)
built on `rgraphtool`.

## 1. Load data & screen quality

The bundled `example_expression` dataset contains 120 named genes
measured across 240 samples spanning two conditions (`control`,
`treated`), three technical batches (`Batch1`, `Batch2`, `Batch3`), five
clinical/physiological traits, and eight pathway gene sets covering five
biological modules plus six pleiotropic bridge TFs.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`prep`` ``<-`` `[`prepare_expression`](https://diogro.github.io/gensbm/reference/prepare_expression.md)`(`\
`  ``example_expression``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  check_design ``=`` ``~`` ``batch`` ``+`` ``condition`\
`)`\
`prep`\
`#> <gensbm_prepared: 120 / 120 genes kept (0 removed), 240 samples, normalize = 'none'>`\
`#>   design check: rank 4 / 4 (df_resid = 236, kappa = 3.6)`\
\
`qc`` ``<-`` `[`detect_sample_outliers`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)`(``prep``$``expr``)`\
`qc`\
`#> <gensbm_outliers: 240 samples tested, 0 flagged (|z| > 3.50)>`

## 2. Exact QR batch projection & network inference

We project out `~ batch + condition` orthogonally with
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
inside
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
(`df_resid = 236`), reconstructing the sparse partial-correlation
network and letting two-stage model selection choose the best community
representation (`blocks = "auto"`):

\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``prep``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch`` ``+`` ``condition``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  blocks ``=`` ``"auto"``,`\
`  density ``=`` ``0.025`\
`)`\
`net`\
`#> <gensbm_network (pcor_shrink, sbm_flat): 120 genes, 178 edges, B0 = 5, df_resid = 236, DL = 602.29>`

Notice that `gensbm` cleanly recovers the five biological co-expression
modules along with module eigengenes and intramodular hub rankings.

## 3. Radial hierarchy & module meso-graph

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"hierarchy"``, label_top ``=`` ``10L``)`

![](replacing-wgcna_files/figure-html/plots-1.png)

\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``net``, type ``=`` ``"blocks"``)`\
`}`

![](replacing-wgcna_files/figure-html/plots-2.png)

## 4. Per-block assortativity & mixing structure

[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
decomposes global Newman categorical assortativity (\\(r\\)) and
modularity (\\(Q\\)) across individual modules, testing each block
against a degree-preserving configuration null model and classifying its
structural role (`"assortative"`, `"neutral"`, `"disassortative"`, or
`"isolated"`):

\
`ba`` ``<-`` `[`block_assortativity`](https://diogro.github.io/gensbm/reference/block_assortativity.md)`(``net``)`\
`ba`\
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 178>`\
`#>   Global Newman r = 0.540 | Modularity Q = 0.428 | Internal stubs = 63.5%`\
`#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated`\
`#>  module size edges_in edges_out stub_frac assort affinity     padj        role`\
`#>      M5   24       31        10     0.861  0.826     4.26 8.26e-28 assortative`\
`#>      M3   23       25        10     0.833  0.800     4.94 1.69e-26 assortative`\
`#>      M1   23       22        12     0.786  0.746     4.99 2.01e-23 assortative`\
`#>      M4   24       16        43     0.427  0.274     2.03 2.76e-04 assortative`\
`#>      M2   26       19        55     0.409  0.199     1.56 6.94e-03 assortative`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_block_assortativity`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)`(``ba``, type ``=`` ``"profile"``)`\
`}`

![](replacing-wgcna_files/figure-html/assortativity-profile-1.png)

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_block_assortativity`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)`(``ba``, type ``=`` ``"mixing"``)`\
`}`

![](replacing-wgcna_files/figure-html/assortativity-mixing-1.png)

## 5. Hub genes, eigengene-trait associations & functional enrichment

\
`hubs`` ``<-`` `[`hub_genes`](https://diogro.github.io/gensbm/reference/hub_genes.md)`(``net``, top_n ``=`` ``3L``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``hubs``, ``10L``)`\
`#>      gene block      k_in     k_out   k_total k_in_frac deg_in deg_total`\
`#> 1    CDK6     1 0.7874123 0.0000000 0.7874123 1.0000000      3         3`\
`#> 2    CDK8     1 0.7415399 0.0000000 0.7415399 1.0000000      3         3`\
`#> 3    CDK7     1 0.6740640 0.0000000 0.6740640 1.0000000      2         2`\
`#> 4  HSP70A     2 0.6137450 0.0000000 0.6137450 1.0000000      3         3`\
`#> 5    TP53     2 0.4957438 0.1346043 0.6303480 0.7864604      4         5`\
`#> 6   HSF1A     2 0.4589401 0.3308182 0.7897583 0.5811147      3         5`\
`#> 7    RPL8     3 0.7033920 0.0000000 0.7033920 1.0000000      3         3`\
`#> 8    RPL6     3 0.7024785 0.1184060 0.8208845 0.8557580      3         4`\
`#> 9    RPS6     3 0.6917487 0.1346209 0.8263696 0.8370936      2         3`\
`#> 10  HSF1G     4 0.5317871 0.0000000 0.5317871 1.0000000      2         2`\
\
`traits`` ``<-`` ``example_expression``$``col_data``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"growth_rate"``, ``"metabolic_score"``, ``"proliferation_index"``,`\
`  ``"inflammation_score"``, ``"stress_index"`\
`)``]`\
`assoc`` ``<-`` `[`correlate_eigengenes`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)`(``net``, traits ``=`` ``traits``)`\
`assoc`\
`#> <gensbm_eigengene_traits (pearson): 5 modules x 5 traits (4 pairs with BH padj <= 0.05)>`\
`#>  module               trait       cor       pvalue         padj n_obs`\
`#>     ME3         growth_rate 0.8938106 7.382768e-85 1.845692e-83   240`\
`#>     ME5     metabolic_score 0.8513978 1.218573e-68 1.523216e-67   240`\
`#>     ME1 proliferation_index 0.7969888 4.971522e-54 4.142935e-53   240`\
`#>     ME4  inflammation_score 0.7840578 3.323060e-51 2.076913e-50   240`\
`#>     ME3  inflammation_score 0.1518578 1.857478e-02 9.287390e-02   240`\
`#>     ME2         growth_rate 0.1387227 3.169307e-02 1.320545e-01   240`\
\
`enr`` ``<-`` `[`enrich_modules`](https://diogro.github.io/gensbm/reference/enrich_modules.md)`(``net``, ``example_expression``$``gene_sets``)`\
`enr`\
`#> <gensbm_enrichment: 23 tested pairs across 5 modules & 8 gene sets (universe = 120, 6 with padj <= 0.05)>`\
`#>  module                      term overlap module_size set_size fold_enrichment`\
`#>      M1    Cell_Cycle_Checkpoints      20          23       20            5.22`\
`#>      M5 Oxidative_Phosphorylation      20          24       20            5.00`\
`#>      M3       Ribosome_Biogenesis      19          23       20            4.96`\
`#>      M4       Heat_Shock_Response      10          24       16            3.12`\
`#>      M2      Interferon_Signaling      10          26       18            2.56`\
`#>      M2         Master_Regulators       6          26       10            2.77`\
`#>      M4      Interferon_Signaling       7          24       18            1.94`\
`#>      M2       Heat_Shock_Response       6          26       16            1.73`\
`#>    pvalue     padj`\
`#>  6.01e-20 3.01e-19`\
`#>  3.61e-19 1.44e-18`\
`#>  2.92e-17 8.76e-17`\
`#>  6.38e-05 3.19e-04`\
`#>  6.25e-04 3.75e-03`\
`#>  6.87e-03 2.06e-02`\
`#>  3.75e-02 9.39e-02`\
`#>  9.64e-02 1.93e-01`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`print`](https://rdrr.io/r/base/print.html)`(`[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``assoc``)``)`\
`  `[`print`](https://rdrr.io/r/base/print.html)`(`[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``enr``)``)`\
`}`

![](replacing-wgcna_files/figure-html/downstream-1.png)![](replacing-wgcna_files/figure-html/downstream-2.png)

Each module recovers its expected biological pathway
(`Ribosome_Biogenesis`, `Oxidative_Phosphorylation`,
`Cell_Cycle_Checkpoints`, `Interferon_Signaling`, `Heat_Shock_Response`)
at high significance, while negative-control gene sets
(`Housekeeping_Control`, `Random_Background`) remain non-significant.

## 6. Tidy tables & Cytoscape export

\
`mod_tbl`` ``<-`` `[`as_data_frame`](https://diogro.github.io/gensbm/reference/as_data_frame.md)`(``net``, what ``=`` ``"modules"``)`\
`mod_tbl`\
`#>   block module size edges_in edges_incident assortativity top_hub       pve`\
`#> 1     1     M1   23       22             34     0.6470588    CDK6 0.2255515`\
`#> 2     2     M2   26       19             74     0.2567568  HSP70A 0.1805817`\
`#> 3     3     M3   23       25             35     0.7142857    RPL8 0.2892547`\
`#> 4     4     M4   24       16             59     0.2711864   HSF1G 0.2004226`\
`#> 5     5     M5   24       31             41     0.7560976    COX2 0.2188061`\
\
`tmp_prefix`` ``<-`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"gensbm_wgcna_"``)`\
[`export_cytoscape`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)`(``net``, ``tmp_prefix``, format ``=`` ``"graphml"``)`
