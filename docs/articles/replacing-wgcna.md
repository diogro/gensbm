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
`#> <gensbm_outliers: 240 samples tested, 1 flagged (|z| > 3.50)>`\
`#>   Flagged: S013`

## 2. Exact QR batch projection & network inference

We project out `~ batch + condition` orthogonally with
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
inside
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
(`df_resid = 236`), reconstructing the sparse partial-correlation
network and letting two-stage model selection choose the best community
representation (`blocks = "auto"`):

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42L``)`\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``prep``$``expr``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch`` ``+`` ``condition``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  blocks ``=`` ``"auto"``,`\
`  density ``=`` ``0.040`\
`)`\
`net`\
`#> <gensbm_network (pcor_shrink, pp_uniform): 120 genes, 286 edges, B0 = 5, df_resid = 236, DL = 844.79>`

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
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>`\
`#>   Global Newman r = 0.912 | Modularity Q = 0.726 | Internal stubs = 93.0%`\
`#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated`\
`#>  module size edges_in edges_out stub_frac assort affinity     padj        role`\
`#>      M4   24       59         5     0.959  0.948     4.46 1.80e-57 assortative`\
`#>      M3   25       60         7     0.945  0.929     4.26 1.61e-55 assortative`\
`#>      M1   22       51         7     0.936  0.921     4.91 8.89e-55 assortative`\
`#>      M2   25       60         8     0.938  0.919     4.19 1.07e-54 assortative`\
`#>      M5   24       36        13     0.847  0.820     5.70 3.67e-44 assortative`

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
`#> 1    ISG5     1 1.1106931 0.0000000 1.1106931 1.0000000      7         7`\
`#> 2  STAT1D     1 1.0384301 0.1626248 1.2010549 0.8645983      6         7`\
`#> 3  STAT1G     1 1.0190139 0.1315738 1.1505876 0.8856465      7         8`\
`#> 4    COX4     2 1.0063481 0.1248765 1.1312246 0.8896095      6         7`\
`#> 5   NDUF4     2 0.9668909 0.0000000 0.9668909 1.0000000      5         5`\
`#> 6    COX3     2 0.9547793 0.0000000 0.9547793 1.0000000      5         5`\
`#> 7    RPL1     3 1.0342012 0.0000000 1.0342012 1.0000000      5         5`\
`#> 8    RPL8     3 0.9951309 0.0000000 0.9951309 1.0000000      5         5`\
`#> 9    RPS8     3 0.9860236 0.0000000 0.9860236 1.0000000      5         5`\
`#> 10   CDK8     4 1.0196177 0.1230012 1.1426190 0.8923515      5         6`\
\
`traits`` ``<-`` ``example_expression``$``col_data``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"growth_rate"``, ``"metabolic_score"``, ``"proliferation_index"``,`\
`  ``"inflammation_score"``, ``"stress_index"`\
`)``]`\
`assoc`` ``<-`` `[`correlate_eigengenes`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md)`(``net``, traits ``=`` ``traits``)`\
`assoc`\
`#> <gensbm_eigengene_traits (pearson): 5 modules x 5 traits (7 pairs with BH padj <= 0.05)>`\
`#>  module               trait        cor        pvalue          padj n_obs`\
`#>     ME3         growth_rate -0.9568775 9.078376e-130 2.269594e-128   240`\
`#>     ME2     metabolic_score -0.9532703 1.037710e-125 1.297137e-124   240`\
`#>     ME4 proliferation_index -0.9521860 1.490538e-124 1.242115e-123   240`\
`#>     ME5        stress_index  0.9452195 1.049975e-117 6.562345e-117   240`\
`#>     ME1  inflammation_score -0.9164857  1.144050e-96  5.720250e-96   240`\
`#>     ME2 proliferation_index -0.2304633  3.178914e-04  1.324547e-03   240`\
\
`enr`` ``<-`` `[`enrich_modules`](https://diogro.github.io/gensbm/reference/enrich_modules.md)`(``net``, ``example_expression``$``gene_sets``)`\
`enr`\
`#> <gensbm_enrichment: 20 tested pairs across 5 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>`\
`#>  module                      term overlap module_size set_size fold_enrichment`\
`#>      M4    Cell_Cycle_Checkpoints      20          24       20            5.00`\
`#>      M2 Oxidative_Phosphorylation      20          25       20            4.80`\
`#>      M3       Ribosome_Biogenesis      20          25       20            4.80`\
`#>      M1      Interferon_Signaling      18          22       18            5.45`\
`#>      M5       Heat_Shock_Response      16          24       16            5.00`\
`#>      M5         Master_Regulators       4          24       10            2.00`\
`#>      M3      Housekeeping_Control       3          25       12            1.20`\
`#>      M3         Random_Background       3          25       12            1.20`\
`#>    pvalue     padj`\
`#>  3.61e-19 1.44e-18`\
`#>  1.80e-18 7.21e-18`\
`#>  1.80e-18 7.21e-18`\
`#>  6.73e-18 2.69e-17`\
`#>  2.37e-14 9.48e-14`\
`#>  1.12e-01 2.23e-01`\
`#>  4.75e-01 6.34e-01`\
`#>  4.75e-01 6.34e-01`\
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
`#> 1     1     M1   22       51             58     0.8793103    ISG5 0.1742367`\
`#> 2     2     M2   25       60             68     0.8823529    COX4 0.2172762`\
`#> 3     3     M3   25       60             67     0.8955224    RPL1 0.2741611`\
`#> 4     4     M4   24       59             64     0.9218750    CDK8 0.2170767`\
`#> 5     5     M5   24       36             49     0.7346939  HSP70F 0.1918563`\
\
`tmp_prefix`` ``<-`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"gensbm_wgcna_"``)`\
[`export_cytoscape`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)`(``net``, ``tmp_prefix``, format ``=`` ``"graphml"``)`
