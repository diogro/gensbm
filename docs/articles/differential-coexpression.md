# Differential Co-Expression Across Conditions with Layered SBMs

Rather than fitting separate networks and matching clusters post-hoc,
`gensbm` represents conditions, tissues, or single-cell cell types as
aligned layers in a multilayer weighted SBM via `rgraphtool`.

## 1. Global Bayesian test for condition rewiring

In `example_expression`, Modules 1–3 (*Ribosome*, *OxPhos*, *Cell
Cycle*) are conserved between `control` and `treated`, whereas Module 4
(*Interferon Signaling*) activates cleanly in `treated` and Module 5
(*Heat-Shock Stress*) undergoes sign-flip rewiring:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`lg`` ``<-`` `[`build_layered_expression_graph`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)`(`\
`  ``example_expression``$``expr``,`\
`  condition ``=`` ``"condition"``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` ``0.025`\
`)`\
`lg`\
`#> <gensbm_layered_graph: 120 genes, 2 layers (control, treated), 356 total edges (246 unique pairs)>`\
`#>  layer layer_name n_samples df_resid      method n_edges`\
`#>      1    control       120      117 pcor_shrink     178`\
`#>      2    treated       120      117 pcor_shrink     178`\
\
`ccmp`` ``<-`` `[`compare_condition_networks`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)`(``lg``, blocks ``=`` ``"auto"``)`\
`ccmp`\
`#> <gensbm_condition_comparison (nested, 2 layers [control, treated], MAP, weighted)>`\
`#>                  model independent B description_length   delta`\
`#>  pp_independent_layers        TRUE 5           1233.606   0.000`\
`#>     pp_edge_covariates       FALSE 6           1285.062  51.456`\
`#>     independent_layers        TRUE 5           1344.725 111.119`\
`#>        edge_covariates       FALSE 6           1361.958 128.352`\
`#>  posterior_weight`\
`#>          1.00e+00`\
`#>          4.50e-23`\
`#>          5.51e-49`\
`#>          1.81e-56`\
`#> Verdict: condition-specific rewiring supported (best = pp_independent_layers, logBF_rewired = 51.456)`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``ccmp``)`\
`}`

![](differential-coexpression_files/figure-html/layered-cmp-1.png)

## 2. Joint layered SBM fitting & localized rewiring attribution

\
`lnet`` ``<-`` `[`fit_layered_expression_network`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)`(`\
`  ``lg``,`\
`  blocks ``=`` ``"auto"``,`\
`  layers_mode ``=`` ``"auto"``,`\
`  polish ``=`` ``"equilibrate"``,`\
`  polish_args ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``wait ``=`` ``10L``, nbreaks ``=`` ``1L``, max_niter ``=`` ``30L``)`\
`)`\
`lnet`\
`#> <gensbm_layered_network (pp_independent_layers, rewired): 120 genes, 2 layers [control, treated], B0 = 6, DL = 1212.87 [polished: equilibrate, dS = -7.56]>`\
\
[`module_rewiring`](https://diogro.github.io/gensbm/reference/module_rewiring.md)`(``lnet``)`\
`#>   block size mean_jaccard mean_z_cor max_delta_density max_delta_z`\
`#> 1     4   20    0.0625000  0.1730350        0.09473684 0.173608338`\
`#> 2     2   12    0.5500000  0.6182796        0.01515152 0.003580544`\
`#> 3     6   26    0.6410256  0.7721383        0.01230769 0.003878003`\
`#> 4     5   21    0.6470588 -0.8862264        0.01904762 0.272996716`\
`#> 5     3   24    0.6944444  0.8380746        0.01086957 0.014757642`\
`#> 6     1   17    0.7500000  0.8341443        0.02941176 0.008986962`\
`#>   edges_control density_control mean_z_control in_frac_control edges_treated`\
`#> 1             8      0.04210526   -0.000181391       0.2962963            26`\
`#> 2            15      0.22727273    0.152317487       0.4838710            16`\
`#> 3            34      0.10461538    0.161728303       0.6666667            30`\
`#> 4            30      0.14285714    0.170430169       0.8571429            26`\
`#> 5            29      0.10507246    0.184579190       0.7073171            32`\
`#> 6            23      0.16911765    0.182896767       0.7187500            19`\
`#>   density_treated mean_z_treated in_frac_treated`\
`#> 1      0.13684211      0.1734269       0.7428571`\
`#> 2      0.24242424      0.1487369       0.5925926`\
`#> 3      0.09230769      0.1656063       0.6666667`\
`#> 4      0.12380952     -0.1025665       0.7647059`\
`#> 5      0.11594203      0.1993368       0.8000000`\
`#> 6      0.13970588      0.1918837       0.7307692`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_hubs`](https://diogro.github.io/gensbm/reference/differential_hubs.md)`(``lnet``, top_n ``=`` ``10L``)``)`\
`#>    gene block     k_in_a    k_in_b delta_k_in k_total_a k_total_b delta_k_total`\
`#> 1  ISG4     4 0.00000000 0.6879461  0.6879461 0.0000000 0.8008283     0.8008283`\
`#> 2  ISG3     4 0.09633302 0.7327967  0.6364637 0.1954558 0.7327967     0.5373409`\
`#> 3 IFIT4     4 0.00000000 0.6132044  0.6132044 0.2190646 0.6132044     0.3941398`\
`#> 4  ISG6     4 0.00000000 0.5967931  0.5967931 0.0000000 0.7204169     0.7204169`\
`#> 5  ISG5     4 0.00000000 0.5596608  0.5596608 0.1070311 0.5596608     0.4526297`\
`#> 6 IFIT6     4 0.10545594 0.6166678  0.5112119 0.2285452 0.6166678     0.3881227`\
`#>   deg_in_a deg_in_b deg_total_a deg_total_b layer_a layer_b`\
`#> 1        0        4           0           5 control treated`\
`#> 2        1        4           2           4 control treated`\
`#> 3        0        3           2           3 control treated`\
`#> 4        0        3           0           4 control treated`\
`#> 5        0        3           1           3 control treated`\
`#> 6        1        3           2           3 control treated`\
[`table`](https://rdrr.io/r/base/table.html)`(`[`differential_edges`](https://diogro.github.io/gensbm/reference/differential_edges.md)`(``lnet``)``$``status``)`\
`#> `\
`#>    conserved       gained         lost sign_flipped `\
`#>           94           68           68           16`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_edges`](https://diogro.github.io/gensbm/reference/differential_edges.md)`(``lnet``)``)`\
`#>   from  to from_gene to_gene present_a present_b  weight_a   weight_b       z_a`\
`#> 1  101 102    HSP70G   HSF1A      TRUE      TRUE 0.2393103 -0.2977279 0.2440423`\
`#> 2  104 105     HSF1C   HSF1D      TRUE      TRUE 0.2444662 -0.2799423 0.2495187`\
`#> 3  107 108     HSF1F   HSF1G      TRUE      TRUE 0.2538621 -0.2435522 0.2595366`\
`#> 4  105 106     HSF1D   HSF1E      TRUE      TRUE 0.2127060 -0.2610978 0.2160039`\
`#> 5  103 104     HSF1B   HSF1C      TRUE      TRUE 0.2405020 -0.2325956 0.2453069`\
`#> 6  100 101    HSP70F  HSP70G      TRUE      TRUE 0.2491755 -0.2210900 0.2545336`\
`#>          z_b    delta_z    z_stat       pvalue        padj       status`\
`#> 1 -0.3070246 -0.5510670 -4.160464 3.176012e-05 0.006158499 sign_flipped`\
`#> 2 -0.2876194 -0.5371382 -4.055304 5.006910e-05 0.006158499 sign_flipped`\
`#> 3 -0.2485468 -0.5080835 -3.835946 1.250818e-04 0.010256706 sign_flipped`\
`#> 4 -0.2672862 -0.4832901 -3.648760 2.635090e-04 0.012130028 sign_flipped`\
`#> 5 -0.2369317 -0.4822386 -3.640822 2.717691e-04 0.012130028 sign_flipped`\
`#> 6 -0.2248019 -0.4793354 -3.618903 2.958543e-04 0.012130028 sign_flipped`\
`#>   same_block layer_a layer_b`\
`#> 1       TRUE control treated`\
`#> 2       TRUE control treated`\
`#> 3       TRUE control treated`\
`#> 4       TRUE control treated`\
`#> 5       TRUE control treated`\
`#> 6       TRUE control treated`

Notice how
[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
separates conserved modules (high internal edge Jaccard and strongly
positive `mean_z_cor`) from the condition-activated immune module (low
Jaccard, elevated density in `treated`) and the sign-flipped heat-shock
module (negative `mean_z_cor`, `"sign_flipped"` edges with low `padj`).

## 3. Rewiring visualizations

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`print`](https://rdrr.io/r/base/print.html)`(`[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``lnet``, type ``=`` ``"rewiring"``, top_n ``=`` ``10L``)``)`\
`  `[`print`](https://rdrr.io/r/base/print.html)`(`[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"edges"``)``)`\
`}`

![](differential-coexpression_files/figure-html/rewiring-plots-1.png)![](differential-coexpression_files/figure-html/rewiring-plots-2.png)

\
\
[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"hierarchy"``, label_top ``=`` ``8L``)`

![](differential-coexpression_files/figure-html/rewiring-plots-3.png)

\
\
`# Focus only on condition-specific edge changes (overlayed) or split by status`\
[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"hierarchy"``,`\
`              edge_status ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"gained"``, ``"lost"``, ``"rewired"``, ``"sign_flipped"``)``,`\
`              label_top ``=`` ``8L``)`

![](differential-coexpression_files/figure-html/rewiring-plots-4.png)

\
[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"hierarchy"``, separate ``=`` ``TRUE``, ncol ``=`` ``3L``, label_top ``=`` ``8L``)`

![](differential-coexpression_files/figure-html/rewiring-plots-5.png)

## 4. Cell-type pseudobulk to multilayer co-expression

For single-cell data,
[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
aggregates sparse or dense counts by donor and cell type and returns
`by_cell_type`, which passes directly into
[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md):

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``123L``)`\
`sc_counts`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rpois`](https://rdrr.io/r/stats/Poisson.html)`(``30L`` ``*`` ``180L``, lambda ``=`` ``4``)``, nrow ``=`` ``30L``, ncol ``=`` ``180L``,`\
`                    dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"G"``, ``1``:``30``)``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"Cell"``, ``1``:``180``)``)``)`\
`sc_meta`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  donor ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"D"``, ``1``:``6``)``, each ``=`` ``30L``)``,`\
`  cell_type ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"CD4"``, ``"CD8"``)``, times ``=`` ``90L``)``,`\
`  stringsAsFactors ``=`` ``FALSE`\
`)`\
`pb`` ``<-`` `[`aggregate_pseudobulk`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)`(``sc_counts``, sample_id ``=`` ``"donor"``,`\
`                           cell_type ``=`` ``"cell_type"``, col_data ``=`` ``sc_meta``,`\
`                           min_cells ``=`` ``10L``, normalize ``=`` ``"log1p_cpm"``)`\
`pb`\
`#> <gensbm_pseudobulk: 30 genes x 12 pseudobulk profiles across 2 cell types (CD4, CD8) (median 15 cells/profile, normalize = 'log1p_cpm')>`
