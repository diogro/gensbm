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
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42L``)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`lg`` ``<-`` `[`build_layered_expression_graph`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)`(`\
`  ``example_expression``$``expr``,`\
`  condition ``=`` ``"condition"``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` ``0.040`\
`)`\
`lg`\
`#> <gensbm_layered_graph: 120 genes, 2 layers (control, treated), 572 total edges (391 unique pairs)>`\
`#>  layer layer_name n_samples df_resid      method n_edges`\
`#>      1    control       120      117 pcor_shrink     286`\
`#>      2    treated       120      117 pcor_shrink     286`\
\
`ccmp`` ``<-`` `[`compare_condition_networks`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)`(``lg``, blocks ``=`` ``"auto"``)`\
`ccmp`\
`#> <gensbm_condition_comparison (nested, 2 layers [control, treated], MAP, weighted)>`\
`#>                  model independent  B description_length   delta`\
`#>  pp_independent_layers        TRUE  5           1802.042   0.000`\
`#>        edge_covariates       FALSE  6           1859.943  57.901`\
`#>     independent_layers        TRUE 28           2045.764 243.722`\
`#>     pp_edge_covariates       FALSE  4           2119.075 317.034`\
`#>  posterior_weight`\
`#>          1.00e+00`\
`#>          7.14e-26`\
`#>         1.42e-106`\
`#>         2.06e-138`\
`#> Verdict: condition-specific rewiring supported (best = pp_independent_layers, logBF_rewired = 57.901)`\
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
`#> <gensbm_layered_network (pp_independent_layers, rewired): 120 genes, 2 layers [control, treated], B0 = 5, DL = 1802.04 [polished: equilibrate, dS = 0.00]>`\
\
[`module_rewiring`](https://diogro.github.io/gensbm/reference/module_rewiring.md)`(``lnet``)`\
`#>   block size mean_jaccard mean_z_cor max_delta_density max_delta_z`\
`#> 1     5   22    0.2777778  0.6514263       0.025974026 0.003662232`\
`#> 2     4   24    0.4782609 -0.6544971       0.007246377 0.002383003`\
`#> 3     1   24    0.5915493  0.9193712       0.018115942 0.001228297`\
`#> 4     3   26    0.6666667  0.9190460       0.000000000 0.006458847`\
`#> 5     2   24    0.6911765  0.9140699       0.003623188 0.011710206`\
`#>   edges_control density_control mean_z_control in_frac_control edges_treated`\
`#> 1            49       0.2121212   -0.006699034       0.7903226            43`\
`#> 2            33       0.1195652   -0.009713670       0.7021277            35`\
`#> 3            54       0.1956522    0.005472316       0.8852459            59`\
`#> 4            60       0.1846154    0.003633543       0.8000000            60`\
`#> 5            58       0.2101449   -0.004845781       0.7945205            57`\
`#>   density_treated mean_z_treated in_frac_treated`\
`#> 1       0.1861472   -0.010361266       0.6825397`\
`#> 2       0.1268116   -0.007330667       0.7142857`\
`#> 3       0.2137681    0.006700613       0.9218750`\
`#> 4       0.1846154   -0.002825304       0.8450704`\
`#> 5       0.2065217    0.006864425       0.8028169`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_hubs`](https://diogro.github.io/gensbm/reference/differential_hubs.md)`(``lnet``, top_n ``=`` ``10L``)``)`\
`#>     gene block    k_in_a    k_in_b delta_k_in k_total_a k_total_b delta_k_total`\
`#> 1 STAT1A     5 0.7684403 0.2155969 -0.5528434 0.8781135 0.2155969    -0.6625166`\
`#> 2   ISG6     5 0.6925839 0.2387283 -0.4538556 0.6925839 0.4423869    -0.2501970`\
`#> 3  IFIT8     5 0.8057143 0.3704931 -0.4352211 0.8057143 0.5173872    -0.2883271`\
`#> 4 STAT1B     5 0.7673454 0.4195391 -0.3478063 0.9759359 0.7860713    -0.1898646`\
`#> 5   CDK4     2 0.9208940 0.5739743 -0.3469197 1.0365036 0.5739743    -0.4625294`\
`#> 6   ISG3     5 0.7948615 0.4536853 -0.3411761 1.0090016 0.5550006    -0.4540011`\
`#>   deg_in_a deg_in_b deg_total_a deg_total_b layer_a layer_b`\
`#> 1        5        1           6           1 control treated`\
`#> 2        4        2           4           4 control treated`\
`#> 3        4        3           4           4 control treated`\
`#> 4        5        3           7           6 control treated`\
`#> 5        6        4           7           4 control treated`\
`#> 6        6        4           8           5 control treated`\
[`table`](https://rdrr.io/r/base/table.html)`(`[`differential_edges`](https://diogro.github.io/gensbm/reference/differential_edges.md)`(``lnet``)``$``status``)`\
`#> `\
`#>    conserved       gained         lost sign_flipped `\
`#>          170          105          105           11`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_edges`](https://diogro.github.io/gensbm/reference/differential_edges.md)`(``lnet``)``)`\
`#>   from  to from_gene to_gene present_a present_b   weight_a   weight_b`\
`#> 1   95 114    HSP70A  SREBF6      TRUE      TRUE -0.2693019  0.2553773`\
`#> 2   96  97    HSP70B  HSP70C      TRUE      TRUE  0.1698670 -0.3034725`\
`#> 3  100 101    HSP70F  HSP70G      TRUE      TRUE -0.2229254  0.2451577`\
`#> 4  111 112    SREBF3  SREBF4      TRUE      TRUE -0.2680744  0.1982352`\
`#> 5  106 107     HSF1E   HSF1F      TRUE      TRUE -0.2335893  0.2277973`\
`#> 6  103 104     HSF1B   HSF1C      TRUE      TRUE  0.2520382 -0.1959858`\
`#>          z_a        z_b    delta_z    z_stat       pvalue       padj`\
`#> 1 -0.2761110  0.2611569  0.5372680  4.056284 4.985959e-05 0.01949510`\
`#> 2  0.1715297 -0.3133399 -0.4848696 -3.660685 2.515419e-04 0.03043887`\
`#> 3 -0.2267324  0.2502543  0.4769867  3.601171 3.167877e-04 0.03043887`\
`#> 4 -0.2747880  0.2008949  0.4756829  3.591327 3.289980e-04 0.03043887`\
`#> 5 -0.2379826  0.2318649  0.4698475  3.547271 3.892439e-04 0.03043887`\
`#> 6  0.2575880 -0.1985545 -0.4561426 -3.443801 5.735979e-04 0.03199662`\
`#>         status same_block layer_a layer_b`\
`#> 1 sign_flipped       TRUE control treated`\
`#> 2 sign_flipped       TRUE control treated`\
`#> 3 sign_flipped       TRUE control treated`\
`#> 4 sign_flipped       TRUE control treated`\
`#> 5 sign_flipped       TRUE control treated`\
`#> 6 sign_flipped       TRUE control treated`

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
