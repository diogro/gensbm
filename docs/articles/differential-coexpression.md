# Differential Co-Expression Across Conditions with Layered SBMs

Rather than fitting separate networks and matching clusters post-hoc,
`gensbm` represents conditions, tissues, or single-cell cell types as
aligned layers in a multilayer weighted SBM via `rgraphtool`.

## 1. Global Bayesian test for condition rewiring

In `example_expression`, Modules 1 and 2 are conserved between `control`
and `treated`, while Module 3 undergoes partial-correlation sign-flip
rewiring:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`lg`` ``<-`` `[`build_layered_expression_graph`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)`(`\
`  ``example_expression``$``expr``,`\
`  condition ``=`` ``"condition"``,`\
`  col_data ``=`` ``example_expression``$``col_data``,`\
`  design ``=`` ``~`` ``batch``,`\
`  density ``=`` ``0.14`\
`)`\
`lg`\
`#> <gensbm_layered_graph: 60 genes, 2 layers (control, treated), 496 total edges (434 unique pairs)>`\
`#>  layer layer_name n_samples df_resid      method n_edges`\
`#>      1    control        30       28 pcor_shrink     248`\
`#>      2    treated        30       28 pcor_shrink     248`\
\
`ccmp`` ``<-`` `[`compare_condition_networks`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)`(``lg``, blocks ``=`` ``"auto"``)`\
`ccmp`\
`#> <gensbm_condition_comparison (nested, 2 layers [control, treated], MAP, weighted)>`\
`#>                  model independent  B description_length  delta`\
`#>     independent_layers        TRUE 25            843.616  0.000`\
`#>     pp_edge_covariates       FALSE  3            850.624  7.008`\
`#>        edge_covariates       FALSE  1            864.103 20.487`\
`#>  pp_independent_layers        TRUE  1            867.058 23.443`\
`#>  posterior_weight`\
`#>          9.99e-01`\
`#>          9.04e-04`\
`#>          1.27e-09`\
`#>          6.59e-11`\
`#> Verdict: condition-specific rewiring supported (best = independent_layers, logBF_rewired = 7.008)`\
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
`#> <gensbm_layered_network (independent_layers, rewired): 60 genes, 2 layers [control, treated], B0 = 20, B1 = 1, DL = 768.48 [polished: equilibrate, dS = -4.26]>`\
\
[`module_rewiring`](https://diogro.github.io/gensbm/reference/module_rewiring.md)`(``lnet``)`\
`#>    block size mean_jaccard  mean_z_cor max_delta_density max_delta_z`\
`#> 1     11    2    0.0000000          NA         1.0000000 0.094986297`\
`#> 2      6    3    0.0000000          NA         0.3333333 0.093988106`\
`#> 3     16    3    0.0000000          NA         0.6666667 0.070082672`\
`#> 4     13    3    0.0000000          NA         0.3333333 0.061807001`\
`#> 5      2    4    0.0000000  0.99694356         0.1666667 0.050448524`\
`#> 6      9    4    0.0000000  0.26461695         0.5000000 0.042463612`\
`#> 7      5    4    0.0000000          NA         0.0000000 0.030255903`\
`#> 8      3    4    0.0000000          NA         0.1666667 0.012048825`\
`#> 9     20    4    0.2000000 -0.62726285         0.6666667 0.099885290`\
`#> 10     4    3    0.3333333  0.23444372         0.6666667 0.020583253`\
`#> 11    18    3    0.5000000          NA         0.3333333 0.041377782`\
`#> 12     1    3    0.5000000          NA         0.3333333 0.020677990`\
`#> 13     7    3    1.0000000          NA         0.0000000 0.048980748`\
`#> 14    14    3    1.0000000 -0.06900184         0.0000000 0.022498361`\
`#> 15    15    3    1.0000000          NA         0.0000000 0.008812921`\
`#> 16     8    3    1.0000000          NA         0.0000000 0.000000000`\
`#> 17    10    2    1.0000000          NA         0.0000000 0.000000000`\
`#> 18    12    2    1.0000000          NA         0.0000000 0.000000000`\
`#> 19    17    2    1.0000000          NA         0.0000000 0.000000000`\
`#> 20    19    2    1.0000000          NA         0.0000000 0.000000000`\
`#>    edges_control density_control mean_z_control in_frac_control edges_treated`\
`#> 1              0       0.0000000   -0.049451498      0.00000000             1`\
`#> 2              1       0.3333333   -0.101135369      0.05000000             0`\
`#> 3              2       0.6666667    0.060049502      0.08000000             0`\
`#> 4              0       0.0000000    0.006930649      0.00000000             1`\
`#> 5              2       0.3333333    0.058644607      0.05263158             1`\
`#> 6              3       0.5000000    0.068642979      0.08823529             0`\
`#> 7              1       0.1666667    0.062274430      0.03571429             1`\
`#> 8              0       0.0000000    0.035681172      0.00000000             1`\
`#> 9              5       0.8333333    0.086471113      0.20000000             1`\
`#> 10             3       1.0000000    0.061773549      0.12500000             1`\
`#> 11             1       0.3333333    0.006692003      0.04166667             2`\
`#> 12             2       0.6666667    0.021947191      0.09090909             1`\
`#> 13             2       0.6666667    0.007308022      0.08000000             2`\
`#> 14             3       1.0000000    0.093120359      0.14285714             3`\
`#> 15             1       0.3333333    0.111609470      0.04166667             1`\
`#> 16             0       0.0000000    0.000000000      0.00000000             0`\
`#> 17             0       0.0000000    0.000000000      0.00000000             0`\
`#> 18             0       0.0000000    0.000000000      0.00000000             0`\
`#> 19             0       0.0000000    0.000000000      0.00000000             0`\
`#> 20             0       0.0000000    0.000000000      0.00000000             0`\
`#>    density_treated mean_z_treated in_frac_treated`\
`#> 1        1.0000000    0.045534799      0.06666667`\
`#> 2        0.0000000   -0.007147263      0.00000000`\
`#> 3        0.0000000   -0.010033170      0.00000000`\
`#> 4        0.3333333   -0.054876352      0.04000000`\
`#> 5        0.1666667    0.008196083      0.02777778`\
`#> 6        0.0000000    0.026179367      0.00000000`\
`#> 7        0.1666667    0.032018526      0.03846154`\
`#> 8        0.1666667    0.047729997      0.03125000`\
`#> 9        0.1666667   -0.013414177      0.04166667`\
`#> 10       0.3333333    0.041190296      0.04347826`\
`#> 11       0.6666667    0.048069785      0.06896552`\
`#> 12       0.3333333    0.042625181      0.04761905`\
`#> 13       0.6666667    0.056288769      0.08333333`\
`#> 14       1.0000000    0.070621998      0.13636364`\
`#> 15       0.3333333    0.102796549      0.03846154`\
`#> 16       0.0000000    0.000000000      0.00000000`\
`#> 17       0.0000000    0.000000000      0.00000000`\
`#> 18       0.0000000    0.000000000      0.00000000`\
`#> 19       0.0000000    0.000000000      0.00000000`\
`#> 20       0.0000000    0.000000000      0.00000000`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_hubs`](https://diogro.github.io/gensbm/reference/differential_hubs.md)`(``lnet``, top_n ``=`` ``8L``)``)`\
`#>   gene block    k_in_a     k_in_b delta_k_in k_total_a k_total_b delta_k_total`\
`#> 1  G51    20 0.2341793 0.00000000 -0.2341793 0.6303199 0.3702408    -0.2600791`\
`#> 2  G50    20 0.2190652 0.00000000 -0.2190652 0.4665018 0.3481749    -0.1183269`\
`#> 3  G49    20 0.2566043 0.06303017 -0.1935741 0.6722704 0.4476763    -0.2245940`\
`#> 4  G13     9 0.1414447 0.00000000 -0.1414447 0.6736841 0.2365086    -0.4371755`\
`#> 5  G16     9 0.1381779 0.00000000 -0.1381779 0.6236573 0.4771203    -0.1465370`\
`#> 6  G15     9 0.1315827 0.00000000 -0.1315827 0.5967656 0.4643617    -0.1324039`\
`#>   deg_in_a deg_in_b deg_total_a deg_total_b layer_a layer_b`\
`#> 1        3        0           8           5 control treated`\
`#> 2        2        0           5           6 control treated`\
`#> 3        3        1           9           8 control treated`\
`#> 4        2        0          10           5 control treated`\
`#> 5        2        0           9           9 control treated`\
`#> 6        2        0           8           9 control treated`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`differential_edges`](https://diogro.github.io/gensbm/reference/differential_edges.md)`(``lnet``)``)`\
`#>   from to from_gene to_gene present_a present_b    weight_a    weight_b`\
`#> 1   43 44       G43     G44      TRUE      TRUE  0.13225974 -0.06363659`\
`#> 2   57 58       G57     G58      TRUE      TRUE  0.12687615 -0.06074691`\
`#> 3   42 43       G42     G43      TRUE      TRUE  0.08792466 -0.08406324`\
`#> 4   53 54       G53     G54      TRUE      TRUE  0.10053870 -0.07075235`\
`#> 5   11 52       G11     G52      TRUE      TRUE -0.09136377  0.06620534`\
`#> 6   47 48       G47     G48      TRUE     FALSE  0.11272359 -0.03986226`\
`#>           z_a         z_b    delta_z     z_stat    pvalue      padj    status`\
`#> 1  0.13303913 -0.06372270 -0.1967618 -0.6956581 0.4866430 0.9994139 conserved`\
`#> 2  0.12756360 -0.06082180 -0.1883854 -0.6660430 0.5053836 0.9994139 conserved`\
`#> 3  0.08815229 -0.08426210 -0.1724144 -0.6095769 0.5421421 0.9994139 conserved`\
`#> 4  0.10087952 -0.07087077 -0.1717503 -0.6072289 0.5436990 0.9994139 conserved`\
`#> 5 -0.09161926  0.06630232  0.1579216  0.5583371 0.5766142 0.9994139 conserved`\
`#> 6  0.11320471 -0.03988339 -0.1530881 -0.5412482 0.5883365 0.9994139      lost`\
`#>   same_block layer_a layer_b`\
`#> 1      FALSE control treated`\
`#> 2      FALSE control treated`\
`#> 3      FALSE control treated`\
`#> 4      FALSE control treated`\
`#> 5      FALSE control treated`\
`#> 6      FALSE control treated`

## 3. Rewiring visualizations

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``lnet``, type ``=`` ``"rewiring"``, top_n ``=`` ``8L``)`\
`  `[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"edges"``)`\
`}`

![](differential-coexpression_files/figure-html/rewiring-plots-1.png)

\
\
[`plot_rewiring`](https://diogro.github.io/gensbm/reference/plot_rewiring.md)`(``lnet``, type ``=`` ``"hierarchy"``, label_top ``=`` ``6L``)`

![](differential-coexpression_files/figure-html/rewiring-plots-2.png)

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
