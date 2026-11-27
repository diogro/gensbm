# Automatic Model Selection, Cross-Validation & Posterior Uncertainty

Instead of choosing a soft-threshold power or cut height by eye,
`gensbm` uses exact Bayesian/MDL model selection, leakage-free
sample-split cross-validation, and MCMC posterior sampling to test
whether modular structure actually exists, tune sparsity, and quantify
per-gene assignment certainty.

## 1. Testing modularity vs. the homogeneous null (`B = 1`)

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`idx_ctrl`` ``<-`` ``example_expression``$``col_data``$``condition`` ``==`` ``"control"`\
`expr_ctrl`` ``<-`` ``example_expression``$``expr``[``, ``idx_ctrl``]`\
`cd_ctrl`` ``<-`` ``example_expression``$``col_data``[``idx_ctrl``, ``]`\
\
`net_ctrl`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr_ctrl``, col_data ``=`` ``cd_ctrl``, design ``=`` ``~`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``, density ``=`` ``0.15`\
`)`\
\
`cmp`` ``<-`` `[`compare_expression_models`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)`(``net_ctrl``)`\
`cmp`\
`#> <gensbm_model_comparison (DC, MAP, weighted (real-normal))>`\
`#>       model B description_length  delta posterior_weight log_bf_vs_null`\
`#>          pp 2            452.203  0.000         1.00e+00         19.951`\
`#>    sbm_flat 2            460.811  8.609         1.82e-04         11.342`\
`#>        null 1            472.154 19.951         2.16e-09          0.000`\
`#>  sbm_nested 1            472.154 19.951         2.16e-09          0.000`\
`#>  pp_uniform 1            472.154 19.951         2.16e-09          0.000`\
`#> Best model: pp (modular structure supported over B = 1 null)`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``cmp``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/model-cmp-1.png)

When pure noise lacks community structure beyond noise,
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
assigns highest posterior weight to `"null"` (`B = 1`) and sets
`is_modular = FALSE`.

## 2. Leakage-free K-fold cross-validation

[`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
repeats fixed-effect projection and scaling strictly within each
training fold, then evaluates held-out node-wise ridge \\(R^2\\),
Gaussian pseudo-log-likelihood, and cross-fold partition stability (NMI,
ARI):

\
`cv_res`` ``<-`` `[`cv_expression_network`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)`(`\
`  ``expr_ctrl``,`\
`  col_data ``=`` ``cd_ctrl``,`\
`  design ``=`` ``~`` ``batch``,`\
`  k ``=`` ``3L``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.08``, ``0.15``, ``0.25``)``,`\
`  seed ``=`` ``42L`\
`)`\
`cv_res`\
`#> <gensbm_cv (3-fold, method = pcor_shrink, blocks = auto, best density = 0.08)>`\
`#>  density mean_r2  sd_r2 median_r2 mean_loglik mean_edges mean_B0 mean_nmi`\
`#>     0.08 -0.3656 0.0796   -0.1528     -3.3255        142  3.3333   0.0381`\
`#>     0.15 -0.6383 0.2499   -0.2783     -7.4412        266  2.6667   0.0134`\
`#>     0.25 -1.2537 0.2430   -0.6964    -74.2531        442  2.6667   0.0682`\
`#>  mean_ari mean_vi`\
`#>   -0.0027  2.0775`\
`#>   -0.0065  1.8525`\
`#>    0.0043  1.2271`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``cv_res``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/cv-1.png)

## 3. Posterior module sampling & core vs. bridge genes

\
`post`` ``<-`` `[`sample_module_posterior`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)`(``net_ctrl``, nsamples ``=`` ``20L``, thin ``=`` ``2L``, burnin ``=`` ``10L``)`\
`post`\
`#> <gensbm_posterior: 20 samples, K = 1 mode, B = 2, core = 60, bridge = 0, mean certainty = 1.000>`\
`#>  mode  M weight B uncertainty posterior_entropy description_length`\
`#>     1 20      1 2           0                 0           186.7657`\
\
[`head`](https://rdrr.io/r/utils/head.html)`(``post``$``gene_certainty``)`\
`#>   gene consensus_block max_prob entropy second_block second_prob role`\
`#> 1  G01               2        1       0            1           0 core`\
`#> 2  G02               2        1       0            1           0 core`\
`#> 3  G03               2        1       0            1           0 core`\
`#> 4  G04               1        1       0            2           0 core`\
`#> 5  G05               1        1       0            2           0 core`\
`#> 6  G06               1        1       0            2           0 core`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``post``, max_genes ``=`` ``30L``)`

![](model-selection-cv-uncertainty_files/figure-html/posterior-1.png)

## 4. Polishing complex SBM partitions (`polish_network()`)

On large or rugged co-expression landscapes, fast greedy minimization
can settle into local minima.
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
refines any fitted SBM or planted-partition state using
finite-temperature equilibration (`"equilibrate"`), simulated annealing
(`"anneal"`), fixed-temperature sweeps (`"mcmc"`), or multi-start
`"restarts"` followed by a zero-temperature merge-split quench:

\
`net_polished`` ``<-`` `[`polish_network`](https://diogro.github.io/gensbm/reference/polish_network.md)`(`\
`  ``net_ctrl``,`\
`  method ``=`` ``"anneal"``,`\
`  beta_range ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``10``)``,`\
`  niter ``=`` ``10L``,`\
`  wait ``=`` ``15L``,`\
`  nbreaks ``=`` ``1L``,`\
`  max_niter ``=`` ``40L``,`\
`  quench ``=`` ``TRUE``,`\
`  history ``=`` ``TRUE`\
`)`\
`net_polished``$``polish``[`[`c`](https://rdrr.io/r/base/c.html)`(``"method"``, ``"dl_before"``, ``"dl_after"``, ``"dS"``, ``"B0_before"``, ``"B0_after"``)``]`\
`#> $method`\
`#> [1] "anneal"`\
`#> `\
`#> $dl_before`\
`#> [1] 452.5913`\
`#> `\
`#> $dl_after`\
`#> [1] 452.5913`\
`#> `\
`#> $dS`\
`#> [1] 0`\
`#> `\
`#> $B0_before`\
`#> [1] 2`\
`#> `\
`#> $B0_after`\
`#> [1] 2`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_polish_history`](https://diogro.github.io/gensbm/reference/plot_polish_history.md)`(``net_polished``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/polish-1.png)

Polishing can also be enabled inline during initial fitting:

\
`# Equilibration + quench directly during network fitting`\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr``, col_data ``=`` ``meta``, design ``=`` ``~`` ``batch``,`\
`  polish ``=`` ``"equilibrate"``,`\
`  polish_args ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``wait ``=`` ``100L``, nbreaks ``=`` ``2L``, history ``=`` ``TRUE``)`\
`)`\
\
`# Multi-start restarts or coupled dynamics refinement (for mdl_cov / shrink_cov)`\
`net_rst`` ``<-`` `[`polish_network`](https://diogro.github.io/gensbm/reference/polish_network.md)`(``net``, method ``=`` ``"restarts"``, nruns ``=`` ``5L``)`\
`net_jnt`` ``<-`` `[`polish_network`](https://diogro.github.io/gensbm/reference/polish_network.md)`(``net``, method ``=`` ``"anneal"``, joint ``=`` ``TRUE``, expr ``=`` ``expr``)`

## 5. Cross-cohort module preservation

[`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
evaluates how strongly modules discovered in `control` samples replicate
in `treated` samples across partition NMI, gene overlap, edge Jaccard,
and out-of-sample predictive \\(R^2\\):

\
`expr_treat`` ``<-`` ``example_expression``$``expr``[``, ``!``idx_ctrl``]`\
`cd_treat`` ``<-`` ``example_expression``$``col_data``[``!``idx_ctrl``, ``]`\
\
`pres`` ``<-`` `[`module_preservation`](https://diogro.github.io/gensbm/reference/module_preservation.md)`(`\
`  ``net_ctrl``, ``expr_treat``, col_data ``=`` ``cd_treat``, design ``=`` ``~`` ``batch``,`\
`  density ``=`` ``0.15`\
`)`\
`pres`\
`#> <gensbm_preservation: 60 shared genes | global NMI = 0.038, ARI = 0.002, edge Jaccard = 0.144, held-out R^2 = -1.631>`\
`#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test`\
`#>      M1           3        0.083          0.325        1.000       -0.692`\
`#>      M2          57        0.386          0.325        0.139       -1.680`\
`#>  preservation_score     tier`\
`#>               0.407 moderate`\
`#>               0.134     weak`
