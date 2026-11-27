# Automatic Model Selection, Cross-Validation & Posterior Uncertainty

Instead of choosing a soft-threshold power or cut height by eye,
`gensbm` uses exact Bayesian/MDL model selection, leakage-free
sample-split cross-validation, and MCMC posterior sampling to test
whether modular structure actually exists, tune sparsity, and quantify
per-gene assignment certainty.

## 1. Testing modularity vs. the homogeneous null (`B = 1`)

Using the 120 `control` samples from `example_expression`
(`df_resid = 117`), we compare hierarchical SBMs, flat SBMs,
planted-partition models, and the single-block homogeneous null:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42L``)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`idx_ctrl`` ``<-`` ``example_expression``$``col_data``$``condition`` ``==`` ``"control"`\
`expr_ctrl`` ``<-`` ``example_expression``$``expr``[``, ``idx_ctrl``]`\
`cd_ctrl`` ``<-`` ``example_expression``$``col_data``[``idx_ctrl``, ``]`\
\
`net_ctrl`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr_ctrl``, col_data ``=`` ``cd_ctrl``, design ``=`` ``~`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``, density ``=`` ``0.040`\
`)`\
\
`cmp`` ``<-`` `[`compare_expression_models`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)`(``net_ctrl``)`\
`cmp`\
`#> <gensbm_model_comparison (DC, MAP, weighted (real-exponential))>`\
`#>       model B description_length  delta posterior_weight log_bf_vs_null`\
`#>          pp 5            884.714  0.000         9.70e-01         84.296`\
`#>  pp_uniform 5            888.206  3.492         2.95e-02         80.805`\
`#>  sbm_nested 4            910.496 25.782         6.16e-12         58.514`\
`#>    sbm_flat 3            931.321 46.607         5.57e-21         37.689`\
`#>        null 1            969.010 84.296         2.39e-37          0.000`\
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

### Per-block assortativity across inferred and reference partitions

While
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
compares general SBMs against strictly assortative planted-partition
models globally,
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
inspects individual blocks and can also evaluate any custom partition
(such as known pathway assignments or alternative candidate SBM states)
on the same graph:

\
`ba_ctrl`` ``<-`` `[`block_assortativity`](https://diogro.github.io/gensbm/reference/block_assortativity.md)`(``net_ctrl``)`\
`ba_ctrl`\
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>`\
`#>   Global Newman r = 0.864 | Modularity Q = 0.686 | Internal stubs = 89.2%`\
`#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated`\
`#>  module size edges_in edges_out stub_frac assort affinity     padj        role`\
`#>      M5   26       57         8     0.934  0.917     4.38 8.64e-54 assortative`\
`#>      M4   25       58        13     0.899  0.870     3.99 7.68e-49 assortative`\
`#>      M1   22       49        13     0.883  0.855     4.55 1.98e-47 assortative`\
`#>      M3   24       58        15     0.885  0.851     3.87 3.73e-47 assortative`\
`#>      M2   23       33        13     0.835  0.809     6.05 4.85e-43 assortative`\
\
`# Evaluate a custom named partition on the same control graph`\
`ref_labels`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`\
`  ``example_expression``$``true_blocks``,`\
`  levels ``=`` ``1``:``5``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Ribosome"``, ``"OxPhos"``, ``"CellCycle"``, ``"Immune"``, ``"Stress"``)`\
`)`\
`ba_ref`` ``<-`` `[`block_assortativity`](https://diogro.github.io/gensbm/reference/block_assortativity.md)`(``net_ctrl``, blocks ``=`` ``ref_labels``)`\
`ba_ref`\
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>`\
`#>   Global Newman r = 0.845 | Modularity Q = 0.669 | Internal stubs = 87.8%`\
`#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated`\
`#>     module size edges_in edges_out stub_frac assort affinity     padj`\
`#>     OxPhos   25       55         7     0.940  0.925     4.60 9.57e-55`\
`#>   Ribosome   26       60        15     0.889  0.855     3.77 3.57e-47`\
`#>  CellCycle   25       58        17     0.872  0.833     3.75 4.01e-45`\
`#>     Immune   23       50        16     0.862  0.827     4.25 1.28e-44`\
`#>     Stress   21       28        15     0.789  0.759     6.35 3.96e-38`\
`#>         role`\
`#>  assortative`\
`#>  assortative`\
`#>  assortative`\
`#>  assortative`\
`#>  assortative`

Comparing observed internal connectivity against the configuration-model
null shows every module clearly above the diagonal:

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_block_assortativity`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)`(``ba_ref``, type ``=`` ``"scatter"``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/block-assort-scatter-1.png)

The block-to-block \\(\log_2\\) affinity matrix highlights strong
self-block enrichment along the diagonal and selective cross-module
depletion:

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_block_assortativity`](https://diogro.github.io/gensbm/reference/plot_block_assortativity.md)`(``ba_ref``, type ``=`` ``"mixing"``, mixing_metric ``=`` ``"log2_affinity"``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/block-assort-mixing-1.png)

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
`  k ``=`` ``5L``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.010``, ``0.015``, ``0.025``, ``0.035``, ``0.045``, ``0.060``, ``0.080``)``,`\
`  seed ``=`` ``42L`\
`)`\
`cv_res`\
`#> <gensbm_cv (5-fold, method = pcor_shrink, blocks = auto, best density = 0.045)>`\
`#>  density mean_r2  sd_r2 median_r2 mean_loglik mean_edges mean_B0 mean_nmi`\
`#>    0.045  0.4177 0.0350    0.4694     -1.1490        321     4.0   0.7646`\
`#>    0.035  0.4160 0.0324    0.4671     -1.1367        250     4.6   0.8889`\
`#>    0.060  0.4044 0.0380    0.4579     -1.1854        428     4.2   0.6501`\
`#>    0.025  0.3863 0.0362    0.4370     -1.1499        178     3.6   0.6993`\
`#>    0.080  0.3811 0.0354    0.4416     -1.2502        571     1.6   0.2704`\
`#>    0.015  0.2955 0.0349    0.3257     -1.2190        107     1.0   0.0000`\
`#>    0.010  0.2012 0.0274    0.1832     -1.2881         71     1.0   0.0000`\
`#>  mean_ari mean_vi`\
`#>    0.6298  0.5986`\
`#>    0.8264  0.3316`\
`#>    0.5304  0.8178`\
`#>    0.5912  0.6890`\
`#>    0.2850  0.3372`\
`#>    0.0000  0.0000`\
`#>    0.0000  0.0000`\
\
`best_cv`` ``<-`` ``cv_res``$``summary``[``1L``, ``]`\
`peak_nmi`` ``<-`` ``cv_res``$``summary``[`[`which.max`](https://rdrr.io/r/base/which.min.html)`(``cv_res``$``summary``$``mean_nmi``)``, ``]`\
`sparse_edge`` ``<-`` ``cv_res``$``summary``[`[`which.min`](https://rdrr.io/r/base/which.min.html)`(``cv_res``$``summary``$``density``)``, ``]`\
`dense_edge`` ``<-`` ``cv_res``$``summary``[`[`which.max`](https://rdrr.io/r/base/which.min.html)`(``cv_res``$``summary``$``density``)``, ``]`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``cv_res``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/cv-1.png)

Held-out predictive accuracy peaks at density `0.045` (\\(R^2 = 0.42\\),
\\(\text{NMI} = 0.76\\), mean \\(B_0 = 4.0\\)), while partition
stability reaches \\(\text{NMI} = 0.89\\) at density `0.035`. Overly
sparse graphs (0.010, where folds collapse toward \\(B_0 = 1.0\\) and
\\(\text{NMI} = 0.00\\)) underfit true co-expression edges (\\(R^2 =
0.20\\)), whereas overly dense graphs (0.080) degrade both held-out
\\(R^2\\) (0.38) and fold stability (\\(\text{NMI} = 0.27\\)) as
spurious edges dilute modules.

## 3. Posterior module sampling & core vs. bridge genes

\
`post`` ``<-`` `[`sample_module_posterior`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)`(``net_ctrl``, nsamples ``=`` ``25L``, thin ``=`` ``2L``, burnin ``=`` ``10L``)`\
`post`\
`#> <gensbm_posterior: 25 samples, K = 1 mode, B = 5, core = 117, bridge = 3, mean certainty = 0.989>`\
`#>  mode  M weight B uncertainty posterior_entropy description_length`\
`#>     1 25      1 5  0.01066667          2.899615           1275.401`\
\
[`head`](https://rdrr.io/r/utils/head.html)`(``post``$``gene_certainty``[`[`order`](https://rdrr.io/r/base/order.html)`(``post``$``gene_certainty``$``max_prob``)``, ``]``, ``8L``)`\
`#>      gene consensus_block max_prob   entropy second_block second_prob   role`\
`#> 116  MTOR               1     0.40 1.2081321            2        0.28 bridge`\
`#> 115   MYC               1     0.64 0.6534182            3        0.36 bridge`\
`#> 120 HIF1A               2     0.76 0.7038433            4        0.16 bridge`\
`#> 118 NFKB1               4     0.92 0.3342211            3        0.04   core`\
`#> 1    RPL1               1     1.00 0.0000000            2        0.00   core`\
`#> 2    RPL2               1     1.00 0.0000000            2        0.00   core`\
`#> 3    RPL3               1     1.00 0.0000000            2        0.00   core`\
`#> 4    RPL4               1     1.00 0.0000000            2        0.00   core`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``post``, max_genes ``=`` ``35L``)`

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
`#> [1] 874.8377`\
`#> `\
`#> $dl_after`\
`#> [1] 874.8377`\
`#> `\
`#> $dS`\
`#> [1] 0`\
`#> `\
`#> $B0_before`\
`#> [1] 5`\
`#> `\
`#> $B0_after`\
`#> [1] 5`\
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
`  density ``=`` ``0.040`\
`)`\
`pres`\
`#> <gensbm_preservation: 120 shared genes | global NMI = 0.921, ARI = 0.919, edge Jaccard = 0.463, held-out R^2 = 0.448>`\
`#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test`\
`#>      M4          25        1.000       1.20e-25        0.686        0.525`\
`#>      M3          24        1.000       2.30e-25        0.691        0.475`\
`#>      M5          26        0.923       4.98e-23        0.581        0.499`\
`#>      M1          22        0.880       4.55e-21        0.278        0.145`\
`#>      M2          23        0.875       3.89e-20        0.500        0.570`\
`#>  preservation_score     tier`\
`#>               0.699   strong`\
`#>               0.672   strong`\
`#>               0.638   strong`\
`#>               0.487 moderate`\
`#>               0.445 moderate`
