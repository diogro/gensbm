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
[`data`](https://rdrr.io/r/utils/data.html)`(``example_expression``)`\
\
`idx_ctrl`` ``<-`` ``example_expression``$``col_data``$``condition`` ``==`` ``"control"`\
`expr_ctrl`` ``<-`` ``example_expression``$``expr``[``, ``idx_ctrl``]`\
`cd_ctrl`` ``<-`` ``example_expression``$``col_data``[``idx_ctrl``, ``]`\
\
`net_ctrl`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr_ctrl``, col_data ``=`` ``cd_ctrl``, design ``=`` ``~`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``, density ``=`` ``0.025`\
`)`\
\
`cmp`` ``<-`` `[`compare_expression_models`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)`(``net_ctrl``)`\
`cmp`\
`#> <gensbm_model_comparison (DC, MAP, weighted (real-normal))>`\
`#>       model B description_length  delta posterior_weight log_bf_vs_null`\
`#>          pp 2            680.396  0.000         9.90e-01         31.132`\
`#>    sbm_flat 3            685.061  4.665         9.33e-03         26.467`\
`#>  sbm_nested 3            688.111  7.715         4.42e-04         23.417`\
`#>  pp_uniform 2            704.532 24.135         3.26e-11          6.997`\
`#>        null 1            711.528 31.132         2.99e-14          0.000`\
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
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.84), N = 120, E = 178>`\
`#>   Global Newman r = 0.428 | Modularity Q = 0.337 | Internal stubs = 55.1%`\
`#>   Roles: 3 assortative, 2 neutral, 0 disassortative, 0 isolated`\
`#>  module size edges_in edges_out stub_frac assort affinity     padj        role`\
`#>      M4   29       39        15     0.839  0.782     3.21 5.98e-25 assortative`\
`#>      M1   25       32        14     0.821  0.770     3.74 1.36e-24 assortative`\
`#>      M5   26       11        42     0.344  0.200     1.91 1.12e-02 assortative`\
`#>      M2   13        4        31     0.205  0.107     1.87 1.73e-01     neutral`\
`#>      M3   27       12        58     0.293  0.081     1.27 2.63e-01     neutral`\
\
`# Evaluate a custom named partition on the same control graph`\
`ref_labels`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`\
`  ``example_expression``$``true_blocks``,`\
`  levels ``=`` ``1``:``5``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Ribosome"``, ``"OxPhos"``, ``"CellCycle"``, ``"Immune"``, ``"Stress"``)`\
`)`\
`ba_ref`` ``<-`` `[`block_assortativity`](https://diogro.github.io/gensbm/reference/block_assortativity.md)`(``net_ctrl``, blocks ``=`` ``ref_labels``)`\
`ba_ref`\
`#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 178>`\
`#>   Global Newman r = 0.731 | Modularity Q = 0.579 | Internal stubs = 78.7%`\
`#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated`\
`#>     module size edges_in edges_out stub_frac assort affinity     padj`\
`#>     Stress   21       29        11     0.841  0.802     4.34 2.59e-26`\
`#>  CellCycle   25       30        12     0.833  0.791     4.12 6.69e-26`\
`#>   Ribosome   26       35        14     0.833  0.782     3.53 1.83e-25`\
`#>     OxPhos   25       34        16     0.810  0.751     3.43 1.03e-23`\
`#>     Immune   23       12        23     0.511  0.436     3.87 3.90e-09`\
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
`  k ``=`` ``3L``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.012``, ``0.025``, ``0.050``, ``0.100``)``,`\
`  seed ``=`` ``42L`\
`)`\
`cv_res`\
`#> <gensbm_cv (3-fold, method = pcor_shrink, blocks = auto, best density = 0.025)>`\
`#>  density mean_r2  sd_r2 median_r2 mean_loglik mean_edges mean_B0 mean_nmi`\
`#>    0.025  0.4343 0.0046    0.5411     -1.1200        178  5.3333   0.3913`\
`#>    0.012  0.4293 0.0086    0.5342     -1.1146         86  4.0000   0.6167`\
`#>    0.050  0.3673 0.0102    0.4922     -1.2398        357  5.3333   0.3577`\
`#>    0.100  0.2688 0.0259    0.4186     -1.5100        714  4.3333   0.2598`\
`#>  mean_ari mean_vi`\
`#>    0.2594  1.9068`\
`#>    0.5245  1.0194`\
`#>    0.1638  1.9683`\
`#>    0.1036  1.5175`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``cv_res``)`\
`}`

![](model-selection-cv-uncertainty_files/figure-html/cv-1.png)

Held-out predictive accuracy (\\(R^2 \approx 0.43\\)) and partition
stability (\\(\text{NMI} \approx 0.49\\)) peak cleanly near the planted
sparse density (`0.025`) before degrading as over-dense edges
(`0.05`–`0.10`) introduce noise.

## 3. Posterior module sampling & core vs. bridge genes

\
`post`` ``<-`` `[`sample_module_posterior`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)`(``net_ctrl``, nsamples ``=`` ``25L``, thin ``=`` ``2L``, burnin ``=`` ``10L``)`\
`post`\
`#> <gensbm_posterior: 25 samples, K = 1 mode, B = 5, core = 107, bridge = 13, mean certainty = 0.938>`\
`#>  mode  M weight B uncertainty posterior_entropy description_length`\
`#>     1 25      1 5  0.06233333          17.30226           1583.641`\
\
[`head`](https://rdrr.io/r/utils/head.html)`(``post``$``gene_certainty``[`[`order`](https://rdrr.io/r/base/order.html)`(``post``$``gene_certainty``$``max_prob``)``, ``]``, ``8L``)`\
`#>     gene consensus_block max_prob   entropy second_block second_prob   role`\
`#> 77 IFIT5               1     0.28 1.5684706            5        0.24 bridge`\
`#> 86  ISG6               1     0.28 1.5684706            5        0.24 bridge`\
`#> 23 RPS11               3     0.40 1.0768187            2        0.36 bridge`\
`#> 84  ISG4               1     0.40 1.3551616            5        0.32 bridge`\
`#> 20  RPS8               3     0.60 0.6730117            2        0.40 bridge`\
`#> 27 NDUF3               3     0.64 0.6534182            2        0.36 bridge`\
`#> 32 NDUF8               2     0.64 0.7789977            3        0.32 bridge`\
`#> 87  ISG7               3     0.64 0.8441124            4        0.28 bridge`\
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
`#> [1] 567.3032`\
`#> `\
`#> $dl_after`\
`#> [1] 556.0968`\
`#> `\
`#> $dS`\
`#> [1] -11.20642`\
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
`  density ``=`` ``0.025`\
`)`\
`pres`\
`#> <gensbm_preservation: 120 shared genes | global NMI = 0.288, ARI = 0.208, edge Jaccard = 0.447, held-out R^2 = 0.473>`\
`#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test`\
`#>      M1          25        0.442       8.57e-07        0.706        0.530`\
`#>      M4          29        0.320       3.88e-03        0.689        0.600`\
`#>      M2          13        0.167       5.18e-02        0.667        0.479`\
`#>      M5          26        0.292       6.08e-03        0.421        0.389`\
`#>      M3          27        0.286       7.46e-03        0.278        0.362`\
`#>  preservation_score     tier`\
`#>               0.499 moderate`\
`#>               0.480 moderate`\
`#>               0.359 moderate`\
`#>               0.339 moderate`\
`#>               0.211     weak`
