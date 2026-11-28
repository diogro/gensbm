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

``` r

library(gensbm)
set.seed(42L)
data(example_expression)

idx_ctrl <- example_expression$col_data$condition == "control"
expr_ctrl <- example_expression$expr[, idx_ctrl]
cd_ctrl <- example_expression$col_data[idx_ctrl, ]

net_ctrl <- fit_expression_network(
  expr_ctrl, col_data = cd_ctrl, design = ~ batch,
  method = "pcor_shrink", density = 0.040
)

cmp <- compare_expression_models(net_ctrl)
cmp
#> <gensbm_model_comparison (DC, MAP, weighted (real-normal, discrete-binomial))>
#>       model B description_length   delta posterior_weight log_bf_vs_null
#>  pp_uniform 5            750.828   0.000         1.00e+00        143.390
#>          pp 5            761.445  10.617         2.45e-05        132.774
#>    sbm_flat 2            831.237  80.409         1.20e-35         62.981
#>  sbm_nested 2            843.260  92.432         7.20e-41         50.958
#>        null 1            894.218 143.390         5.33e-63          0.000
#> Best model: pp_uniform (modular structure supported over B = 1 null)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(cmp)
}
```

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

``` r

ba_ctrl <- block_assortativity(net_ctrl)
ba_ctrl
#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>
#>   Global Newman r = 0.868 | Modularity Q = 0.689 | Internal stubs = 89.5%
#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated
#>  module size edges_in edges_out stub_frac assort affinity     padj        role
#>      M2   26       57         6     0.950  0.937     4.53 3.99e-56 assortative
#>      M4   26       60        14     0.896  0.864     3.82 2.56e-48 assortative
#>      M3   22       48        12     0.889  0.863     4.71 2.56e-48 assortative
#>      M5   24       58        15     0.885  0.851     3.87 3.73e-47 assortative
#>      M1   22       33        13     0.835  0.809     6.05 4.85e-43 assortative

# Evaluate a custom named partition on the same control graph
ref_labels <- factor(
  example_expression$true_blocks,
  levels = 1:5,
  labels = c("Ribosome", "OxPhos", "CellCycle", "Immune", "Stress")
)
ba_ref <- block_assortativity(net_ctrl, blocks = ref_labels)
ba_ref
#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>
#>   Global Newman r = 0.850 | Modularity Q = 0.674 | Internal stubs = 88.1%
#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated
#>     module size edges_in edges_out stub_frac assort affinity     padj
#>     OxPhos   25       56         7     0.941  0.926     4.52 7.58e-55
#>   Ribosome   26       60        14     0.896  0.864     3.82 3.83e-48
#>     Immune   23       49        15     0.867  0.835     4.39 2.70e-45
#>  CellCycle   25       58        17     0.872  0.833     3.75 3.01e-45
#>     Stress   21       29        15     0.795  0.764     6.23 1.17e-38
#>         role
#>  assortative
#>  assortative
#>  assortative
#>  assortative
#>  assortative
```

Comparing observed internal connectivity against the configuration-model
null shows every module clearly above the diagonal:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba_ref, type = "scatter")
}
```

![](model-selection-cv-uncertainty_files/figure-html/block-assort-scatter-1.png)

The block-to-block \\\log_2\\ affinity matrix highlights strong
self-block enrichment along the diagonal and selective cross-module
depletion:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba_ref, type = "mixing", mixing_metric = "log2_affinity")
}
```

![](model-selection-cv-uncertainty_files/figure-html/block-assort-mixing-1.png)

## 2. Leakage-free K-fold cross-validation

[`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
repeats fixed-effect projection and scaling strictly within each
training fold, then evaluates held-out node-wise ridge \\R^2\\, Gaussian
pseudo-log-likelihood, and cross-fold partition stability (NMI, ARI):

``` r

cv_res <- cv_expression_network(
  expr_ctrl,
  col_data = cd_ctrl,
  design = ~ batch,
  k = 5L,
  method = "pcor_shrink",
  density = c(0.010, 0.015, 0.025, 0.035, 0.045, 0.060, 0.080),
  seed = 42L
)
cv_res
#> <gensbm_cv (5-fold, method = pcor_shrink, blocks = auto, best density = 0.045)>
#>  density mean_r2  sd_r2 median_r2 mean_loglik mean_edges mean_B0 mean_nmi
#>    0.045  0.4200 0.0154    0.4786     -1.1474        321     4.6   0.8487
#>    0.035  0.4187 0.0144    0.4780     -1.1368        250     5.0   0.9368
#>    0.060  0.4047 0.0176    0.4632     -1.1879        428     4.2   0.7584
#>    0.025  0.3904 0.0157    0.4513     -1.1519        178     4.6   0.8303
#>    0.080  0.3744 0.0210    0.4341     -1.2673        571     4.6   0.7116
#>    0.015  0.2889 0.0210    0.3387     -1.2289        107     1.0   0.0000
#>    0.010  0.1977 0.0136    0.1915     -1.2945         71     1.0   0.0000
#>  mean_ari mean_vi
#>    0.7713  0.4470
#>    0.9381  0.2033
#>    0.6237  0.6330
#>    0.7456  0.4988
#>    0.6142  0.8706
#>    0.0000  0.0000
#>    0.0000  0.0000

best_cv <- cv_res$summary[1L, ]
peak_nmi <- cv_res$summary[which.max(cv_res$summary$mean_nmi), ]
sparse_edge <- cv_res$summary[which.min(cv_res$summary$density), ]
dense_edge <- cv_res$summary[which.max(cv_res$summary$density), ]

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(cv_res)
}
```

![](model-selection-cv-uncertainty_files/figure-html/cv-1.png)

Held-out predictive accuracy peaks at density `0.045` (\\R^2 = 0.42\\,
\\\text{NMI} = 0.85\\, mean \\B_0 = 4.6\\), while partition stability
reaches \\\text{NMI} = 0.94\\ at density `0.035`. Overly sparse graphs
(0.010, where folds collapse toward \\B_0 = 1.0\\ and \\\text{NMI} =
0.00\\) underfit true co-expression edges (\\R^2 = 0.20\\), whereas
overly dense graphs (0.080) degrade both held-out \\R^2\\ (0.37) and
fold stability (\\\text{NMI} = 0.71\\) as spurious edges dilute modules.

## 3. Posterior module sampling & core vs. bridge genes

``` r

post <- sample_module_posterior(net_ctrl, nsamples = 25L, thin = 2L, burnin = 10L)
post
#> <gensbm_posterior: 25 samples, K = 1 mode, B = 5, core = 118, bridge = 2, mean certainty = 0.993>
#>  mode  M weight B uncertainty posterior_entropy description_length
#>     1 25      1 5       0.007          2.334418           1262.149

head(post$gene_certainty[order(post$gene_certainty$max_prob), ], 8L)
#>      gene consensus_block max_prob   entropy second_block second_prob   role
#> 120 HIF1A               2     0.56 1.2527608            4        0.20 bridge
#> 119 SIRT1               2     0.68 0.7474359            1        0.28 bridge
#> 118 NFKB1               1     0.92 0.3342211            2        0.04   core
#> 1    RPL1               4     1.00 0.0000000            2        0.00   core
#> 2    RPL2               4     1.00 0.0000000            2        0.00   core
#> 3    RPL3               4     1.00 0.0000000            2        0.00   core
#> 4    RPL4               4     1.00 0.0000000            2        0.00   core
#> 5    RPL5               4     1.00 0.0000000            2        0.00   core
plot(post, max_genes = 35L)
```

![](model-selection-cv-uncertainty_files/figure-html/posterior-1.png)

## 4. Polishing complex SBM partitions (`polish_network()`)

On large or rugged co-expression landscapes, fast greedy minimization
can settle into local minima.
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
refines any fitted SBM or planted-partition state using
finite-temperature equilibration (`"equilibrate"`), simulated annealing
(`"anneal"`), fixed-temperature sweeps (`"mcmc"`), or multi-start
`"restarts"` followed by a zero-temperature merge-split quench:

``` r

net_polished <- polish_network(
  net_ctrl,
  method = "anneal",
  beta_range = c(1, 10),
  niter = 10L,
  wait = 15L,
  nbreaks = 1L,
  max_niter = 40L,
  quench = TRUE,
  history = TRUE
)
net_polished$polish[c("method", "dl_before", "dl_after", "dS", "B0_before", "B0_after")]
#> $method
#> [1] "anneal"
#> 
#> $dl_before
#> [1] 750.828
#> 
#> $dl_after
#> [1] 750.828
#> 
#> $dS
#> [1] 0
#> 
#> $B0_before
#> [1] 5
#> 
#> $B0_after
#> [1] 5

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_polish_history(net_polished)
}
```

![](model-selection-cv-uncertainty_files/figure-html/polish-1.png)

Polishing can also be enabled inline during initial fitting:

``` r

# Equilibration + quench directly during network fitting
net <- fit_expression_network(
  expr, col_data = meta, design = ~ batch,
  polish = "equilibrate",
  polish_args = list(wait = 100L, nbreaks = 2L, history = TRUE)
)

# Multi-start restarts or coupled dynamics refinement (for mdl_cov / shrink_cov)
net_rst <- polish_network(net, method = "restarts", nruns = 5L)
net_jnt <- polish_network(net, method = "anneal", joint = TRUE, expr = expr)
```

## 5. Cross-cohort module preservation

[`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
evaluates how strongly modules discovered in `control` samples replicate
in `treated` samples across partition NMI, gene overlap, edge Jaccard,
and out-of-sample predictive \\R^2\\:

``` r

expr_treat <- example_expression$expr[, !idx_ctrl]
cd_treat <- example_expression$col_data[!idx_ctrl, ]

pres <- module_preservation(
  net_ctrl, expr_treat, col_data = cd_treat, design = ~ batch,
  density = 0.040
)
pres
#> <gensbm_preservation: 120 shared genes | global NMI = 0.900, ARI = 0.900, edge Jaccard = 0.463, held-out R^2 = 0.450>
#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test
#>      M5          24        1.000       2.30e-24        0.691        0.474
#>      M4          26        0.962       7.78e-24        0.700        0.514
#>      M2          26        0.923       2.49e-22        0.568        0.489
#>      M3          22        0.880       2.28e-20        0.292        0.158
#>      M1          22        0.833       8.71e-18        0.500        0.593
#>  preservation_score z_summary   tier
#>               0.671    18.288 strong
#>               0.692    17.638 strong
#>               0.635    14.877 strong
#>               0.492    12.530 strong
#>               0.443    11.621 strong
```
