# Model selection, cross-validation and uncertainty

A network fit raises three questions that this vignette answers in turn:

1.  Does the network have modules at all, and which block model
    describes it best?
    ([`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md))
2.  How dense should the network be?
    ([`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md))
3.  How certain is each gene’s module?
    ([`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md))

It ends with two related tools:
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md),
which refines a fit, and
[`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md),
which checks modules in a second dataset.

## 1. Are there modules?

We use the 120 `control` samples of `example_expression`.
[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
fits four block models to the network, plus a single block with no
modules (`null`), and ranks them by description length. The models are a
nested and a flat SBM, which allow any pattern of connections between
blocks, and two planted-partition models (`pp`, `pp_uniform`), which
only allow blocks that connect mostly within themselves.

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
#> <gensbm_model_comparison (DC, MAP, weighted (real-exponential, discrete-binomial))>
#>       model B description_length   delta posterior_weight log_bf_vs_null
#>  pp_uniform 5            730.807   0.000         1.00e+00        114.526
#>          pp 5            744.165  13.358         1.58e-06        101.168
#>  sbm_nested 4            775.264  44.457         4.93e-20         70.069
#>    sbm_flat 4            782.102  51.295         5.28e-23         63.231
#>        null 1            845.333 114.526         1.83e-50          0.000
#> Best model: pp_uniform (modular structure supported over B = 1 null)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(cmp)
}
```

![](model-selection-cv-uncertainty_files/figure-html/model-cmp-1.png)

The shortest description is `pp_uniform`, with 5 blocks. `delta` is each
model’s extra description length in nats, and `log_bf_vs_null` is its
advantage over the single block. When no model beats the single block,
as on pure noise, `is_modular` is `FALSE`.

### One block at a time

[`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)
judges the whole partition.
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
looks at each block: how much of its edge weight stays inside it, tested
against a null that keeps every gene’s degree. It also takes any other
partition of the same genes through `blocks`, for example known
pathways:

``` r

ba_ctrl <- block_assortativity(net_ctrl)
ba_ctrl
#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>
#>   Global Newman r = 0.868 | Modularity Q = 0.689 | Internal stubs = 89.5%
#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated
#>  module size edges_in edges_out stub_frac assort affinity     padj        role
#>      M3   26       57         6     0.950  0.937     4.53 3.99e-56 assortative
#>      M1   26       60        14     0.896  0.864     3.82 2.56e-48 assortative
#>      M4   22       48        12     0.889  0.863     4.71 2.56e-48 assortative
#>      M2   24       58        15     0.885  0.851     3.87 3.73e-47 assortative
#>      M5   22       33        13     0.835  0.809     6.05 4.85e-43 assortative

# The simulated groups, on the same network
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

The scatter plot puts each block’s observed share of internal edge
weight against the share expected under the null. Blocks above the
diagonal connect within themselves more than expected:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba_ref, type = "scatter")
}
```

![](model-selection-cv-uncertainty_files/figure-html/block-assort-scatter-1.png)

The mixing matrix shows the same for every pair of blocks, as the
\\\log_2\\ ratio of observed to expected edge weight:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba_ref, type = "mixing", mixing_metric = "log2_affinity")
}
```

![](model-selection-cv-uncertainty_files/figure-html/block-assort-mixing-1.png)

## 2. How dense should the network be?

[`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md)
splits the samples into folds. For each fold it projects out the design
and scales the genes using the training samples only, fits the network,
and then scores it on the held-out samples:

- `mean_r2`: how well each gene is predicted from its network
  neighbours.
- `mean_loglik`: the Gaussian pseudo-log-likelihood.
- `mean_nmi`, `mean_ari`: how well the blocks agree between folds.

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
#>    0.045  0.4200 0.0154    0.4786     -1.1474        321     5.0   0.9469
#>    0.035  0.4187 0.0144    0.4780     -1.1368        250     4.8   0.9104
#>    0.060  0.4047 0.0176    0.4632     -1.1879        428     5.0   0.9547
#>    0.025  0.3904 0.0157    0.4513     -1.1519        178     4.8   0.8552
#>    0.080  0.3744 0.0210    0.4341     -1.2673        571     5.0   0.9548
#>    0.015  0.2889 0.0210    0.3387     -1.2289        107     1.0   0.0000
#>    0.010  0.1977 0.0136    0.1915     -1.2945         71     1.0   0.0000
#>  mean_ari mean_vi
#>    0.9486  0.1708
#>    0.8707  0.2748
#>    0.9565  0.1456
#>    0.8090  0.4450
#>    0.9568  0.1453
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

Prediction of held-out samples is best at density 0.045 (\\R^2 = 0.42\\,
with 5.0 blocks on average and \\\text{NMI} = 0.95\\ between folds). The
blocks agree best between folds at density 0.080 (\\\text{NMI} =
0.95\\).

- The sparsest network (0.010) has too few edges: \\R^2 = 0.20\\, and
  1.0 blocks on average.
- The densest (0.080) has edges that do not help prediction: \\R^2 =
  0.37\\, with \\\text{NMI} = 0.95\\.

## 3. How certain are the modules?

A fitted partition is one point of the posterior. How certain a gene’s
module looks depends on where you look: within the partition a single
chain explores, or across all the partitions the data support about
equally.
[`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
runs several MCMC chains (`chains = 4` by default), each started from an
independent fit, pools their samples and clusters them into posterior
modes. Chains start from fresh fits, so this uses a general SBM
(planted-partition fits run a single chain).

``` r

set.seed(3)
net_gen <- fit_expression_network(
  expr_ctrl, col_data = cd_ctrl, design = ~ batch,
  method = "pcor_shrink", density = 0.040, blocks = "general"
)
post <- sample_module_posterior(net_gen, nsamples = 25L, thin = 2L, burnin = 10L)
post
#> <gensbm_posterior: 100 samples, K = 2 modes [multimodal], B = 5, core = 118, bridge = 2, mean certainty = 0.989>
#>  mode n_samples sample_share chains B mean_dl entropy log_evidence
#>     1        69         0.69      4 5    1151  10.990        -1140
#>     2        31         0.31      2 4    1150   6.348        -1144
#>  evidence_weight uncertainty
#>          0.98404    0.011232
#>          0.01596    0.008602
#>   modules found in every substantial mode (mean Jaccard >= 0.8): 3 of 5; genes stable across modes (>= 0.8): 120 of 120
post$chain_modes
#>      mode
#> chain  1  2
#>     1 25  0
#>     2 25  0
#>     3 11 14
#>     4  8 17
post$module_robustness
#>   module size robustness min_jaccard
#> 1      2   26        1.0         1.0
#> 2      3   26        1.0         1.0
#> 3      1   24        1.0         1.0
#> 4      4   22        0.5         0.5
#> 5      5   22        0.5         0.5
```

`mode_table` lists the modes the chains found, and `chain_modes` shows
which chain sampled which mode. Here the chains found 2 modes, and 3 of
the 5 modules are found in every substantial mode (`module_robustness`:
each module’s best Jaccard overlap with a block of every other mode).
The others are grouped differently in different modes: the data support
more than one reading of them. 120 of 120 genes stay with the bulk of
their module across modes. A merge keeps every gene with its module’s
bulk, so `cross_mode_stability` can stay high while `module_robustness`
flags the modules that are not separable. Report the robust modules.

Real cohorts can be much less stable. On a 1000-gene network of GTEx
liver, four chains found four modes and no chain moved between them.
None of the eight modules reached a mean Jaccard of 0.8, although every
gene looked confident within its own mode (mean `max_prob` 0.77).
Certainty within one mode is not evidence that a module is real.
Agreement across modes is.

Per-gene certainty is conditional on the primary mode, so read
`max_prob` together with `cross_mode_stability`:

``` r

head(post$gene_certainty[order(post$gene_certainty$max_prob), ], 8L)
#>       gene consensus_block  max_prob   entropy second_block second_prob   role
#> 115    MYC               3 0.5362319 0.6905194            1  0.46376812 bridge
#> 116   MTOR               3 0.5362319 0.9143235            1  0.37681159 bridge
#> 118  NFKB1               5 0.8840580 0.3587610            3  0.11594203   core
#> 114 SREBF6               5 0.8985507 0.3975363            3  0.05797101   core
#> 95  HSP70A               5 0.9565217 0.1788449            4  0.04347826   core
#> 97  HSP70C               5 0.9565217 0.1788449            4  0.04347826   core
#> 69  RAD51E               3 0.9710145 0.1311978            5  0.02898551   core
#> 77   IFIT5               4 0.9710145 0.1311978            5  0.02898551   core
#>     cross_mode_stability
#> 115                    1
#> 116                    1
#> 118                    1
#> 114                    1
#> 95                     1
#> 97                     1
#> 69                     1
#> 77                     1
plot(post, max_genes = 35L)
```

![](model-selection-cv-uncertainty_files/figure-html/posterior-genes-1.png)

## 4. Refining a fit

The default fit is a fast greedy search, which can stop at a partition
that is not the best one.
[`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md)
continues the search from a fitted network. Its methods are
`"equilibrate"` (MCMC until the chain has equilibrated), `"anneal"`
(MCMC while the temperature is lowered), `"mcmc"` (a fixed number of
sweeps) and `"restarts"` (several perturbed runs, keeping the best).
With `quench = TRUE` it finishes with greedy merge-split moves.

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
#> [1] 730.8069
#> 
#> $dl_after
#> [1] 730.8069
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

`dS` is the change in description length. Here it is zero: the greedy
fit was already at the best partition the annealing found.

Polishing can also run as part of the fit:

``` r

# Equilibrate and quench as part of the fit
net <- fit_expression_network(
  expr, col_data = meta, design = ~ batch,
  polish = "equilibrate",
  polish_args = list(wait = 100L, nbreaks = 2L, history = TRUE)
)

# Restarts, or joint refinement of network and blocks (mdl_cov, shrink_cov)
net_rst <- polish_network(net, method = "restarts", nruns = 5L)
net_jnt <- polish_network(net, method = "anneal", joint = TRUE, expr = expr)
```

## 5. Are the modules preserved in other samples?

[`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md)
takes a fitted network and a second dataset, here the `treated` samples.
It fits a network to the second dataset and compares the two: agreement
of the partitions (NMI), overlap of each module’s genes and edges, and
how well the first network predicts expression in the second dataset.

``` r

expr_treat <- example_expression$expr[, !idx_ctrl]
cd_treat <- example_expression$col_data[!idx_ctrl, ]

pres <- module_preservation(
  net_ctrl, expr_treat, col_data = cd_treat, design = ~ batch,
  density = 0.040
)
pres
#> <gensbm_preservation: 120 shared genes | global NMI = 0.908, ARI = 0.902, edge Jaccard = 0.463, held-out R^2 = 0.450>
#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test
#>      M1          26        0.962       7.78e-24        0.700        0.514
#>      M2          24        1.000       2.30e-24        0.691        0.474
#>      M4          22        0.917       2.73e-21        0.292        0.158
#>      M3          26        0.923       2.49e-22        0.568        0.489
#>      M5          22        0.800       6.55e-17        0.500        0.593
#>  preservation_score z_summary   tier
#>               0.692    18.228 strong
#>               0.671    16.277 strong
#>               0.500    16.182 strong
#>               0.635    15.281 strong
#>               0.436    14.167 strong
```
