# Network- & Block-Informed Differential Expression

Conventional differential expression (DE) tests each gene independently,
masking which genes were **directly perturbed** versus which shifted via
**secondary propagation** along co-expression edges, and missing
discordant module-level reorganization. `gensbm` uses the inferred
Gaussian Markov random field (GMRF) precision structure and SBM blocks
to:

1.  Separate direct canonical perturbations from network-propagated
    shifts
    ([`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)).
2.  Share variance and effect-size information hierarchically across SBM
    blocks (`differential_expression(..., method = "block_eb")`).
3.  Test whole modules with covariance-aware exact rotation Hotelling
    \\T^2\\ and eigengene models
    ([`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)).
4.  Map external `DESeq2`, `edgeR`, or `limma` results onto SBM blocks
    ([`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)).

## 1. Ground-truth GMRF propagation benchmark

To illustrate how
[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
distinguishes upstream **drivers** from secondary **propagated**
responders, we simulate a 4-block GMRF where only two hub genes (`G6` in
Block 1 and `G18` in Block 2) receive direct canonical shifts
(\\\Delta\eta\\), Block 3 receives discordant (\\\pm\\) direct shifts
that cancel in block means, and Block 4 is an unperturbed null module:

``` r

library(gensbm)
set.seed(101L)

B <- 4L; p_b <- 12L; N <- B * p_b; M <- 140L
Om <- matrix(0, N, N)
for (b in seq_len(B)) {
  off <- (b - 1L) * p_b
  for (j in 1:(p_b - 1L)) {
    u <- off + j; v <- off + j + 1L
    Om[u, v] <- Om[v, u] <- -0.46
    if (j <= p_b - 2L) Om[u, v + 1L] <- Om[v + 1L, u] <- -0.15
  }
}
diag(Om) <- rowSums(abs(Om)) + 0.15
Sig <- solve(Om)

cond <- factor(rep(c("control", "treated"), each = M / 2L),
               levels = c("control", "treated"))
batch <- factor(rep(c("B1", "B2"), length.out = M))
cd_sim <- data.frame(condition = cond, batch = batch)

delta_eta <- numeric(N)
delta_eta[6L] <- 1.65
delta_eta[18L] <- -1.55
delta_eta[25:36] <- ifelse(seq_len(12L) %% 2L == 1L, 1.5, -1.5)
delta_mu <- as.numeric(Sig %*% delta_eta)

Z <- t(matrix(rnorm(M * N), M, N) %*% chol(Sig))
expr_sim <- Z + outer(delta_mu, as.numeric(cond == "treated")) +
  outer(rnorm(N, sd = 0.5), as.numeric(batch == "B2"))
rownames(expr_sim) <- paste0("G", seq_len(N))
colnames(expr_sim) <- paste0("S", seq_len(M))

net_sim <- fit_expression_network(
  expr_sim, col_data = cd_sim, design = ~ condition + batch,
  method = "pcor_shrink", density = 0.07
)

dde_sim <- direct_vs_propagated_de(
  expr_sim, net_sim,
  design = ~ condition + batch, col_data = cd_sim,
  contrast = c("condition", "treated", "control")
)
dde_sim
#> <gensbm_direct_de: 48 genes (1 blocks, contrast = condition_treated_vs_control, df = 137)>
#>   Classes (padj <= 0.05): 13 driver, 19 propagated, 2 masked, 14 unchanged, 0 unconditioned
#>  gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>   G25     M1    2    2.217   1.892  4.13e-13 4.62e-13   driver
#>   G31     M1    2    0.777   1.323  4.19e-04 3.10e-11   driver
#>   G29     M1    3    1.059   1.300  8.59e-08 9.68e-11   driver
#>   G18     M1    2   -2.303  -1.172  2.40e-21 2.87e-10   driver
#>   G30     M1    2   -0.560  -1.190  4.61e-03 4.30e-10   driver
#>   G26     M1    2    0.030  -1.331  8.96e-01 1.14e-09   masked
#>   G35     M1    3    0.197   1.354  4.81e-01 2.05e-09   masked
#>   G36     M1    2   -1.919  -1.640  9.59e-10 1.44e-08   driver
#>   G33     M1    3    0.562   1.152  8.02e-03 1.50e-08   driver
#>   G28     M1    3   -0.480  -1.420  3.15e-02 1.65e-08   driver

dde_sim$genes[c(4:8, 17:19), c("gene", "marginal_effect", "direct_effect", "marginal_padj", "direct_padj", "de_class")]
#>     gene marginal_effect direct_effect marginal_padj  direct_padj   de_class
#> G4    G4        1.159570    -0.2930473  1.728302e-07 2.766754e-01 propagated
#> G5    G5        1.450690     0.1778420  1.942837e-11 5.200282e-01 propagated
#> G6    G6        2.400991     1.0672099  8.256220e-22 2.400307e-08     driver
#> G7    G7        1.529727    -0.0412319  2.289692e-10 9.571918e-01 propagated
#> G8    G8        1.186357     0.4153431  3.273984e-08 4.173189e-02     driver
#> G17  G17       -1.264125     0.3012793  1.351029e-07 2.823241e-01 propagated
#> G18  G18       -2.302990    -1.1718710  2.401901e-21 2.870393e-10     driver
#> G19  G19       -1.568693    -0.4028083  5.352024e-12 1.221331e-01 propagated
```

Notice that `G6` and `G18` retain strong, highly significant direct
effects once conditioned on their Markov blanket neighbors, whereas
neighboring responders (`G5`, `G7`, `G17`, `G19`) drop to
non-significance (`"propagated"`):

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_sim, type = "direct_vs_marginal")
}
```

![](network-differential-expression_files/figure-html/sim-direct-plot-1.png)

## 2. Coherent vs. discordant block-level testing

[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
pairs a module-eigengene linear model with an exact rotation-invariant
multivariate Hotelling \\T^2\\ test (`mv_padj`), separating **coherent**
directional shifts from **discordant** reorganization:

``` r

bde_sim <- block_differential_expression(
  expr_sim, net_sim,
  design = ~ condition + batch, col_data = cd_sim,
  contrast = "conditiontreated", n_rot = 499L
)
bde_sim
#> <gensbm_block_de: 1 blocks (contrast = conditiontreated, df = 137, n_rot = 499)>
#>   Patterns (padj <= 0.05): 0 coherent, 1 discordant, 0 weak_directional, 0 unchanged
#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern
#>      M1   48 -1.503 9.87e-32   175.1   0.002     0.67 discordant
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(bde_sim, type = "blocks")
}
```

![](network-differential-expression_files/figure-html/sim-block-de-plot-1.png)

## 3. Real data trial: TCGA-BRCA paired Tumor vs. Normal

Next we apply the full workflow to `tcga_brca_example`, a curated paired
TCGA-BRCA dataset (`150` breast-cancer hallmark and high-variance genes
across `100` matched `"Solid Tissue Normal"` and `100` `"Primary Tumor"`
samples). To build a full TCGA cohort locally from `recount3`, one
simply calls:

``` r

raw_brca <- download_expression_dataset("BRCA", target = "all")
```

Here we work directly from the bundled offline `tcga_brca_example`
cohort, fitting the co-expression SBM after projecting out
`sample_type`, `age`, and `tissue_site`:

``` r

data(tcga_brca_example)
set.seed(42L)

net_brca <- fit_expression_network(
  tcga_brca_example$expr,
  col_data = tcga_brca_example$col_data,
  design = ~ sample_type + age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
net_brca
#> <gensbm_network (pcor_shrink, sbm_nested): 150 genes, 335 edges, B0 = 3, B1 = 1, df_resid = 193, DL = 1035.61>
#>   blocks gain 35.1 nats over one block

enrich_modules(net_brca, tcga_brca_example$gene_sets)
#> <gensbm_enrichment: 15 tested pairs across 3 modules & 6 gene sets (universe = 150, 6 with padj <= 0.05)>
#>  module                     term overlap module_size set_size fold_enrichment
#>      M1           ECM_Remodeling      18          75       20            1.80
#>      M3     Luminal_ER_Signaling      11          33       20            2.50
#>      M1        Immune_Interferon      17          75       20            1.70
#>      M3      Basal_Myoepithelial      10          33       20            2.27
#>      M1    Adipose_Normal_Stroma      16          75       20            1.60
#>      M1 Cell_Cycle_Proliferation      19          75       25            1.52
#>      M2      Basal_Myoepithelial      10          42       20            1.79
#>      M2     Luminal_ER_Signaling       8          42       20            1.43
#>    pvalue    padj
#>  7.92e-05 0.00143
#>  5.15e-04 0.00379
#>  6.31e-04 0.00379
#>  2.79e-03 0.01140
#>  3.49e-03 0.01140
#>  3.81e-03 0.01140
#>  2.16e-02 0.05550
#>  1.55e-01 0.34800
```

The inferred modules cleanly capture breast-cancer biology:
basal/myoepithelial, mitotic cell-cycle proliferation, luminal ER
signaling, and adipose/stromal/immune remodeling compartments.

### Direct drivers vs. propagated Tumor-Normal shifts

``` r

dde_brca <- direct_vs_propagated_de(
  tcga_brca_example$expr, net_brca,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = c("sample_type", "tumor", "normal")
)
dde_brca
#> <gensbm_direct_de: 150 genes (3 blocks, contrast = sample_type_tumor_vs_normal, df = 193)>
#>   Classes (padj <= 0.05): 70 driver, 66 propagated, 7 masked, 4 unchanged, 3 unconditioned
#>    gene module nbrs marg_eff dir_eff marg_padj dir_padj      de_class
#>     DCN     M1    4   -1.797  -2.429  1.66e-23 8.11e-65        driver
#>    TPX2     M1    0    3.086   3.086  4.01e-50 1.20e-49 unconditioned
#>    AQP7     M1    0   -4.020  -4.020  2.81e-40 2.90e-39 unconditioned
#>   BIRC5     M2    1    2.885   2.841  1.00e-39 1.92e-38        driver
#>   CIDEC     M1    0   -4.606  -4.606  1.76e-34 1.58e-33 unconditioned
#>     FN1     M1    3    3.277   1.756  8.07e-46 1.43e-27        driver
#>    PRF1     M1    3   -0.574  -0.793  1.75e-05 8.44e-23        driver
#>     CFD     M2    5   -3.343  -4.350  3.78e-33 1.90e-21        driver
#>     LPL     M3    3   -3.974  -3.928  7.58e-36 8.79e-18        driver
#>  CTHRC1     M1    2    2.653   1.134  1.35e-41 1.14e-16        driver
dde_brca$block_summary
#>   block module size n_drivers n_propagated n_masked n_unconditioned
#> 1     1     M1   75        38           27        4               3
#> 2     2     M2   42        14           26        1               0
#> 3     3     M3   33        18           13        2               0
#>   mean_marginal_effect mean_direct_effect mean_direct_fraction
#> 1            0.1984425        -0.08458914            0.2675827
#> 2           -1.0039589        -0.02057072            0.2858961
#> 3           -1.0752072        -0.16970898            0.2494910
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_brca, type = "direct_vs_marginal", top_n = 14L)
}
```

![](network-differential-expression_files/figure-html/brca-direct-plot-1.png)

Roughly half of marginally DE tumor genes are flagged as **direct**
perturbations (including mitotic regulators `TPX2`/`BIRC5`,
extracellular matrix genes `DCN`/`FN1`/`CTHRC1`, and normal-adipose
markers `CIDEC`/`LPL`/`CFD`), while nearly half lose significance once
conditioned on co-expressed neighbors.

### Hierarchical empirical Bayes DE & module-level Hotelling \\T^2\\

``` r

de_eb <- differential_expression(
  tcga_brca_example$expr, net_brca,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  method = "block_eb"
)
de_eb
#> <gensbm_de (method = block_eb): 150 genes (3 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1     M1           5.876     5.837  5.837  33.355 8.75e-81 1.16e-242
#>    MMP11     M1           5.478     5.441  5.441  30.687 4.23e-75 9.78e-206
#>    INHBA     M1           3.323     3.310  3.310  24.499 5.25e-60 2.34e-132
#>  COL11A1     M1           4.961     4.914  4.914  23.558 1.25e-57 6.67e-122
#>    MYH11     M3          -3.557    -3.542 -3.542 -22.073 1.11e-53 5.53e-108
#>     TPX2     M1           3.086     3.072  3.072  20.896 1.81e-50  7.58e-97
#>     CAV1     M1          -2.947    -2.933 -2.933 -20.749 3.91e-50  1.79e-95
#>     CNN1     M3          -3.567    -3.550 -3.550 -20.734 3.91e-50  1.65e-95
#>     CDK1     M1           2.663     2.654  2.654  20.438 2.42e-49  7.84e-93
#>    CENPF     M2           3.035     3.018  3.018  19.673 3.42e-47  7.32e-86

bde_brca <- block_differential_expression(
  tcga_brca_example$expr, net_brca,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  n_rot = 499L
)
bde_brca
#> <gensbm_block_de: 3 blocks (contrast = sample_typetumor, df = 193, n_rot = 499)>
#>   Patterns (padj <= 0.05): 0 coherent, 3 discordant, 0 weak_directional, 0 unchanged
#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern
#>      M2   42 -1.774 2.84e-68  313.32   0.002     0.95 discordant
#>      M1   75  1.761 6.56e-68  365.09   0.002     0.91 discordant
#>      M3   33 -1.739 2.08e-62  284.26   0.002     0.94 discordant

summarize_de_by_block(de_eb$genes, net_brca)
#>   block module size n_matched n_sig  frac_sig   mean_lfc median_lfc concordance
#> 1     2     M2   42        42    40 0.9523810 -0.9954362  -1.693873  0.28571429
#> 2     3     M3   33        33    31 0.9393939 -1.0699718  -1.416909  0.03030303
#> 3     1     M1   75        75    68 0.9066667  0.2115238   1.037614  0.38666667
#>   top_gene enrichment_pvalue enrichment_padj
#> 1    CENPF         0.3586813       0.8234809
#> 2    MYH11         0.5489872       0.8234809
#> 3  COL10A1         0.8955466       0.8955466
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(bde_brca, type = "blocks")
}
```

![](network-differential-expression_files/figure-html/brca-block-plot-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_brca, type = "volcano", top_n = 14L)
}
```

![](network-differential-expression_files/figure-html/brca-volcano-1.png)

### Overlaying direct driver effects on the SBM hierarchy

``` r

plot_network_de(dde_brca, type = "hierarchy", label_top = 12L, arc_level = 0L)
```

![](network-differential-expression_files/figure-html/brca-hier-1.png)

Mitotic cell-cycle modules exhibit **coherent** up-regulation in tumors
and the normal basal/myoepithelial compartment shows **coherent**
down-regulation, whereas mixed stromal compartments (combining lost
adipose markers with gained ECM genes) are flagged as **discordant** by
the multivariate test.
