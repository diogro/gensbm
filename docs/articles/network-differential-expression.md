# Differential expression with the network

A differential expression (DE) analysis tests each gene by itself. When
genes are linked, a change in one gene moves its neighbours too, so a
gene-by-gene test cannot tell the genes a treatment acts on from the
genes that follow them. `gensbm` uses the fitted network and its blocks
in four ways:

1.  [`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
    tests each gene’s change again after conditioning on its network
    neighbours, to separate direct changes from changes that arrive
    through the network.
2.  `differential_expression(..., method = "block_eb")` shrinks gene
    effects towards their block’s mean.
3.  [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
    tests each block as a whole, in two ways: through its eigengene, and
    with a multivariate test that also detects genes moving in opposite
    directions.
4.  [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
    summarizes results from `DESeq2`, `edgeR` or `limma` by block.

## 1. A simulation with known direct effects

We simulate four chains of 12 linked genes. The treatment acts directly
on two genes only, `G6` in the first chain and `G18` in the second. In
the third chain it acts on every gene, with alternating signs. The
fourth chain is untouched. Because the genes are linked, the neighbours
of `G6` and `G18` also change in mean.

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

`marginal_effect` is the usual DE estimate, and `direct_effect` is the
estimate given the gene’s neighbours. A gene significant in both is a
`"driver"`, and a gene significant only marginally is `"propagated"`.
For the two genes the treatment acts on: `G6` is `driver`, `G18` is
`driver`. For their neighbours: `G5` is `propagated`, `G7` is
`propagated`, `G17` is `propagated`, `G19` is `propagated`. A gene
significant only after conditioning is `"masked"`: its direct change was
hidden by an opposite change arriving through its neighbours, as happens
in the third chain.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_sim, type = "direct_vs_marginal")
}
```

![](network-differential-expression_files/figure-html/sim-direct-plot-1.png)

## 2. Testing whole blocks

[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
runs two tests per block. The eigengene test (`me_padj`) detects a block
whose genes shift in one direction. The multivariate test (`mv_padj`, a
Hotelling \\T^2\\ calibrated by rotations) also detects a block whose
genes shift in different directions. A block significant in both, with
most genes moving the same way, is `"coherent"`. A block significant in
the multivariate test without that agreement is `"discordant"`.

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

The network fit found one block here, not four, so the test sees all 48
genes as one block. It calls the block discordant, because the genes
change in both directions.

## 3. TCGA breast cancer: tumour against normal

`tcga_brca_example` holds 150 genes in 100 tumour and 100 normal breast
samples from the same donors. The genes come from six hallmark gene sets
plus high-variance genes. To build the full cohort from `recount3`:

``` r

raw_brca <- download_expression_dataset("BRCA", target = "all")
```

Here we use the bundled data. The network is fitted after projecting out
`sample_type`, `age` and `tissue_site`:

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

The network has 3 blocks. They are broad: one block is enriched in 4 of
the six gene sets. The blocks group genes by their direct links, not by
co-variation. For the finer co-expression modules of these data, see the
[functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article.

### Direct and propagated changes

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

Of the 139 genes that differ between tumour and normal in the usual
test, 70 still differ given their neighbours (`"driver"`) and 66 do not
(`"propagated"`). 3 have no neighbours in the network, so there is
nothing to condition on, and they are labelled `"unconditioned"`, not
drivers.

### Shrinkage within blocks and tests of whole blocks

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

### Direct effects on the network

``` r

plot_network_de(dde_brca, type = "hierarchy", label_top = 12L, arc_level = 0L)
```

![](network-differential-expression_files/figure-html/brca-hier-1.png)

Of the 3 blocks, 0 are coherent and 3 are discordant. A discordant block
holds genes that go up in tumours together with genes that go down,
which is expected when blocks are as broad as these.
