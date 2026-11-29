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

We simulate four groups of 12 genes. Within a group, about a third of
the gene pairs are directly linked; there are no links between groups.
The treatment acts directly on:

- one gene in group 1 and one gene in group 2, the most connected gene
  of each (`driver_genes`);
- every gene of group 3, with alternating signs;
- no gene of group 4.

Because the genes are linked, the neighbours of the two driver genes
also change in mean.

``` r

library(gensbm)
set.seed(101L)

B <- 4L; p_b <- 12L; N <- B * p_b; M <- 200L
group <- rep(seq_len(B), each = p_b)
Om <- matrix(0, N, N)
for (b in seq_len(B)) {
  pairs <- utils::combn(which(group == b), 2L)
  linked <- pairs[, runif(ncol(pairs)) < 0.3, drop = FALSE]
  Om[t(linked)] <- Om[t(linked[2:1, , drop = FALSE])] <- -0.2
}
diag(Om) <- rowSums(abs(Om)) + 0.15
Sig <- solve(Om)
rownames(Om) <- colnames(Om) <- paste0("G", seq_len(N))

n_links <- rowSums(Om != 0) - 1
drivers <- c(which(group == 1L)[which.max(n_links[group == 1L])],
             which(group == 2L)[which.max(n_links[group == 2L])])
driver_genes <- rownames(Om)[drivers]
neighbour_genes <- setdiff(rownames(Om)[colSums(Om[drivers, ] != 0) > 0], driver_genes)

cond <- factor(rep(c("control", "treated"), each = M / 2L),
               levels = c("control", "treated"))
batch <- factor(rep(c("B1", "B2"), length.out = M))
cd_sim <- data.frame(condition = cond, batch = batch)

delta_eta <- numeric(N)
delta_eta[drivers] <- c(1.6, -1.6)
delta_eta[group == 3L] <- ifelse(seq_len(p_b) %% 2L == 1L, 1.6, -1.6)
delta_mu <- as.numeric(Sig %*% delta_eta)

Z <- t(matrix(rnorm(M * N), M, N) %*% chol(Sig))
expr_sim <- Z + outer(delta_mu, as.numeric(cond == "treated")) +
  outer(rnorm(N, sd = 0.5), as.numeric(batch == "B2"))
rownames(expr_sim) <- rownames(Om)
colnames(expr_sim) <- paste0("S", seq_len(M))

set.seed(1L)
net_sim <- fit_expression_network(
  expr_sim, col_data = cd_sim, design = ~ condition + batch,
  method = "pcor_shrink", density = 0.12
)
net_sim
#> <gensbm_network (pcor_shrink, pp_uniform): 48 genes, 135 edges, B0 = 4, df_resid = 197, DL = 256.34>
#>   blocks gain 9.8 nats over one block
table(block = net_sim$blocks, group)
#>      group
#> block  1  2  3  4
#>     1  0 12  0  0
#>     2  0  0  0 12
#>     3  0  0 12  0
#>     4 12  0  0  0
```

The network’s blocks are the simulated groups. Now the test:

``` r

dde_sim <- direct_vs_propagated_de(
  expr_sim, net_sim,
  design = ~ condition + batch, col_data = cd_sim,
  contrast = c("condition", "treated", "control")
)
dde_sim
#> <gensbm_direct_de: 48 genes (4 blocks, contrast = condition_treated_vs_control, df = 197)>
#>   Classes (padj <= 0.05): 11 driver, 21 propagated, 1 masked, 15 unchanged, 0 unconditioned
#>  gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>   G30     M3   10   -2.648  -4.076  5.19e-20 1.36e-16   driver
#>   G34     M3   13   -3.336  -2.454  3.75e-40 6.09e-12   driver
#>   G35     M3   11    1.952   2.453  1.92e-24 1.15e-11   driver
#>   G28     M3   13   -1.393  -3.186  3.59e-08 2.03e-10   driver
#>   G33     M3   11    2.976   3.242  4.18e-27 4.96e-10   driver
#>    G6     M4   11    2.255   1.417  6.47e-28 1.12e-09   driver
#>   G15     M1   10   -2.155  -1.217  1.51e-28 1.07e-08   driver
#>   G36     M3   15   -3.644  -2.635  1.77e-40 2.57e-08   driver
#>   G29     M3   11    3.057   2.380  1.07e-31 1.60e-07   driver
#>   G31     M3   11    0.281   1.731  1.77e-01 3.03e-04   masked

g <- dde_sim$genes
g$role <- ifelse(g$gene %in% driver_genes, "acted on (groups 1, 2)",
          ifelse(g$gene %in% neighbour_genes, "neighbour of a driver",
          ifelse(group == 3L, "acted on (group 3)",
          ifelse(group == 4L, "group 4", "rest of groups 1, 2"))))
table(role = g$role, class = g$de_class)
#>                         class
#> role                     driver masked propagated unchanged
#>   acted on (group 3)          9      1          2         0
#>   acted on (groups 1, 2)      2      0          0         0
#>   group 4                     0      0          0        12
#>   neighbour of a driver       0      0         11         0
#>   rest of groups 1, 2         0      0          8         3
```

`marginal_effect` is the usual DE estimate, and `direct_effect` is the
estimate given the gene’s neighbours. The neighbours are not taken from
the fitted network as it is. The function splits the samples in two,
selects edges on one half and tests on the other, both ways, and
combines the two tests (`cross_fit = TRUE`). It selects twice as many
edges as the network has, because a network estimated on half the
samples misses links. An edge selected on the same samples it is tested
on would make genes next to a strongly changed gene look like drivers.
The classes are:

- `"driver"`: significant in both. The treatment acts on the gene.
- `"propagated"`: significant only marginally. The change arrives
  through the neighbours.
- `"masked"`: significant only after conditioning. A direct change was
  hidden by an opposite change arriving through the neighbours.

Both genes the treatment acts on in groups 1 and 2 are classed driver.
Of their 11 neighbours, 11 are classed propagated. In group 3, where the
treatment acts on every gene, 10 of 12 genes are classed driver or
masked. In group 4, where it acts on none, 0 of 12 genes are given a
class other than unchanged.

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
#> <gensbm_block_de: 4 blocks (contrast = conditiontreated, df = 197, n_rot = 499)>
#>   Patterns (padj <= 0.05): 2 coherent, 1 discordant, 0 weak_directional, 1 unchanged
#>  module size me_eff   me_padj mv_stat mv_padj frac_sig    pattern
#>      M3   12 -1.890 1.64e-101  719.72 0.00267     0.92 discordant
#>      M1   12 -1.127  5.78e-18  109.94 0.00267     1.00   coherent
#>      M4   12  1.061  2.54e-16   97.84 0.00267     0.75   coherent
#>      M2   12 -0.108  4.48e-01    9.80 0.64200     0.00  unchanged
```

The blocks of groups 1 and 2, where one gene pulls its neighbours along,
are coherent and coherent. The block of group 3, with its alternating
changes, is discordant: its eigengene test alone would have missed or
understated it. The block of group 4 is unchanged.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(bde_sim, type = "blocks")
}
```

![](network-differential-expression_files/figure-html/sim-block-de-plot-1.png)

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
co-variation. We use the network for the test that needs its edges, and
co-expression modules for the tests of whole modules further down.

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
#>   Classes (padj <= 0.05): 48 driver, 91 propagated, 4 masked, 7 unchanged, 0 unconditioned
#>     gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>      DCN     M1    6   -1.797  -2.355  1.66e-23 2.36e-46   driver
#>     AQP7     M1    2   -4.020  -1.029  2.81e-40 6.22e-12   driver
#>   COL1A1     M1    5    2.601   0.768  3.03e-26 6.42e-11   driver
#>     OXTR     M3   12   -4.368  -2.871  1.31e-40 4.10e-10   driver
#>     CD3E     M1    5    0.066  -0.204  6.87e-01 1.76e-09   masked
#>   COL1A2     M1    7    1.797  -0.398  2.26e-18 6.47e-08   driver
#>    IFIT3     M1    6    0.568  -0.437  4.79e-04 5.51e-07   driver
#>     RBP4     M1    3   -4.153  -0.530  3.00e-32 1.70e-06   driver
#>      BGN     M2   12    2.353   1.318  5.37e-39 5.72e-06   driver
#>  COL10A1     M1   11    5.876   1.249  1.01e-79 1.30e-05   driver
dde_brca$block_summary
#>   block module size n_drivers n_propagated n_masked n_unconditioned
#> 1     1     M1   75        33           35        3               0
#> 2     2     M2   42         5           35        0               0
#> 3     3     M3   33        10           21        1               0
#>   mean_marginal_effect mean_direct_effect mean_direct_fraction
#> 1            0.1984425         0.01353471            0.2238789
#> 2           -1.0039589         0.04429442            0.2654285
#> 3           -1.0752072        -0.09495560            0.2161949
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_brca, type = "direct_vs_marginal", top_n = 14L)
}
```

![](network-differential-expression_files/figure-html/brca-direct-plot-1.png)

Of the 139 genes that differ between tumour and normal in the usual
test, 48 still differ given their neighbours (`"driver"`) and 91 do not
(`"propagated"`). 0 have no neighbours in the network, so there is
nothing to condition on, and they are labelled `"unconditioned"`, not
drivers.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_brca, type = "volcano", top_n = 14L)
}
```

![](network-differential-expression_files/figure-html/brca-volcano-1.png)

The direct effects can be drawn on the network:

``` r

plot_network_de(dde_brca, type = "hierarchy", label_top = 12L, arc_level = 0L)
```

![](network-differential-expression_files/figure-html/brca-hier-1.png)

### Tests of whole modules

The network’s blocks are too broad to test as units here: each mixes
several gene sets. Co-expression modules are the better units. To ask
whether the differential expression follows the modules, the modules
must not be defined by it, so we use
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md):
one set of modules for tumour and normal tissue, from the co-variation
within each. The block-level functions take that fit in place of the
network, and use its reported modules as the blocks. Genes in no module
are in no block. The same fit is used in the [differential
co-expression](https://diogro.github.io/gensbm/articles/differential-coexpression.md)
article.

``` r

set.seed(6L)
fm_brca <- fit_layered_functional_modules(
  tcga_brca_example$expr,
  condition = "sample_type",
  col_data = tcga_brca_example$col_data,
  design = ~ age + tissue_site,
  chains = 4, sweeps = 300, independent = FALSE
)
fm_brca
#> Functional modules across 2 conditions (normal: 94 df, tumor: 94 df)
#> Functional modules (nested block-factor model): 150 genes, 188 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 8 modules holding 89% of genes; 8 robust across chains, holding 89%
#>   level 2: 2 programs holding 75% of genes; 1 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 75% of genes; 0 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: normal 0.174, tumor 0.362
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q):
#>  module size robustness coherence_normal modularity_normal coherence_tumor
#>       1   25       1.00             0.78             0.057            0.78
#>       2   23       0.92             0.55             0.018            0.48
#>       4   22       0.94             0.87             0.040            0.75
#>       3   20       0.98             0.78             0.024            0.42
#>       6   20       1.00             0.47             0.021            0.72
#>       8    9       1.00             0.67             0.007            0.85
#>       9    8       1.00             0.58             0.005            0.67
#>      11    7       0.82             0.63             0.003            0.27
#>  modularity_tumor
#>             0.102
#>             0.045
#>             0.088
#>             0.024
#>             0.072
#>             0.020
#>             0.011
#>             0.002

enr_fm <- enrich_modules(fm_brca, tcga_brca_example$gene_sets)$table
enr_fm <- enr_fm[enr_fm$padj <= 0.05, ]
set_of <- vapply(split(as.character(enr_fm$term), enr_fm$module), function(v) v[1], "")
```

`set_of` names each module by its most enriched gene set.

``` r

bde_brca <- block_differential_expression(
  tcga_brca_example$expr, fm_brca,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  n_rot = 499L
)
bde_brca
#> <gensbm_block_de: 8 blocks (contrast = sample_typetumor, df = 193, n_rot = 499)>
#>   Patterns (padj <= 0.05): 6 coherent, 2 discordant, 0 weak_directional, 0 unchanged
#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern
#>      M1   25  1.591 8.26e-45  227.56   0.002     1.00   coherent
#>      M6   20  1.539 7.30e-40  364.23   0.002     1.00   coherent
#>      M4   22 -1.503 2.01e-37  173.40   0.002     1.00   coherent
#>      M3   20 -1.437 4.29e-34  190.25   0.002     1.00   coherent
#>      M9    8  1.031 6.42e-15  124.98   0.002     1.00   coherent
#>     M11    7 -0.972 2.67e-13   93.09   0.002     0.86   coherent
#>      M2   23  0.818 1.04e-09  151.52   0.002     0.91 discordant
#>      M8    9  0.219 1.18e-01  130.98   0.002     0.33 discordant

mod <- bde_brca$modules
mod$set <- set_of[mod$module]
mod[, c("module", "set", "size", "me_effect", "concordance", "pattern")]
#>   module                      set size  me_effect concordance    pattern
#> 1     M1 Cell_Cycle_Proliferation   25  1.5905077   1.0000000   coherent
#> 2     M6           ECM_Remodeling   20  1.5393121   0.8000000   coherent
#> 3     M4    Adipose_Normal_Stroma   22 -1.5033852   1.0000000   coherent
#> 4     M3      Basal_Myoepithelial   20 -1.4371939   0.9000000   coherent
#> 5     M9        Immune_Interferon    8  1.0313490   1.0000000   coherent
#> 6    M11                     <NA>    7 -0.9715891   0.7142857   coherent
#> 7     M2     Luminal_ER_Signaling   23  0.8179703   0.4782609 discordant
#> 8     M8        Immune_Interferon    9  0.2193295   0.7777778 discordant
```

6 of the 8 modules shift coherently between tumour and normal samples.
Modules higher in tumours are enriched in Cell Cycle Proliferation, ECM
Remodeling, Immune Interferon. Modules lower in tumours are enriched in
Adipose Normal Stroma, Basal Myoepithelial. 2 module(s) are discordant:
their genes change in both directions.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(bde_brca, type = "blocks")
}
```

![](network-differential-expression_files/figure-html/brca-block-plot-1.png)

### Shrinking gene effects towards their module

`method = "block_eb"` shrinks each gene’s effect towards the mean effect
of its module, and moderates its variance.
[`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)
then summarizes any gene-level DE table by module. It also takes tables
from `DESeq2`, `edgeR` or `limma`.

``` r

de_eb <- differential_expression(
  tcga_brca_example$expr, fm_brca,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  method = "block_eb"
)
de_eb
#> <gensbm_de (method = block_eb): 150 genes (8 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1     M6           5.876     5.846  5.846  33.372 8.03e-81 7.18e-244
#>    MMP11     M6           5.478     5.451  5.451  30.702 3.90e-75 7.37e-207
#>    INHBA     M6           3.323     3.318  3.318  24.520 4.62e-60 3.21e-133
#>  COL11A1     M6           4.961     4.929  4.929  23.567 1.19e-57 7.56e-123
#>    MYH11   <NA>          -3.557    -3.552 -3.552 -22.150 6.83e-54 6.53e-109
#>     TPX2     M1           3.086     3.069  3.069  20.987 1.01e-50  5.94e-99
#>     CNN1   <NA>          -3.567    -3.561 -3.561 -20.797 2.96e-50  2.86e-96
#>     CAV1   <NA>          -2.947    -2.944 -2.944 -20.671 5.92e-50  3.56e-95
#>     CDK1     M1           2.663     2.657  2.657  20.552 1.15e-49  3.83e-95
#>    CENPF     M1           3.035     3.018  3.018  19.896 7.77e-48  2.89e-89

by_module <- summarize_de_by_block(de_eb$genes, fm_brca)
by_module$set <- set_of[by_module$module]
by_module[, c("module", "set", "size", "frac_sig", "mean_lfc", "concordance", "top_gene")]
#>   module                      set size  frac_sig   mean_lfc concordance
#> 1     M1 Cell_Cycle_Proliferation   25 1.0000000  2.2900591   1.0000000
#> 2     M4    Adipose_Normal_Stroma   22 1.0000000 -4.0781388   1.0000000
#> 3     M3      Basal_Myoepithelial   20 1.0000000 -3.1462091   0.9000000
#> 4     M6           ECM_Remodeling   20 1.0000000  2.2208401   0.8000000
#> 5     M9        Immune_Interferon    8 1.0000000  1.2532658   1.0000000
#> 6     M2     Luminal_ER_Signaling   23 0.9130435  0.6919054   0.4782609
#> 7    M11                     <NA>    7 0.8571429 -2.1557166   0.7142857
#> 8     M8        Immune_Interferon    9 0.3333333  0.3610106   0.7777778
#>   top_gene
#> 1     TPX2
#> 2   CHRDL1
#> 3     MYLK
#> 4  COL10A1
#> 5   CXCL10
#> 6     EGFR
#> 7      TAT
#> 8    CXCL9
```
