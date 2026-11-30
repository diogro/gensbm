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
#>   Classes (padj <= 0.05): 12 driver, 20 propagated, 1 masked, 15 unchanged, 0 unconditioned
#>  gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>   G28     M3   11   -1.393  -3.256  3.59e-08 7.34e-14   driver
#>   G30     M3   14   -2.648  -4.267  5.19e-20 1.65e-12   driver
#>   G34     M3   12   -3.336  -2.429  3.75e-40 6.24e-11   driver
#>    G6     M4   12    2.255   1.342  6.47e-28 2.80e-09   driver
#>   G29     M3   15    3.057   2.796  1.07e-31 2.38e-08   driver
#>   G35     M3   16    1.952   2.071  1.92e-24 4.17e-08   driver
#>   G15     M1   12   -2.155  -1.341  1.51e-28 4.22e-08   driver
#>   G33     M3   12    2.976   2.877  4.18e-27 2.45e-06   driver
#>   G36     M3   15   -3.644  -2.069  1.77e-40 6.93e-06   driver
#>   G25     M3   12    3.266   1.928  7.63e-38 1.32e-05   driver

g <- dde_sim$genes
g$role <- ifelse(g$gene %in% driver_genes, "acted on (groups 1, 2)",
          ifelse(g$gene %in% neighbour_genes, "neighbour of a driver",
          ifelse(group == 3L, "acted on (group 3)",
          ifelse(group == 4L, "group 4", "rest of groups 1, 2"))))
table(role = g$role, class = g$de_class)
#>                         class
#> role                     driver masked propagated unchanged
#>   acted on (group 3)         10      1          1         0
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
treatment acts on every gene, 11 of 12 genes are classed driver or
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
#>      M2   12 -0.108  4.48e-01    9.80 0.61800     0.00  unchanged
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

raw_brca <- download_expression_dataset("BRCA")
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
#>   Classes (padj <= 0.05): 39 driver, 100 propagated, 4 masked, 7 unchanged, 0 unconditioned
#>    gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class
#>     DCN     M1    9   -1.797  -1.992  1.66e-23 2.07e-18   driver
#>    BUB1     M1    5    2.696   1.105  8.09e-47 8.36e-15   driver
#>    AQP7     M1    2   -4.020  -1.037  2.81e-40 1.65e-14   driver
#>  COL1A1     M1    3    2.601   0.529  3.03e-26 5.82e-11   driver
#>    CAV1     M1    5   -2.947  -0.754  6.86e-50 1.69e-08   driver
#>  CXCL10     M1    9    2.496   1.011  1.50e-24 4.33e-08   driver
#>    CD3E     M1    5    0.066  -0.190  6.87e-01 8.11e-08   masked
#>   IFIT3     M1    8    0.568  -0.461  4.79e-04 8.11e-08   driver
#>  COL1A2     M1    5    1.797  -0.377  2.26e-18 8.19e-08   driver
#>  COL3A1     M1    5    1.811  -0.435  2.55e-17 1.18e-07   driver
dde_brca$block_summary
#>   block module size n_drivers n_propagated n_masked n_unconditioned
#> 1     1     M1   75        25           43        3               0
#> 2     2     M2   42         5           35        0               0
#> 3     3     M3   33         9           22        1               0
#>   mean_marginal_effect mean_direct_effect mean_direct_fraction
#> 1            0.1984425         0.05616547            0.1939129
#> 2           -1.0039589         0.08560936            0.1951320
#> 3           -1.0752072        -0.04208815            0.2079529
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_network_de(dde_brca, type = "direct_vs_marginal", top_n = 14L)
}
```

![](network-differential-expression_files/figure-html/brca-direct-plot-1.png)

Of the 139 genes that differ between tumour and normal in the usual
test, 39 still differ given their neighbours (`"driver"`) and 100 do not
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
#>   level 1: 10 modules holding 73% of genes; 9 robust across chains, holding 68%
#>   level 2: 4 programs holding 73% of genes; 1 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 73% of genes; 0 robust across chains (too few for a stable share)
#>   chains: log posterior spread 74 between chains, 44 within; agreement with the reported modules 0.91
#>   -> the chains were still improving over the kept sweeps: more sweeps would change the modules
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: normal 0.111, tumor 0.247
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q):
#>  module size robustness coherence_normal modularity_normal coherence_tumor
#>       1   25       1.00             0.78             0.057            0.78
#>      12   20       0.82             0.39             0.021            0.57
#>       2   12       0.89             0.56             0.005            0.50
#>       9   12       0.89             0.89             0.013            0.80
#>      21    8       0.78             0.65             0.003            0.40
#>      10    7       0.83             0.86             0.003            0.62
#>      16    7       1.00             0.62             0.004            0.71
#>      22    7       0.89             0.62             0.003            0.30
#>      14    6       0.88             0.80             0.004            0.91
#>      19    6       0.92             0.76             0.002            0.43
#>  modularity_tumor
#>             0.102
#>             0.072
#>             0.013
#>             0.029
#>             0.005
#>             0.005
#>             0.009
#>             0.002
#>             0.010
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
#> <gensbm_block_de: 10 blocks (contrast = sample_typetumor, df = 193, n_rot = 499)>
#>   Patterns (padj <= 0.05): 8 coherent, 2 discordant, 0 weak_directional, 0 unchanged
#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern
#>      M1   25  1.591 1.03e-44  227.56   0.002     1.00   coherent
#>     M19    6 -1.512 6.08e-40  176.98   0.002     1.00   coherent
#>     M12   20  1.539 6.08e-40  364.23   0.002     1.00   coherent
#>     M10    7 -1.536 9.79e-40  171.45   0.002     1.00   coherent
#>      M9   12 -1.491 8.65e-37  160.76   0.002     1.00   coherent
#>     M21    8 -1.406 8.46e-32  149.64   0.002     1.00   coherent
#>     M22    7 -0.972 2.86e-13   93.09   0.002     0.86   coherent
#>     M16    7  0.956 8.17e-13  113.55   0.002     1.00   coherent
#>      M2   12  0.588 2.05e-05  119.90   0.002     0.83 discordant
#>     M14    6  0.044 7.50e-01   91.36   0.002     0.17 discordant

mod <- bde_brca$modules
mod$set <- set_of[mod$module]
mod[, c("module", "set", "size", "me_effect", "concordance", "pattern")]
#>    module                      set size   me_effect concordance    pattern
#> 1      M1 Cell_Cycle_Proliferation   25  1.59050770   1.0000000   coherent
#> 2     M19      Basal_Myoepithelial    6 -1.51179492   1.0000000   coherent
#> 3     M12           ECM_Remodeling   20  1.53931211   0.8000000   coherent
#> 4     M10    Adipose_Normal_Stroma    7 -1.53559517   1.0000000   coherent
#> 5      M9    Adipose_Normal_Stroma   12 -1.49115869   1.0000000   coherent
#> 6     M21      Basal_Myoepithelial    8 -1.40647578   1.0000000   coherent
#> 7     M22                     <NA>    7 -0.97158906   0.7142857   coherent
#> 8     M16        Immune_Interferon    7  0.95558194   1.0000000   coherent
#> 9      M2     Luminal_ER_Signaling   12  0.58768081   0.3333333 discordant
#> 10    M14        Immune_Interferon    6  0.04436088   0.6666667 discordant
```

8 of the 10 modules shift coherently between tumour and normal samples.
Modules higher in tumours are enriched in Cell Cycle Proliferation, ECM
Remodeling, Immune Interferon. Modules lower in tumours are enriched in
Basal Myoepithelial, Adipose Normal Stroma. 2 module(s) are discordant:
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
#> <gensbm_de (method = block_eb): 150 genes (10 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>
#>   Significant (padj <= 0.05): 139 / 150 genes
#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr
#>  COL10A1    M12           5.876     5.846  5.846  33.372 8.03e-81 7.27e-244
#>    MMP11    M12           5.478     5.451  5.451  30.702 3.90e-75 7.45e-207
#>    INHBA    M12           3.323     3.318  3.318  24.520 4.62e-60 3.23e-133
#>  COL11A1    M12           4.961     4.929  4.929  23.567 1.19e-57 7.63e-123
#>    MYH11   <NA>          -3.557    -3.551 -3.551 -22.150 6.83e-54 6.44e-109
#>     TPX2     M1           3.086     3.069  3.069  20.987 1.01e-50  5.97e-99
#>     CNN1   <NA>          -3.567    -3.561 -3.561 -20.797 2.96e-50  2.82e-96
#>     CAV1   <NA>          -2.947    -2.944 -2.944 -20.671 5.92e-50  3.51e-95
#>     CDK1     M1           2.663     2.657  2.657  20.552 1.15e-49  3.85e-95
#>    CENPF     M1           3.035     3.018  3.018  19.896 7.77e-48  2.90e-89

by_module <- summarize_de_by_block(de_eb$genes, fm_brca)
by_module$set <- set_of[by_module$module]
by_module[, c("module", "set", "size", "frac_sig", "mean_lfc", "concordance", "top_gene")]
#>    module                      set size  frac_sig    mean_lfc concordance
#> 1      M1 Cell_Cycle_Proliferation   25 1.0000000  2.29002818   1.0000000
#> 2     M12           ECM_Remodeling   20 1.0000000  2.22078089   0.8000000
#> 3      M9    Adipose_Normal_Stroma   12 1.0000000 -4.09764234   1.0000000
#> 4     M21      Basal_Myoepithelial    8 1.0000000 -3.37720136   1.0000000
#> 5     M10    Adipose_Normal_Stroma    7 1.0000000 -3.77519563   1.0000000
#> 6     M16        Immune_Interferon    7 1.0000000  1.07769865   1.0000000
#> 7     M19      Basal_Myoepithelial    6 1.0000000 -3.07461524   1.0000000
#> 8     M22                     <NA>    7 0.8571429 -2.15563284   0.7142857
#> 9      M2     Luminal_ER_Signaling   12 0.8333333  0.74764362   0.3333333
#> 10    M14        Immune_Interferon    6 0.1666667  0.04723435   0.6666667
#>    top_gene
#> 1      TPX2
#> 2   COL10A1
#> 3      AQP7
#> 4     SFRP1
#> 5    CHRDL1
#> 6      IRF7
#> 7      MYLK
#> 8       TAT
#> 9      NAT1
#> 10     PRF1
```
