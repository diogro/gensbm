# Differential co-expression across conditions

To compare co-expression between conditions, tissues or cell types,
`gensbm` puts each condition’s network in one layer of a single graph.
All layers share the same genes, so one block model can be fitted to all
of them, and edges, hubs and modules can be compared directly.

## 1. Do the conditions differ at all?

`example_expression` was simulated with three groups of genes wired the
same way in `control` and `treated` (ribosome, oxidative
phosphorylation, cell cycle), one group with stronger links in `treated`
(interferon signalling), and one whose links change sign (heat shock).

[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
estimates one network per condition with a shared shrinkage intensity.
[`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)
then compares block models that give the conditions separate edge
distributions (`independent_layers`) with models that do not, by
description length:

``` r

library(gensbm)
set.seed(42L)
data(example_expression)

lg <- build_layered_expression_graph(
  example_expression$expr,
  condition = "condition",
  col_data = example_expression$col_data,
  design = ~ batch,
  method = "pcor_shrink",
  density = 0.040
)
lg
#> <gensbm_layered_graph: 120 genes, 2 layers (control, treated), 572 total edges (407 unique pairs)>
#>  layer layer_name n_genes n_samples df_resid      method n_edges    lambda
#>      1    control     120       120      117 pcor_shrink     286 0.2342821
#>      2    treated     120       120      117 pcor_shrink     286 0.2342821

ccmp <- compare_condition_networks(lg, blocks = "auto")
ccmp
#> <gensbm_condition_comparison (nested, 2 layers [control, treated], MAP, weighted)>
#>                  model independent  B description_length   delta
#>  pp_independent_layers        TRUE  5           1986.603   0.000
#>     pp_edge_covariates       FALSE  5           1991.769   5.166
#>     independent_layers        TRUE 28           2111.942 125.339
#>        edge_covariates       FALSE  9           2121.669 135.066
#>  posterior_weight
#>          9.94e-01
#>          5.67e-03
#>          3.66e-55
#>          2.18e-59
#> Verdict: condition-specific rewiring supported (best = pp_independent_layers, logBF_rewired = 5.166)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(ccmp)
}
```

![](differential-coexpression_files/figure-html/layered-cmp-1.png)

The shortest description is `pp_independent_layers`, a model with
separate layers, so the data support a difference between the
conditions.

## 2. Which modules, hubs and edges differ?

[`fit_layered_expression_network()`](https://diogro.github.io/gensbm/reference/fit_layered_expression_network.md)
fits the block model to the layered graph. Three functions then locate
the differences. Each calibrates its statistics against permutations of
the condition labels.

- [`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md):
  one row per block.
- [`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md):
  genes whose connectivity changes.
- [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md):
  edges that are gained, lost, changed or sign-flipped.

``` r

lnet <- fit_layered_expression_network(
  lg,
  blocks = "auto",
  layers_mode = "auto",
  polish = "equilibrate",
  polish_args = list(wait = 10L, nbreaks = 1L, max_niter = 30L)
)
lnet
#> <gensbm_layered_network (pp_independent_layers, rewired): 120 genes, 2 layers [control, treated], B0 = 5, DL = 1986.60 [polished: equilibrate, dS = 0.00]>

module_rewiring(lnet)
#>   block size mean_jaccard mean_z_cor max_delta_density max_delta_z
#> 1     5   23    0.2500000  0.6260228       0.011857708 0.010985763
#> 2     4   26    0.5571429  0.8918551       0.003076923 0.004726813
#> 3     3   24    0.6615385  0.9013163       0.007246377 0.011569646
#> 4     1   25    0.6323529  0.9120342       0.003333333 0.009617322
#> 5     2   22    0.5714286 -0.7617137       0.021645022 0.014389203
#>   edges_control density_control mean_z_control in_frac_control edges_treated
#> 1            46       0.1818182   -0.004420869       0.6969697            49
#> 2            55       0.1692308    0.002200464       0.7746479            54
#> 3            55       0.1992754   -0.006065391       0.7333333            53
#> 4            55       0.1833333    0.005452007       0.7746479            56
#> 5            30       0.1298701   -0.010363220       0.6250000            25
#>   density_treated mean_z_treated in_frac_treated null_mean_jaccard  z_jaccard
#> 1       0.1936759   -0.015406632       0.6363636         0.4423221 -3.4897316
#> 2       0.1661538    0.006927277       0.7941176         0.6109274 -1.1088648
#> 3       0.1920290    0.005504255       0.6973684         0.6795516 -0.4104848
#> 4       0.1866667   -0.004165315       0.7777778         0.6199360  0.2476950
#> 5       0.1082251    0.004025982       0.5952381         0.4836635  1.6605297
#>   pvalue_rewired padj_rewired
#> 1    0.000241753  0.001208765
#> 2    0.133744261  0.334360651
#> 3    0.340725184  0.567875306
#> 4    0.597814808  0.747268510
#> 5    0.951596029  0.951596029
head(differential_hubs(lnet, top_n = 10L))
#>     gene block    k_in_a    k_in_b delta_k_in k_total_a k_total_b delta_k_total
#> 1 STAT1A     5 0.8997377 0.2702933 -0.6294444 1.0241229 0.2702933    -0.7538297
#> 2   ISG6     5 0.9251147 0.4053434 -0.5197712 0.9251147 0.6636819    -0.2614327
#> 3   RPL9     1 0.6358660 1.0417719  0.4059058 0.8839939 1.0417719     0.1577779
#> 4   CDK4     3 1.0160325 0.6615432 -0.3544892 1.1557879 0.6615432    -0.4942446
#> 5 RAD51G     3 0.5577859 0.9772609  0.4194749 0.6999458 1.3725538     0.6726080
#> 6 ATP5A6     4 0.5283036 0.9071691  0.3788656 0.5283036 1.0363554     0.5080518
#>   deg_in_a deg_in_b deg_total_a deg_total_b measured layer_a layer_b
#> 1        5        1           6           1     both control treated
#> 2        5        3           5           5     both control treated
#> 3        3        6           5           6     both control treated
#> 4        6        4           7           4     both control treated
#> 5        4        5           5           8     both control treated
#> 6        3        6           3           7     both control treated
#>   null_mean_k_in    z_k_in pvalue_k_in padj_k_in null_mean_k_total  z_k_total
#> 1    0.011517654 -2.392750  0.01672264 0.9697145       0.034008225 -2.6972035
#> 2    0.024058635 -2.184249  0.02894398 0.9697145       0.015568449 -0.9982684
#> 3   -0.004842824  1.996130  0.04591977 0.9697145       0.009247377  0.6523954
#> 4   -0.002587809 -1.936209  0.05284214 0.9697145       0.009576084 -2.1867129
#> 5   -0.016833084  1.872829  0.06109205 0.9697145      -0.010064459  2.8906339
#> 6    0.013484184  1.840432  0.06570483 0.9697145       0.025761816  2.1157395
#>   pvalue_k_total padj_k_total
#> 1    0.006992453    0.2796981
#> 2    0.318149238    0.9540594
#> 3    0.514146160    0.9540594
#> 4    0.028763486    0.7026865
#> 5    0.003844658    0.2768017
#> 6    0.034366966    0.7026865
table(differential_edges(lnet)$status)
#> 
#>    conserved         lost sign_flipped 
#>          386            1           20
head(differential_edges(lnet))
#>   from  to from_gene to_gene present_a present_b   weight_a   weight_b
#> 1   95 114    HSP70A  SREBF6      TRUE      TRUE -0.3059246  0.3085381
#> 2   96  97    HSP70B  HSP70C      TRUE      TRUE  0.1892710 -0.3641113
#> 3  100 101    HSP70F  HSP70G      TRUE      TRUE -0.2589830  0.2896026
#> 4  106 107     HSF1E   HSF1F      TRUE      TRUE -0.2739884  0.2703855
#> 5  102 103     HSF1A   HSF1B      TRUE      TRUE -0.2373264  0.3005522
#> 6  111 112    SREBF3  SREBF4      TRUE      TRUE -0.3021641  0.2293423
#>          z_a        z_b    delta_z    null_sd    z_stat       pvalue
#> 1 -0.3160430  0.3189289  0.6349719 0.05095573  12.46125 2.919793e-05
#> 2  0.1915809 -0.3816175 -0.5731984 0.05095573 -11.24895 2.919793e-05
#> 3 -0.2650180  0.2981324  0.5631505 0.05095573  11.05176 2.919793e-05
#> 4 -0.2811709  0.2772796  0.5584505 0.05095573  10.95952 2.919793e-05
#> 5 -0.2419390  0.3101266  0.5520656 0.05095573  10.83422 2.919793e-05
#> 6 -0.3118994  0.2334951  0.5453946 0.05095573  10.70330 2.919793e-05
#>           padj       status measured same_block layer_a layer_b
#> 1 0.0005941779 sign_flipped     both       TRUE control treated
#> 2 0.0005941779 sign_flipped     both       TRUE control treated
#> 3 0.0005941779 sign_flipped     both       TRUE control treated
#> 4 0.0005941779 sign_flipped     both       TRUE control treated
#> 5 0.0005941779 sign_flipped     both       TRUE control treated
#> 6 0.0005941779 sign_flipped     both       TRUE control treated
```

In the
[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md)
table, `mean_jaccard` is the overlap between a block’s edges in the two
conditions, and `mean_z_cor` is the correlation of their weights.
`padj_rewired` tests whether the edge overlap is lower than under
permuted labels.

- 1 block has lower edge overlap than the permutations
  (`padj_rewired <= 0.05`): different edges in each condition.
- 1 block has a negative `mean_z_cor`: the same edges with opposite
  signs. The overlap test does not flag a block like this, because its
  edges are still there.
  [`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
  does, and reports 20 sign-flipped edges.

## 3. Plots

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot(lnet, type = "rewiring", top_n = 10L))
  print(plot_rewiring(lnet, type = "edges"))
}
```

![](differential-coexpression_files/figure-html/rewiring-plots-1.png)![](differential-coexpression_files/figure-html/rewiring-plots-2.png)

``` r


plot_rewiring(lnet, type = "hierarchy", label_top = 8L, arc_level = 0L)
```

![](differential-coexpression_files/figure-html/rewiring-plots-3.png)

``` r


# Only the edges that differ, on one plot or split by status
plot_rewiring(lnet, type = "hierarchy",
              edge_status = c("gained", "lost", "rewired", "sign_flipped"),
              label_top = 8L, arc_level = 0L)
```

![](differential-coexpression_files/figure-html/rewiring-plots-4.png)

``` r

plot_rewiring(lnet, type = "hierarchy", separate = TRUE, ncol = 3L, label_top = 8L, arc_level = 0L)
```

![](differential-coexpression_files/figure-html/rewiring-plots-5.png)

## 4. TCGA breast cancer: tumour against normal

`tcga_brca_example` holds 150 genes in 100 tumour and 100 normal breast
samples. One network per sample type, with age and collection site
projected out:

``` r

data(tcga_brca_example)
brca <- tcga_brca_example

set.seed(42L)
lg_brca <- build_layered_expression_graph(
  brca$expr,
  condition = "sample_type",
  col_data = brca$col_data,
  design = ~ age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
lg_brca
#> <gensbm_layered_graph: 150 genes, 2 layers (normal, tumor), 670 total edges (607 unique pairs)>
#>  layer layer_name n_genes n_samples df_resid      method n_edges     lambda
#>      1     normal     150       100       94 pcor_shrink     335 0.06967697
#>      2      tumor     150       100       94 pcor_shrink     335 0.06967697
```

### Co-expression modules in both conditions

The blocks of a partial-correlation network are broad in these data, so
we compare the conditions on co-expression modules.
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
finds one set of modules for both conditions. The conditions share the
modules, and every gene has one loading per condition, so a gene that
follows a module in one condition only stays in that module. The modules
are then a common reference, and the differences between conditions are
read on them. See the [functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article for the model.

``` r

set.seed(6L)
lfm_brca <- fit_layered_functional_modules(
  brca$expr,
  condition = "sample_type",
  col_data = brca$col_data,
  design = ~ age + tissue_site,
  chains = 4, sweeps = 300
)
enr <- enrich_modules(lfm_brca, brca$gene_sets)$table
enr <- enr[enr$padj <= 0.05, ]
set_of <- vapply(split(as.character(enr$term), enr$module), function(v) v[1], "")

cm <- lfm_brca$condition_modules
cm$set <- set_of[paste0("M", cm$module)]
num <- vapply(cm, is.double, logical(1))
cm[num] <- lapply(cm[num], round, 2)
cm[, c("module", "set", "size", "coherence_normal", "coherence_tumor",
       "found_normal", "found_tumor")]
#>    module                      set size coherence_normal coherence_tumor
#> 1       1 Cell_Cycle_Proliferation   25             0.78            0.78
#> 2      12           ECM_Remodeling   20             0.39            0.57
#> 3       2     Luminal_ER_Signaling   12             0.56            0.50
#> 4       9    Adipose_Normal_Stroma   12             0.89            0.80
#> 5      21      Basal_Myoepithelial    8             0.65            0.40
#> 6      10    Adipose_Normal_Stroma    7             0.86            0.62
#> 7      16        Immune_Interferon    7             0.62            0.71
#> 8      22                     <NA>    7             0.62            0.30
#> 9      14        Immune_Interferon    6             0.80            0.91
#> 10     19      Basal_Myoepithelial    6             0.76            0.43
#>    found_normal found_tumor
#> 1          0.92        0.96
#> 2          0.13        0.30
#> 3          0.31        0.86
#> 4          0.43        0.52
#> 5          0.64        0.56
#> 6          0.09        0.30
#> 7          0.71        1.00
#> 8          0.86        0.62
#> 9          0.71        0.50
#> 10         0.07        0.50
```

- `coherence` is the mean squared loading of a module’s genes on its
  hidden driver within a condition: the share of their variance that the
  driver explains there. The largest drop from normal to tumour is
  module 19 (Basal Myoepithelial): 0.76 against 0.43.
- `found` is the best overlap of the module with a module of that
  condition’s own fit. Module 2 is found in one condition’s own fit and
  not in the other’s.

The residual correlations of each condition, with genes in the same
order, show the modules and where they differ:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm_brca, type = "correlation")
}
```

![](differential-coexpression_files/figure-html/brca-heatmap-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm_brca, type = "coherence")
}
```

![](differential-coexpression_files/figure-html/brca-coherence-plot-1.png)

The correlations between module eigengenes show how the modules relate
to each other in each condition:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm_brca, type = "eigengenes")
}
```

![](differential-coexpression_files/figure-html/brca-eigengene-plot-1.png)

Is one condition more modular than the other? Take the genes as a
weighted graph whose edge weights are the squared correlations within a
condition. Each module contributes \\q_r = e\_{rr}/2E - (e_r/2E)^2\\ to
the modularity of that graph: the share of the weight that lies inside
the module, minus the share expected from the total weight on its genes.
This is the per-module assortativity of Zhang and Peixoto (2020), up to
a constant factor, and the contributions sum to the modularity \\Q\\.

``` r

lfm_brca$condition_summary
#>   condition df modularity variance_explained variance_explained_in_modules
#> 1    normal 94  0.1111107          0.4919798                     0.6708815
#> 2     tumor 94  0.2471006          0.4626201                     0.6308456
q <- lfm_brca$condition_modules[, c("module", "modularity_normal", "modularity_tumor")]
q$set <- set_of[paste0("M", q$module)]
q[, 2:3] <- round(q[, 2:3], 3)
q
#>    module modularity_normal modularity_tumor                      set
#> 1       1             0.057            0.102 Cell_Cycle_Proliferation
#> 2      12             0.021            0.072           ECM_Remodeling
#> 3       2             0.005            0.013     Luminal_ER_Signaling
#> 4       9             0.013            0.029    Adipose_Normal_Stroma
#> 5      21             0.003            0.005      Basal_Myoepithelial
#> 6      10             0.003            0.005    Adipose_Normal_Stroma
#> 7      16             0.004            0.009        Immune_Interferon
#> 8      22             0.003            0.002                     <NA>
#> 9      14             0.004            0.010        Immune_Interferon
#> 10     19             0.002            0.002      Basal_Myoepithelial
```

By modularity, tumor tissue is the more modular (normal 0.11, tumor
0.25). The share of variance the modules’ drivers explain points the
other way (normal 49%, tumor 46%). The two measure different things: a
condition whose modules are each tight but also correlated with one
another has a high variance explained and a low modularity.

[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
tests these differences by permuting the condition labels:

``` r

dm_brca <- differential_modularity(lfm_brca, n_perm = 500L, seed = 1L, split = TRUE)
dm_brca
#> Differential modularity, tumor against normal (500 permutations of the condition labels)
#>   modularity: normal 0.111, tumor 0.247; difference +0.136 (z = 3.46, p = 0.002)
#>   split-sample test of the difference: z = 4.22, p = 2.43e-05 (differences in the two halves: +0.126, +0.113)
#>   modules: 6 of 10 differ at padj <= 0.05
#>  module size modularity_normal modularity_tumor     delta      z  pvalue
#>      12   20           0.02070          0.07160  0.050900  4.250 0.00200
#>       2   12           0.00478          0.01340  0.008670  3.010 0.00200
#>      14    6           0.00356          0.00962  0.006060  3.560 0.00200
#>       1   25           0.05700          0.10200  0.045200  2.670 0.00399
#>       9   12           0.01260          0.02890  0.016300  2.920 0.00399
#>      16    7           0.00387          0.00921  0.005340  2.560 0.00399
#>      10    7           0.00269          0.00498  0.002290  1.700 0.07390
#>      22    7           0.00325          0.00170 -0.001550 -1.490 0.13400
#>      21    8           0.00301          0.00482  0.001800  1.370 0.16800
#>      19    6           0.00199          0.00223  0.000241  0.415 0.63700
#>     padj
#>  0.00665
#>  0.00665
#>  0.00665
#>  0.00665
#>  0.00665
#>  0.00665
#>  0.10600
#>  0.16700
#>  0.18600
#>  0.63700
```

The difference in modularity is +0.14. Two p-values are given for it.

- The first (p = 0.002) keeps the reported modules fixed. Those modules
  were found on the same samples, which makes this test somewhat too
  liberal: up to 8.5% of its p-values are below 0.05 when nothing
  differs.
- The second, from `split = TRUE` (p = 2.4e-05), keeps the tested
  samples out of the choice of modules. It fits the modules again on
  half of each condition’s samples, tests the difference on the other
  half, swaps the halves, and combines the two tests. With conditions of
  equal size, as here, about 5% of its p-values are below 0.05 when
  nothing differs. The difference is +0.13 and +0.11 in the two halves.

6 of the 10 modules differ in their contribution at `padj <= 0.05` (6
higher in tumor, 0 lower). The module table always comes from the
fixed-module test, so p-values near 0.05 in it are weak evidence. A
module’s contribution is a share of the total, so the contributions move
together; for one module by itself, use CILP.

Two more tests take the fit as their blocks:

- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  with `blocks = lfm_brca` tests whether the correlation within and
  between modules differs (see the
  [CILP](https://diogro.github.io/gensbm/articles/cilp-shifted-coexpression.md)
  article).
- [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  with the fit in place of the network tests whether differential
  expression follows the modules (see the [network differential
  expression](https://diogro.github.io/gensbm/articles/network-differential-expression.md)
  article).

### Rewiring of the direct links within modules

The three tests of this article take the layered graph with any
partition of the genes as `blocks`. `lfm_brca$modules` has a label for
every gene, including genes in no reported module, so we keep the rows
of modules with at least five genes.

``` r

modules <- lfm_brca$modules[lg_brca$genes]
```

``` r

rew_brca <- module_rewiring(lg_brca, blocks = modules, n_perm = 200L, seed = 1L)
rew_brca <- rew_brca[rew_brca$size >= 5L, ]
rew_brca$set <- set_of[paste0("M", rew_brca$block)]
rew_brca[, c("block", "set", "size", "edges_normal", "edges_tumor",
             "mean_jaccard", "padj_rewired")]
#>    block                      set size edges_normal edges_tumor mean_jaccard
#> 1     14        Immune_Interferon    6           10           6   0.45454545
#> 2      2     Luminal_ER_Signaling   12            9          10   0.00000000
#> 4     21      Basal_Myoepithelial    8            9           5   0.16666667
#> 5     12           ECM_Remodeling   20           38          12   0.28205128
#> 6      1 Cell_Cycle_Proliferation   25           17          14   0.06896552
#> 7     19      Basal_Myoepithelial    6            2           4   0.00000000
#> 9      9    Adipose_Normal_Stroma   12            2           6   0.14285714
#> 13    22                     <NA>    7           10          11   0.31250000
#> 15    16        Immune_Interferon    7           14          11   0.66666667
#> 16    10    Adipose_Normal_Stroma    7            2           2   0.33333333
#>    padj_rewired
#> 1   0.009554161
#> 2   0.030027207
#> 4   0.030027207
#> 5   0.030027207
#> 6   0.030464925
#> 7   0.080881333
#> 9   0.478997997
#> 13  0.591392816
#> 15  0.603873622
#> 16  0.603873622
```

5 of the 10 modules have fewer edges in common between tumour and normal
tissue than under permuted labels (`padj_rewired <= 0.05`). Their gene
sets: Immune Interferon, Luminal ER Signaling, Basal Myoepithelial, ECM
Remodeling, Cell Cycle Proliferation. The genes of these modules still
co-vary in both tissues, but which pairs stay linked given the rest
differs.

Single edges are harder to detect with 100 samples per condition. Hubs
sum over a gene’s edges:

``` r

de_brca <- differential_edges(lg_brca, n_perm = 200L, seed = 1L)
table(de_brca$status)
#> 
#> conserved      lost   rewired 
#>       605         1         1
de_brca[which(de_brca$padj <= 0.05),
        c("from_gene", "to_gene", "weight_a", "weight_b", "padj", "status")]
#>   from_gene to_gene  weight_a   weight_b       padj  status
#> 1     ERBB2    GRB7 0.2110546 0.66079516 0.01618857 rewired
#> 2     MMP11 COL10A1 0.4943359 0.09119052 0.01618857    lost

dh_brca <- differential_hubs(lg_brca, blocks = modules, seed = 1L)
head(dh_brca[order(dh_brca$padj_k_total),
             c("gene", "k_total_a", "k_total_b", "padj_k_total")], 5L)
#>       gene k_total_a k_total_b padj_k_total
#> 19 COL10A1 2.1154021 0.4282012  0.002073158
#> 40    PRF1 1.5832514 0.1411754  0.002073158
#> 5      FAP 0.9090840 0.0000000  0.011241573
#> 7    KRT17 0.3264523 1.0775641  0.012944813
#> 11     LUM 1.0199968 0.1709487  0.012944813
```

2 edges differ at `padj <= 0.05` (`weight_a` is normal tissue,
`weight_b` tumour). One is ERBB2-GRB7, which is stronger in tumours. The
two genes are neighbours on chromosome 17 and are amplified together in
HER2-positive tumours, which makes their expression rise and fall
together across tumours.

## 5. Single-cell data: one layer per cell type

[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
sums single-cell counts by donor and cell type. Its `by_cell_type`
element goes straight into
[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md),
giving one layer per cell type:

``` r

set.seed(123L)
sc_counts <- matrix(rpois(30L * 180L, lambda = 4), nrow = 30L, ncol = 180L,
                    dimnames = list(paste0("G", 1:30), paste0("Cell", 1:180)))
sc_meta <- data.frame(
  donor = rep(paste0("D", 1:6), each = 30L),
  cell_type = rep(c("CD4", "CD8"), times = 90L),
  stringsAsFactors = FALSE
)
pb <- aggregate_pseudobulk(sc_counts, sample_id = "donor",
                           cell_type = "cell_type", col_data = sc_meta,
                           min_cells = 10L, normalize = "log1p_cpm")
pb
#> <gensbm_pseudobulk: 30 genes x 12 pseudobulk profiles across 2 cell types (CD4, CD8) (median 15 cells/profile, normalize = 'log1p_cpm')>
```
