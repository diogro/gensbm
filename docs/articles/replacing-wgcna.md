# Replacing WGCNA with gensbm

`gensbm` replaces ad-hoc WGCNA heuristics (arbitrary soft-thresholding
powers \\\beta\\, topological overlap transformations, and dynamic
tree-cut heights) with Gaussian graphical model reconstruction and
Bayesian Minimum Description Length (MDL) stochastic block models (SBMs)
built on `rgraphtool`.

## 1. Load data & screen quality

The bundled `example_expression` dataset contains 120 named genes
measured across 240 samples spanning two conditions (`control`,
`treated`), three technical batches (`Batch1`, `Batch2`, `Batch3`), five
clinical/physiological traits, and eight pathway gene sets covering five
biological modules plus six pleiotropic bridge TFs.

``` r

library(gensbm)
data(example_expression)

prep <- prepare_expression(
  example_expression$expr,
  col_data = example_expression$col_data,
  check_design = ~ batch + condition
)
prep
#> <gensbm_prepared: 120 / 120 genes kept (0 removed), 240 samples, normalize = 'none'>
#>   design check: rank 4 / 4 (df_resid = 236, kappa = 3.6)

qc <- detect_sample_outliers(prep$expr)
qc
#> <gensbm_outliers: 240 samples tested, 1 flagged (|z| > 3.50)>
#>   Flagged: S013
```

## 2. Exact QR batch projection & network inference

We project out `~ batch + condition` orthogonally with
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
inside
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
(`df_resid = 236`), reconstructing the sparse partial-correlation
network and letting two-stage model selection choose the best community
representation (`blocks = "auto"`):

``` r

set.seed(42L)
net <- fit_expression_network(
  prep$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  method = "pcor_shrink",
  blocks = "auto",
  density = 0.040
)
net
#> <gensbm_network (pcor_shrink, pp_uniform): 120 genes, 286 edges, B0 = 5, df_resid = 236, DL = 749.15>
#>   blocks gain 153.4 nats over one block
```

Notice that `gensbm` cleanly recovers the five biological co-expression
modules along with module eigengenes and intramodular hub rankings.

## 3. Radial hierarchy & module meso-graph

``` r

plot(net, type = "hierarchy", label_top = 10L, arc_level = 0L)
```

![](replacing-wgcna_files/figure-html/plots-1.png)

``` r


if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(net, type = "blocks")
}
```

![](replacing-wgcna_files/figure-html/plots-2.png)

## 4. Per-block assortativity & mixing structure

[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
decomposes global Newman categorical assortativity (\\r\\) and
modularity (\\Q\\) across individual modules, testing each block against
a degree-preserving configuration null model and classifying its
structural role (`"assortative"`, `"neutral"`, `"disassortative"`, or
`"isolated"`):

``` r

ba <- block_assortativity(net)
ba
#> <gensbm_block_assortativity: 5 blocks (Be = 4.99), N = 120, E = 286>
#>   Global Newman r = 0.912 | Modularity Q = 0.726 | Internal stubs = 93.0%
#>   Roles: 5 assortative, 0 neutral, 0 disassortative, 0 isolated
#>  module size edges_in edges_out stub_frac assort affinity     padj        role
#>      M3   24       60         5     0.960  0.949     4.39 1.56e-57 assortative
#>      M5   26       61         7     0.946  0.930     4.19 1.33e-55 assortative
#>      M4   22       51         7     0.936  0.921     4.91 8.89e-55 assortative
#>      M1   24       59         8     0.937  0.919     4.25 1.34e-54 assortative
#>      M2   24       35        13     0.843  0.817     5.81 8.34e-44 assortative
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba, type = "profile")
}
```

![](replacing-wgcna_files/figure-html/assortativity-profile-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_block_assortativity(ba, type = "mixing")
}
```

![](replacing-wgcna_files/figure-html/assortativity-mixing-1.png)

## 5. Hub genes, eigengene-trait associations & functional enrichment

``` r

hubs <- hub_genes(net, top_n = 3L)
head(hubs, 10L)
#>      gene block      k_in     k_out   k_total k_in_frac deg_in deg_total
#> 1   NDUF4     1 0.9721976 0.0000000 0.9721976 1.0000000      5         5
#> 2    COX3     1 0.9720776 0.0000000 0.9720776 1.0000000      5         5
#> 3    COX6     1 0.9448602 0.0000000 0.9448602 1.0000000      5         5
#> 4  HSP70F     2 0.8966218 0.0000000 0.8966218 1.0000000      4         4
#> 5  HSP70E     2 0.7849604 0.0000000 0.7849604 1.0000000      4         4
#> 6  HSP70B     2 0.7719953 0.0000000 0.7719953 1.0000000      4         4
#> 7    CDK8     3 1.0415183 0.1187029 1.1602212 0.8976894      5         6
#> 8    MCM7     3 1.0218114 0.0000000 1.0218114 1.0000000      5         5
#> 9  RAD51G     3 1.0140836 0.0000000 1.0140836 1.0000000      6         6
#> 10   ISG5     4 1.1247267 0.0000000 1.1247267 1.0000000      7         7

traits <- example_expression$col_data[, c(
  "growth_rate", "metabolic_score", "proliferation_index",
  "inflammation_score", "stress_index"
)]
assoc <- correlate_eigengenes(net, traits = traits)
assoc
#> <gensbm_eigengene_traits (pearson): 5 modules x 5 traits (5 pairs with BH padj <= 0.05)>
#>  module               trait        cor        pvalue          padj n_obs
#>     ME5         growth_rate  0.9476053 6.055814e-120 1.513953e-118   240
#>     ME2        stress_index  0.9290295 9.516735e-105 1.189592e-103   240
#>     ME1     metabolic_score -0.9088027  2.527879e-92  2.106566e-91   240
#>     ME3 proliferation_index -0.8970685  2.213407e-86  1.383380e-85   240
#>     ME4  inflammation_score -0.5192648  5.678379e-18  2.839189e-17   240
#>     ME3     metabolic_score -0.1592774  1.349532e-02  5.616977e-02   240

enr <- enrich_modules(net, example_expression$gene_sets)
enr
#> <gensbm_enrichment: 20 tested pairs across 5 modules & 8 gene sets (universe = 120, 5 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M1 Oxidative_Phosphorylation      20          24       20            5.00
#>      M3    Cell_Cycle_Checkpoints      20          24       20            5.00
#>      M4      Interferon_Signaling      18          22       18            5.45
#>      M5       Ribosome_Biogenesis      20          26       20            4.62
#>      M2       Heat_Shock_Response      16          24       16            5.00
#>      M2         Master_Regulators       4          24       10            2.00
#>      M5         Master_Regulators       3          26       10            1.38
#>      M4         Random_Background       3          22       12            1.36
#>    pvalue     padj
#>  3.61e-19 7.21e-18
#>  3.61e-19 7.21e-18
#>  6.73e-18 7.81e-17
#>  7.81e-18 7.81e-17
#>  2.37e-14 1.90e-13
#>  1.12e-01 7.44e-01
#>  3.72e-01 1.00e+00
#>  3.82e-01 1.00e+00

if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot(assoc))
  print(plot(enr))
}
```

![](replacing-wgcna_files/figure-html/downstream-1.png)![](replacing-wgcna_files/figure-html/downstream-2.png)

Each module recovers its expected biological pathway
(`Ribosome_Biogenesis`, `Oxidative_Phosphorylation`,
`Cell_Cycle_Checkpoints`, `Interferon_Signaling`, `Heat_Shock_Response`)
at high significance, while negative-control gene sets
(`Housekeeping_Control`, `Random_Background`) remain non-significant.

## 6. Tidy tables & Cytoscape export

``` r

mod_tbl <- as_data_frame(net, what = "modules")
mod_tbl
#>   block module size edges_in edges_incident assortativity top_hub       pve
#> 1     1     M1   24       59             67     0.8805970   NDUF4 0.2307456
#> 2     2     M2   24       35             48     0.7291667  HSP70F 0.2045976
#> 3     3     M3   24       60             65     0.9230769    CDK8 0.2192368
#> 4     4     M4   22       51             58     0.8793103    ISG5 0.1800979
#> 5     5     M5   26       61             68     0.8970588    RPL1 0.3039913

tmp_prefix <- tempfile("gensbm_wgcna_")
export_cytoscape(net, tmp_prefix, format = "graphml")
```
