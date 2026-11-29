# Replacing WGCNA with gensbm

A WGCNA analysis has you choose a soft-threshold power, a tree-cut
height and a merge height, and the modules change with each choice.
`gensbm` has no such settings. It offers two models, for two different
questions:

- [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  finds groups of genes that co-vary. These are modules in the WGCNA
  sense, and this is the function that replaces `blockwiseModules()`.
- [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  finds which genes are directly linked once the other genes are
  accounted for, and groups the genes by their links. WGCNA has no
  counterpart for this.

This vignette runs both on one dataset and shows where each WGCNA step
went.

| WGCNA step | `gensbm` |
|----|----|
| Remove batch effects before the analysis | `design = ~ batch` in any fitting function |
| `pickSoftThreshold()` | not needed: there is no power to choose |
| `blockwiseModules()`, `cutreeDynamic()` | [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md) |
| The grey module | genes with `module = NA` |
| `mergeCloseModules()` | programs: the `level2` column |
| `moduleEigengenes()` | `fm$eigengenes`, [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md) |
| Module membership (kME) | the `loading` column |
| Module-trait correlations | [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md) |
| Enrichment of modules | [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md) |
| `adjacency()`, `TOMsimilarity()` | [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md), a different kind of network |
| `intramodularConnectivity()` | [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md) |
| `modulePreservation()` | [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md) |
| `exportNetworkToCytoscape()` | [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md) |

## 1. Load the data and check the samples

`example_expression` holds 120 genes in 240 samples: two conditions,
three batches, five sample traits and eight gene sets. The genes were
simulated in five groups, stored in `true_blocks`.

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

## 2. Modules of co-varying genes

[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
projects `~ batch + condition` out of every gene and models the
correlations of the residuals. It runs several independent chains and
reports the modules that all of them find. The defaults are 8 chains of
1000 sweeps; 4 chains of 300 sweeps are enough here.

``` r

set.seed(7L)
fm <- fit_functional_modules(
  prep$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  chains = 4, sweeps = 300
)
fm
#> Functional modules (nested block-factor model): 120 genes, 236 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 12 modules holding 63% of genes; 11 robust across chains, holding 57%
#>   level 2: 3 programs holding 38% of genes; 1 robust across chains (too few for a stable share)
#>   level 3: no groups
#>   -> report the robust modules; chain agreement does not prove modules are discrete
```

`fm$genes` has one row per gene. `module` is `NA` for a gene in no
module of at least five genes, which is what WGCNA puts in the grey
module. `loading` is the gene’s correlation with its module eigengene,
which WGCNA calls module membership or kME. `level2` is the program: a
group of modules whose eigengenes co-vary, as `mergeCloseModules()`
would merge them, except that the modules stay separate below it.

``` r

head(fm$genes[order(-abs(fm$genes$loading)), ])
#>       gene module module_robust level2 level3   loading
#> 100 HSP70F     25          TRUE      9     NA 0.8930649
#> 91  STAT1D     21          TRUE     NA     NA 0.8640895
#> 43  ATP5A3      6          TRUE      3     NA 0.8504075
#> 35    COX3      6          TRUE      3     NA 0.8475474
#> 36    COX4      9          TRUE     NA     NA 0.8446491
#> 53    CDK5     14          TRUE      5     NA 0.8404721
```

Module-trait correlations and enrichment take the fit directly:

``` r

traits <- example_expression$col_data[, c(
  "growth_rate", "metabolic_score", "proliferation_index",
  "inflammation_score", "stress_index"
)]
assoc_fm <- correlate_eigengenes(fm$eigengenes, traits = traits)
assoc_fm
#> <gensbm_eigengene_traits (pearson): 12 modules x 5 traits (14 pairs with BH padj <= 0.05)>
#>  module               trait        cor        pvalue          padj n_obs
#>     ME3         growth_rate  0.9332493 8.345352e-108 5.007211e-106   240
#>     ME6     metabolic_score -0.8593780  2.827884e-71  8.483653e-70   240
#>    ME12 proliferation_index -0.7918173  7.085554e-53  1.417111e-51   240
#>    ME23        stress_index  0.7258124  1.515981e-40  2.273971e-39   240
#>    ME25        stress_index  0.6045372  2.635579e-25  3.162694e-24   240
#>    ME11 proliferation_index  0.5986847  9.894421e-25  9.894421e-24   240

enr_fm <- enrich_modules(fm, example_expression$gene_sets)
enr_fm
#> <gensbm_enrichment: 32 tested pairs across 12 modules & 8 gene sets (universe = 120, 8 with padj <= 0.05)>
#>  module                      term overlap module_size set_size fold_enrichment
#>      M3       Ribosome_Biogenesis      11          14       20            4.71
#>     M23       Heat_Shock_Response       7           7       16            7.50
#>      M6 Oxidative_Phosphorylation       6           6       20            6.00
#>      M8 Oxidative_Phosphorylation       6           7       20            5.14
#>     M14    Cell_Cycle_Checkpoints       5           5       20            6.00
#>     M12    Cell_Cycle_Checkpoints       5           6       20            5.00
#>     M26       Heat_Shock_Response       4           5       16            6.00
#>     M11    Cell_Cycle_Checkpoints       4           5       20            4.80
#>    pvalue     padj
#>  4.15e-08 3.99e-06
#>  1.92e-07 9.23e-06
#>  1.06e-05 3.40e-04
#>  6.65e-05 1.56e-03
#>  8.14e-05 1.56e-03
#>  4.35e-04 6.96e-03
#>  1.02e-03 1.39e-02
#>  2.62e-03 3.15e-02
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(assoc_fm)
}
```

![](replacing-wgcna_files/figure-html/functional-traits-plot-1.png)

The [functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article explains the model and how to read its robustness scores.

## 3. The network of direct links

[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
projects out the same design, estimates partial correlations, keeps the
strongest as edges, and fits a stochastic block model to the resulting
graph. With `blocks = "auto"` it compares block models by description
length and reports whether the blocks describe the graph better than a
single block does.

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

The fit has 5 blocks, which match the simulated groups for 98% of genes.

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

## 4. The two answers compared

``` r

table(functional = fm$genes$module, network = net$blocks, useNA = "ifany")
#>           network
#> functional  1  2  3  4  5
#>       3     0  0  0  0 14
#>       6     6  0  0  0  0
#>       8     7  0  0  0  0
#>       9     5  1  0  0  0
#>       11    0  0  5  0  0
#>       12    0  0  6  0  0
#>       13    0  0  5  0  0
#>       14    0  0  5  0  0
#>       21    0  1  0  4  0
#>       23    0  7  0  0  0
#>       25    0  5  0  0  0
#>       26    0  5  0  0  0
#>       <NA>  6  5  3 18 12
```

The functional modules are smaller, and 37% of genes are in none. Of the
genes in a functional module, 97% sit in the network block that holds
most of their module, so the two answers nest: each functional module is
a tightly co-varying part of one network block.

They differ because of how these data were simulated. Each group is a
sparse web of direct links, positive and negative, with no shared
driver. Inside a network block, 48-53% of the gene pairs are negatively
correlated, so the block as a whole does not co-vary, and only parts of
it do. The real cohorts we have tried go the other way: shared drivers
make large co-varying modules with few direct links inside them. The
[functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article shows this on TCGA breast cancer data.

Use the functional modules when you would have used WGCNA. Use the
network when the question is which genes are directly linked.

## 5. Blocks of the network

The remaining steps describe the network’s blocks.
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
reports, for each block, how much of its edge weight stays inside the
block, tests that against a null that keeps every gene’s degree, and
labels the block `"assortative"`, `"neutral"`, `"disassortative"` or
`"isolated"`.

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

[`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
ranks genes by the edge weight they have inside their block.
Eigengene-trait correlations and enrichment work as they do for
functional modules.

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

5 of the 5 blocks are enriched in a gene set, each in a different one.
The two control sets (`Housekeeping_Control` and `Random_Background`)
are enriched in none.

## 6. Tables and export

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
