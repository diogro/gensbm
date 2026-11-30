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

This article runs a WGCNA-style analysis on breast cancer data, then
fits the network to the same data.

| WGCNA step | `gensbm` |
|----|----|
| Remove batch effects before the analysis | `design = ~ batch` in any fitting function |
| `pickSoftThreshold()` | not needed: there is no power to choose |
| `blockwiseModules()`, `cutreeDynamic()` | [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md) |
| The grey module | genes with `module = NA` |
| `mergeCloseModules()` | programs: the `level2` column |
| `moduleEigengenes()` | `fm$eigengenes`, [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md) |
| Module membership (kME) | the `kme` column; `loading` is the model’s own estimate |
| Heatmap of the modules | `plot(fm, type = "correlation")` |
| Plots of modules | `plot(fm)`, `plot(fm, type = "eigengenes")` |
| Module-trait correlations | [`correlate_eigengenes()`](https://diogro.github.io/gensbm/reference/correlate_eigengenes.md) |
| Enrichment of modules | [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md) |
| `adjacency()`, `TOMsimilarity()` | [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md), a different kind of network |
| `intramodularConnectivity()` | [`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md) |
| `modulePreservation()` | [`module_preservation()`](https://diogro.github.io/gensbm/reference/module_preservation.md) |
| `exportNetworkToCytoscape()` | [`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md) |

## 1. Load the data and check the samples

`tcga_brca_example` holds 150 genes in 200 breast samples from TCGA: a
tumour and a normal sample from each of 100 donors. It comes with six
hallmark gene sets. The tissue collection site is a batch variable.

``` r

library(gensbm)
data(tcga_brca_example)
brca <- tcga_brca_example

prep <- prepare_expression(
  brca$expr,
  col_data = brca$col_data,
  check_design = ~ tissue_site
)
prep
#> <gensbm_prepared: 150 / 150 genes kept (0 removed), 200 samples, normalize = 'none'>
#>   design check: rank 5 / 5 (df_resid = 195, kappa = 14.0)

qc <- detect_sample_outliers(prep$expr)
qc
#> <gensbm_outliers: 200 samples tested, 3 flagged (|z| > 3.50)>
#>   Flagged: BRCA_007_N, BRCA_016_N, BRCA_083_T
```

## 2. Find the modules

We project out the collection site and nothing else. Tumour status and
age are the traits we want to relate the modules to, so they must stay
in the data: a variable in `design` is removed from the eigengenes too.

The defaults are 8 chains of 1000 sweeps. Here 4 chains of 300 sweeps
are enough.

``` r

set.seed(11L)
fm <- fit_functional_modules(
  prep$expr,
  col_data = brca$col_data,
  design = ~ tissue_site,
  chains = 4, sweeps = 300
)
fm
#> Functional modules (nested block-factor model): 150 genes, 195 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 11 modules holding 92% of genes; 9 robust across chains, holding 81%
#>   level 2: 3 programs holding 80% of genes; 2 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 69% of genes; 0 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete
```

The fit has 11 modules. 12 of the 150 genes are in no module of at least
five genes (`module = NA`), which is what WGCNA puts in the grey module.
The function runs several independent chains, and a module is **robust**
when all of them find it.

The correlations between genes, ordered by module, show what the model
found:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(fm, type = "correlation")
}
```

![](replacing-wgcna_files/figure-html/functional-heatmap-1.png)

`fm$genes` has one row per gene. `kme` is the gene’s correlation with
its module eigengene, which WGCNA calls module membership or kME.
`loading` is the model’s estimate of how strongly the gene follows the
module’s hidden driver:

``` r

head(fm$genes[order(-abs(fm$genes$kme)), ])
#>       gene module module_robust level2 level3 loading       kme
#> 59    AQP7      5          TRUE      1      1    0.98 0.9894324
#> 52   CIDEC      5          TRUE      1      1    0.98 0.9889940
#> 67  COL1A2      6          TRUE      1      1    0.98 0.9852429
#> 134  TUSC5      5          TRUE      1      1    0.98 0.9849564
#> 48   PLIN1      5          TRUE      1      1    0.98 0.9838070
#> 12    TPX2      1          TRUE      1      1    0.98 0.9836222
```

## 3. Name the modules

[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
tests every module against every gene set:

``` r

enr <- enrich_modules(fm, brca$gene_sets)
sig <- enr$table[enr$table$padj <= 0.05, ]
sig[, c("module", "term", "overlap", "module_size", "padj")]
#>    module                     term overlap module_size         padj
#> 1      M1 Cell_Cycle_Proliferation      25          28 1.105137e-23
#> 2      M5    Adipose_Normal_Stroma      20          25 4.828121e-19
#> 3      M2     Luminal_ER_Signaling      15          18 1.540370e-12
#> 4      M7           ECM_Remodeling      10          11 2.227395e-08
#> 5      M6           ECM_Remodeling       9           9 2.227395e-08
#> 6      M8        Immune_Interferon       9           9 2.227395e-08
#> 7      M9        Immune_Interferon       7           7 2.174495e-06
#> 8     M12      Basal_Myoepithelial       7           7 2.174495e-06
#> 9     M13      Basal_Myoepithelial       6           8 4.675822e-04
#> 10    M11      Basal_Myoepithelial       6           9 1.156399e-03
```

10 of the 11 modules are enriched in a gene set. We name each module by
its most enriched set.

[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
has no terms of its own: the gene sets are whatever you pass, as a named
list or a two-column table of term and gene. So it works for any
species.
[`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
builds Gene Ontology sets from a Bioconductor annotation package, for
example for Drosophila:

``` r

# expr has FlyBase gene ids as row names
go <- go_gene_sets(rownames(expr), "org.Dm.eg.db", ontology = "BP")
enr_go <- enrich_modules(fm, go, max_set_size = 300L)
```

The gene ids of the sets must be of the same kind as the row names of
the expression matrix.
[`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
works out which kind they are and says so, or takes it as `keytype`.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(enr)
}
```

![](replacing-wgcna_files/figure-html/enrich-plot-1.png)

## 4. Relate the modules to traits

``` r

traits <- data.frame(
  tumour = as.numeric(brca$col_data$sample_type == "tumor"),
  age = brca$col_data$age,
  row.names = rownames(brca$col_data)
)
assoc <- correlate_eigengenes(fm$eigengenes, traits = traits)
tum <- assoc$table[assoc$table$trait == "tumour", ]
tum$set <- best[sub("^ME", "M", tum$module)]
tum[, c("module", "set", "cor", "padj")]
#>    module                      set        cor         padj
#> 1     ME7           ECM_Remodeling  0.8915338 1.105429e-68
#> 2    ME12      Basal_Myoepithelial -0.8434537 2.721050e-54
#> 3     ME1 Cell_Cycle_Proliferation  0.8078422 1.782030e-46
#> 4     ME5    Adipose_Normal_Stroma -0.7713858 5.481564e-40
#> 5    ME13      Basal_Myoepithelial -0.7452033 4.769383e-36
#> 6    ME11      Basal_Myoepithelial -0.6573420 1.478299e-25
#> 7     ME6           ECM_Remodeling  0.5612698 1.692321e-17
#> 8    ME14                     <NA> -0.5252961 3.840446e-15
#> 9     ME9        Immune_Interferon  0.4848241 8.477722e-13
#> 10    ME2     Luminal_ER_Signaling  0.3477228 9.975253e-07
#> 13    ME8        Immune_Interferon  0.1115140 1.961974e-01
```

10 of the 11 module eigengenes differ between tumour and normal samples.
Modules that are higher in tumours are enriched in ECM Remodeling, Cell
Cycle Proliferation, Immune Interferon, Luminal ER Signaling. Modules
that are lower are enriched in Basal Myoepithelial, Adipose Normal
Stroma. No module correlates with age.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(assoc)
}
```

![](replacing-wgcna_files/figure-html/traits-plot-1.png)

## 5. Programs: modules that co-vary

WGCNA merges modules whose eigengenes are close.
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
keeps them apart and groups them into programs, in the `level2` column.
A program holds modules whose eigengenes are correlated, in either
direction.

``` r

set_of <- best[paste0("M", fm$genes$module)]
set_of[!is.na(fm$genes$module) & is.na(set_of)] <- "not enriched"
table(set = set_of, program = fm$genes$level2, useNA = "ifany")
#>                           program
#> set                         1  3  4 <NA>
#>   Adipose_Normal_Stroma    25  0  0    0
#>   Basal_Myoepithelial       0  0 24    0
#>   Cell_Cycle_Proliferation 28  0  0    0
#>   ECM_Remodeling           20  0  0    0
#>   Immune_Interferon         0 16  0    0
#>   Luminal_ER_Signaling      0  0  0   18
#>   not enriched              0  0  7    0
#>   <NA>                      0  0  0   12
```

Genes in the `NA` column are in a module that stands alone. The
[functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article explains the model behind modules and programs, and how to read
the robustness scores.

## 6. The network of direct links

[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
asks a different question of the same data. It estimates partial
correlations, keeps the strongest as edges, and fits a stochastic block
model to the graph.

``` r

set.seed(42L)
net <- fit_expression_network(
  prep$expr,
  col_data = brca$col_data,
  design = ~ tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
net
#> <gensbm_network (pcor_shrink, pp): 150 genes, 335 edges, B0 = 2, df_resid = 195, DL = 1091.26>
#>   blocks gain 28.4 nats over one block
table(functional = fm$genes$module, network = net$blocks, useNA = "ifany")
#>           network
#> functional  1  2
#>       1     6 22
#>       2    15  3
#>       5     5 20
#>       6     3  6
#>       7     5  6
#>       8     8  1
#>       9     7  0
#>       11    9  0
#>       12    2  5
#>       13    8  0
#>       14    7  0
#>       <NA>  0 12
```

The network has 2 blocks where the functional model has 11 modules. This
is expected. Genes of a co-expression module follow one shared driver,
such as the amount of stroma in a sample or how fast the cells divide.
Given the other genes of the module, any one pair has little correlation
left, so the network has few edges inside a module to group its genes
by.

The network is the tool for a different job: finding which genes stay
linked after everything else is accounted for.
[`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md)
ranks genes by the weight of their edges inside their block:

``` r

head(hub_genes(net, top_n = 3L))
#>      gene block      k_in     k_out   k_total k_in_frac deg_in deg_total
#> 1 UGT2B11     1 2.1835084 0.1492481 2.3327565 0.9360207     10        11
#> 2     PIP     1 2.0961904 0.3522877 2.4484781 0.8561197     11        13
#> 3     TAT     1 1.9939875 0.1528802 2.1468677 0.9287892     10        11
#> 4 HLA-DRA     2 0.9380089 0.1469978 1.0850067 0.8645190      2         3
#> 5    TFF3     2 0.9136300 0.6584209 1.5720509 0.5811708      3         7
#> 6  COL3A1     2 0.8924731 0.0000000 0.8924731 1.0000000      3         3
```

``` r

plot(net, type = "hierarchy", label_top = 10L, arc_level = 0L)
```

![](replacing-wgcna_files/figure-html/plots-1.png)

The [Get started](https://diogro.github.io/gensbm/articles/gensbm.md)
article follows the network analysis further.

## 7. Tables and export

The gene and module tables of the functional modules are data frames,
ready to write to a file.
[`export_cytoscape()`](https://diogro.github.io/gensbm/reference/export_cytoscape.md)
writes the network:

``` r

head(as_data_frame(fm, "modules"))
#>   group size children robustness robust
#> 1     1   28       28  0.9880952   TRUE
#> 2     5   25       25  0.9871795   TRUE
#> 3     2   18       18  1.0000000   TRUE
#> 4     7   11       11  0.9722222   TRUE
#> 5     6    9        9  1.0000000   TRUE
#> 6     8    9        9  1.0000000   TRUE

tmp_prefix <- tempfile("gensbm_wgcna_")
export_cytoscape(net, tmp_prefix, format = "graphml")
```
