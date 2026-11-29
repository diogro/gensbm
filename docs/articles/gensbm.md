# Get started with gensbm

`gensbm` infers gene co-expression networks and finds modules in them
with stochastic block models (SBMs). The number of modules is chosen by
description length, and the differential tests are calibrated against
permutations.

This page runs one analysis from start to finish on the bundled
`example_expression` data: 120 genes in 240 samples, with two
conditions, three batches, planted modules and gene sets.

``` r

library(gensbm)
data(example_expression)
dim(example_expression$expr)
#> [1] 120 240
head(example_expression$col_data[, c("condition", "batch")])
#>   condition  batch
#> 1   control Batch1
#> 2   control Batch2
#> 3   control Batch3
#> 4   control Batch1
#> 5   control Batch2
#> 6   control Batch3
```

## 1. Check the input

[`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
filters low-information genes and checks the design. It warns if the
nuisance and signal terms are collinear.

``` r

prep <- prepare_expression(
  example_expression$expr,
  col_data = example_expression$col_data,
  check_design = ~ batch
)
prep
#> <gensbm_prepared: 120 / 120 genes kept (0 removed), 240 samples, normalize = 'none'>
#>   design check: rank 3 / 3 (df_resid = 237, kappa = 3.8)
```

## 2. Fit the network

[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
projects the nuisance `design` out of every gene exactly (QR
projection), estimates the network, and fits an SBM. Module eigengenes
are computed on the same design residuals, so they carry no batch
signal. With `blocks = "auto"` the SBM is compared against a
single-block null by description length: `is_modular` is `FALSE` when
the data hold no module structure beyond noise.

``` r

set.seed(1)
net <- fit_expression_network(
  prep$expr,
  col_data = example_expression$col_data,
  design = ~ batch,
  method = "pcor_shrink",
  density = 0.025
)
net
#> <gensbm_network (pcor_shrink, pp_uniform): 120 genes, 178 edges, B0 = 4, df_resid = 237, DL = 782.35>
#>   blocks gain 73.5 nats over one block
```

The fit found 4 modules. Compare them with the planted ones:

``` r

table(found = net$blocks, planted = example_expression$true_blocks)
#>      planted
#> found  1  2  3  4  5
#>     1 24  0  0  0  0
#>     2  2 24  0  0  1
#>     3  0  0 24  0  0
#>     4  0  1  1 23 20
```

Planted modules 4 and 5 end up in one found module. This is how the
example data were built, not a search failure. Module 5 is held together
mainly by strong edges that change sign between the conditions: positive
partial correlations in control become negative in treated, and the
reverse. This fit pools both conditions, so those edges cancel. Here are
the 20 strongest module-5 pairs in control, measured in each condition
and in the pooled data:

``` r

cond <- example_expression$col_data$condition
m5 <- which(example_expression$true_blocks == 5)
module5_pcor <- function(keep) {
  proj <- project_fixed_effects(prep$expr[, keep], ~ batch,
                                col_data = example_expression$col_data[keep, ])
  pc <- rgraphtool::shrink_pcor(proj$residuals, matrix = TRUE)$matrix
  pc[m5, m5][upper.tri(diag(length(m5)))]
}
control <- module5_pcor(cond == "control")
treated <- module5_pcor(cond == "treated")
pooled <- module5_pcor(rep(TRUE, length(cond)))
top <- order(abs(control), decreasing = TRUE)[1:20]
round(c(sign_flipped = mean(sign(control[top]) != sign(treated[top])),
        abs_control = mean(abs(control[top])),
        abs_treated = mean(abs(treated[top])),
        abs_pooled = mean(abs(pooled[top]))), 2)
#> sign_flipped  abs_control  abs_treated   abs_pooled 
#>         1.00         0.20         0.22         0.04
```

In the pooled data, module 5 keeps only a few weak edges. The block
model charges for every extra module in its description length. Here
that charge is larger than the evidence these sparse edges give for a
separate module, so merging it is the shorter description. Fitted on its
own, each condition keeps the edges that hold module 5 together. For
each condition, the table gives the share of module-5 genes in the block
that holds most of them (`together`), and the share of that block’s
genes that belong to module 5 (`purity`):

``` r

module5_recovery <- sapply(c("control", "treated"), function(k) {
  keep <- cond == k
  set.seed(1)
  fit_k <- fit_expression_network(prep$expr[, keep],
                                  col_data = example_expression$col_data[keep, ],
                                  design = ~ batch, method = "pcor_shrink",
                                  density = 0.025)
  b5 <- fit_k$blocks[m5]
  main_block <- as.integer(names(which.max(table(b5))))
  c(together = mean(b5 == main_block),
    purity = mean(example_expression$true_blocks[fit_k$blocks == main_block] == 5))
})
round(module5_recovery, 2)
#>          control treated
#> together    0.95    1.00
#> purity      0.95    0.55
```

In control, module 5 gets a block of its own. In treated, its genes stay
together but share a block with other genes (the simulation also adds
module 4-5 cross-talk under treatment). In each condition alone the
module’s genes stay together; in the pooled data its defining edges
cancel.

So when a module is wired differently in each condition, a network of
the pooled samples can hide it. Fit the conditions as layers (section 5)
and test for rewiring.

## 3. Describe the modules

Hub genes rank genes by within-module connectivity. Eigengene-trait
correlations test each module against sample traits.

``` r

head(hub_genes(net, top_n = 3L))
#>     gene block      k_in k_out   k_total k_in_frac deg_in deg_total
#> 1   RPL1     1 1.0434774     0 1.0434774         1      5         5
#> 2   RPS8     1 1.0018133     0 1.0018133         1      5         5
#> 3  RPL12     1 0.9573324     0 0.9573324         1      5         5
#> 4 ATP5A8     2 1.0772097     0 1.0772097         1      6         6
#> 5  NDUF4     2 0.9757365     0 0.9757365         1      5         5
#> 6   COX3     2 0.9736809     0 0.9736809         1      5         5
traits <- example_expression$col_data[, c("growth_rate", "stress_index")]
assoc <- correlate_eigengenes(net, traits = traits)
head(assoc$table)
#>   module        trait         cor        pvalue          padj n_obs
#> 1    ME1  growth_rate -0.95025786 1.466648e-122 1.173318e-121   240
#> 2    ME4 stress_index  0.85121383  1.395567e-68  5.582269e-68   240
#> 3    ME2 stress_index -0.12072504  6.185478e-02  1.649461e-01   240
#> 4    ME3 stress_index  0.05848675  3.669959e-01  6.510856e-01   240
#> 5    ME2  growth_rate -0.05377379  4.069285e-01  6.510856e-01   240
#> 6    ME4  growth_rate -0.02299046  7.230736e-01  7.921381e-01   240
```

Gene-set enrichment adjusts over every (module, gene set) pair:

``` r

enr <- enrich_modules(net, example_expression$gene_sets)
head(enr$table[, c("module", "term", "overlap", "fold_enrichment", "padj")])
#>   module                      term overlap fold_enrichment         padj
#> 1     M3    Cell_Cycle_Checkpoints      20        5.000000 1.154129e-17
#> 2     M2 Oxidative_Phosphorylation      20        4.444444 4.822609e-16
#> 3     M1       Ribosome_Biogenesis      19        4.750000 1.481132e-15
#> 4     M4      Interferon_Signaling      18        2.666667 1.263137e-08
#> 5     M4       Heat_Shock_Response      16        2.666667 1.333076e-07
#> 6     M2         Master_Regulators       3        1.333333 1.000000e+00
```

## 4. Plot the network

The arcs outside the circle mark the modules (`arc_level = 0L`; use `1L`
for the level above):

``` r

plot(net, type = "hierarchy", label_top = 8L, arc_level = 0L)
```

![](gensbm_files/figure-html/plot-hierarchy-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot(net, type = "blocks"))
}
```

![](gensbm_files/figure-html/plot-blocks-1.png)

## 5. Compare conditions

A layered network fits each condition separately, using one shared
shrinkage intensity so that conditions of different sizes stay
comparable. It then tests for rewiring against a permutation null.

``` r

set.seed(2)
lnet <- fit_layered_expression_network(
  prep$expr,
  condition = "condition",
  col_data = example_expression$col_data,
  design = ~ batch
)
rew <- module_rewiring(lnet, n_perm = 100L, seed = 1L)
head(rew[, c("block", "size", "mean_jaccard", "z_jaccard", "padj_rewired")])
#>   block size mean_jaccard  z_jaccard padj_rewired
#> 1     2    7    0.5000000 -1.2505535    0.7247621
#> 2     7    6    0.0000000 -1.1710284    0.7247621
#> 3     1    7    0.0000000 -0.7561030    0.8066770
#> 4    12   11    0.5000000 -0.5755219    0.8066770
#> 5    10    6    0.3333333 -0.4230883    0.8066770
#> 6     3    8    0.5000000 -0.1635749    0.8700658
```

## 6. Export

``` r

out <- export_cytoscape(net, file.path(tempdir(), "coexpression_net"), format = "graphml")
basename(out)
#> [1] "coexpression_net.graphml"
```

## Where to go next

The articles cover the rest. The first two describe the package’s two
models:

1.  **Functional modules from correlations**: modules and programs of
    co-varying genes, with no network and no threshold
    ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)),
    how they differ from the blocks of the network, and one set of
    modules for several conditions
    ([`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)).
2.  **Model selection, cross-validation and uncertainty**: whether the
    network has modules, how dense it should be, and how certain each
    gene’s module is.

The third is for readers coming from WGCNA:

3.  **Replacing WGCNA**: both models on one dataset, with a table of
    where each WGCNA step went.

The next three are analyses that WGCNA does not have:

4.  **Differential expression with the network**: separating direct
    changes from changes that arrive through the network, and tests of
    whole blocks.
5.  **Differential co-expression**: edges, hubs and modules that differ
    between conditions.
6.  **Shifted co-expression with CILP**: testing whether the correlation
    between genes changes with a condition or a continuous variable.

The last is about data:

7.  **Public datasets cache**: downloading, processing and caching
    public RNA-seq studies.

All entry points accept plain numeric matrices (genes x samples),
`SummarizedExperiment` objects (including `DESeqTransform` and
`SingleCellExperiment`), and `DGEList` objects. Normalize counts before
fitting: the network models assume log-scale expression, and they warn
when the input looks like raw counts.
