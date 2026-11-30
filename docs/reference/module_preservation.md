# Test whether modules are preserved in a second dataset

Tests whether the modules of a reference network (`net_ref`) are found
again in an independent dataset (`expr_test`). It combines the agreement
of the partitions (NMI, ARI, VI), a hypergeometric test of gene overlap,
the overlap of internal edges (Jaccard), the correlation of edge
weights, the variance that eigengenes explain in the test data, and how
well the reference network predicts held-out expression there (ridge
\\R^2\\).

## Usage

``` r
module_preservation(
  net_ref,
  expr_test,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  net_test = NULL,
  level = 0L,
  min_size = 3L,
  ridge_lambda = 0.01,
  n_perm = 100L,
  seed = NULL,
  ...
)
```

## Arguments

- net_ref:

  A `"gensbm_network"` or `"gensbm_layered_network"` reference object.

- expr_test:

  Test cohort expression matrix (`genes x samples`),
  `SummarizedExperiment`, or `DGEList` with gene rownames.

- col_data, design, assay:

  Optional sample metadata, nuisance design, and assay selector applied
  to `expr_test`.

- net_test:

  Optional pre-fitted `"gensbm_network"` on `expr_test`. When `NULL`,
  automatically fits
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  on shared genes.

- level:

  Hierarchy level (`0L` = finest) used for module comparison.

- min_size:

  Minimum number of shared genes per module required to test
  preservation (default `3L`).

- ridge_lambda:

  Ridge penalty passed to cross-validated test-cohort predictive
  evaluation (default `1e-2`).

- n_perm:

  Number of random gene sets per module used to calibrate the
  preservation statistics (default `100L`; `0L` skips calibration).

- seed:

  Optional integer seed for the random gene sets.

- ...:

  Additional arguments forwarded to
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  when `net_test = NULL`.

## Value

An S3 object of class `"gensbm_preservation"` containing `modules`
(per-module metrics, the uncalibrated `preservation_score`,
null-calibrated `z_*` statistics, `z_summary` and `tier`), `global`
(list of `nmi`, `ari`, `vi`, `edge_jaccard`, `edge_weight_cor`,
`mean_r2_test`), `n_common`, and `net_test`.

## Details

The raw statistics are not comparable across module sizes: for pure
noise, the test-cohort eigengene PVE of a 3-gene module is about 0.4
against 0.05 for a 46-gene module. Each statistic is therefore also
compared with `n_perm` random sets of shared genes of the same size, as
in WGCNA's `modulePreservation()`. `z_gene_jaccard` (best-match gene
overlap), `z_test_edge_density` (fraction of the module's gene pairs
that are edges of the test network) and `z_pve_test` (test-cohort
eigengene PVE) are standardized excesses over that null, and `z_summary`
is their mean. Edge Jaccard and weight correlation of sparse random sets
rest on very few edges, so they are reported raw only. `tier` is
`"strong"` (`z_summary >= 10`), `"moderate"` (`>= 2`) or `"weak"`,
following Langfelder et al. (2011). `hypergeom_pvalue` is the
best-matching test module's overlap p-value, Bonferroni-corrected for
the number of test modules it was chosen from.

## Examples

``` r
data(example_expression)
idx_c <- example_expression$col_data$condition == "control"
net_c <- fit_expression_network(
  example_expression$expr[, idx_c],
  col_data = example_expression$col_data[idx_c, ],
  design = ~ batch,
  method = "pcor_shrink",
  density = 0.025
)
pres <- module_preservation(
  net_c,
  example_expression$expr[, !idx_c],
  col_data = example_expression$col_data[!idx_c, ],
  design = ~ batch,
  density = 0.025
)
pres
#> <gensbm_preservation: 120 shared genes | global NMI = 0.844, ARI = 0.715, edge Jaccard = 0.477, held-out R^2 = 0.397>
#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test
#>      M2          24        1.000       9.20e-25        0.574        0.418
#>      M5          24        1.000       9.20e-25        0.472        0.463
#>      M1          29        0.862       3.79e-21        0.463        0.359
#>      M4          22        0.468       1.17e-10        0.304        0.142
#>      M3          21        0.447       3.58e-10        0.769        0.619
#>  preservation_score z_summary     tier
#>               0.639    16.901   strong
#>               0.630    16.601   strong
#>               0.590    15.913   strong
#>               0.420     8.787 moderate
#>               0.427     8.162 moderate
```
