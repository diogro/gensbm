# Evaluate module preservation and predictive replication in an external cohort

Tests whether modules discovered in a reference network (`net_ref`)
replicate in an independent expression cohort (`expr_test`) by combining
partition similarity (NMI, ARI, VI), hypergeometric gene-overlap
testing, internal edge Jaccard, edge-weight correlation, test-cohort
eigengene variance explained, and out-of-sample held-out node-wise ridge
\\R^2\\ preservation.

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
#> <gensbm_preservation: 120 shared genes | global NMI = 0.815, ARI = 0.693, edge Jaccard = 0.477, held-out R^2 = 0.397>
#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test
#>      M1          24        0.960       4.60e-23        0.574        0.418
#>      M5          24        0.958       8.92e-23        0.472        0.463
#>      M2          21        0.870       1.08e-18        0.769        0.619
#>      M3          25        0.500       1.51e-11        0.463        0.428
#>      M4          26        0.462       7.93e-09        0.298        0.108
#>  preservation_score z_summary     tier
#>               0.631    17.577   strong
#>               0.621    17.254   strong
#>               0.512    14.839   strong
#>               0.537    12.470   strong
#>               0.405     7.952 moderate
```
