# Evaluate module preservation and predictive replication in an external cohort

Tests whether modules discovered in a reference network (`net_ref`)
replicate in an independent expression cohort (`expr_test`) by combining
partition similarity (NMI, ARI, VI), hypergeometric gene-overlap
testing, internal edge Jaccard, edge-weight correlation, test-cohort
eigengene variance explained, and out-of-sample held-out node-wise ridge
\\(R^2\\) preservation.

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

- ...:

  Additional arguments forwarded to
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  when `net_test = NULL`.

## Value

An S3 object of class `"gensbm_preservation"` containing `modules`
(per-module metrics and composite `preservation_score` + `tier`),
`global` (list of `nmi`, `ari`, `vi`, `edge_jaccard`, `edge_weight_cor`,
`mean_r2_test`), `n_common`, and `net_test`.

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
#> <gensbm_preservation: 120 shared genes | global NMI = 0.743, ARI = 0.683, edge Jaccard = 0.483, held-out R^2 = 0.398>
#>  module size_common gene_jaccard hypergeom_padj edge_jaccard pred_r2_test
#>      M3          24        0.960       1.15e-23        0.582        0.431
#>      M5          24        0.889       6.73e-22        0.481        0.464
#>      M2          25        0.714       7.33e-18        0.444        0.421
#>      M4          25        0.657       1.05e-14        0.741        0.511
#>      M1          22        0.222       3.74e-02        0.333        0.133
#>  preservation_score     tier
#>               0.636   strong
#>               0.608   strong
#>               0.575   strong
#>               0.437 moderate
#>               0.375 moderate
```
