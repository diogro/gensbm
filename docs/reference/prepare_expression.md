# Screen low-expression genes, normalize counts, and validate design rank

Performs low-expression filtering, variance screening, optional
normalization (`"none"`, `"log1p_cpm"`, `"log2p1"`, or `"vst"` via
`DESeq2`), and optional nuisance-vs-signal design collinearity checks
before calling
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
or
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md).

## Usage

``` r
prepare_expression(
  expr,
  col_data = NULL,
  assay = NULL,
  min_expr = 0,
  min_samples = 3L,
  min_prop = NULL,
  normalize = c("none", "log1p_cpm", "log2p1", "vst"),
  check_design = NULL,
  signal = NULL
)
```

## Arguments

- expr:

  Expression matrix (`genes x samples`), sparse `Matrix`,
  `SummarizedExperiment` (including `SingleCellExperiment` /
  `DESeqTransform`), or `DGEList`.

- col_data:

  Optional sample metadata `data.frame`.

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

- min_expr:

  Minimum expression threshold defining an "expressed" gene in a sample
  (default `0`).

- min_samples:

  Minimum number of samples with `expr > min_expr` required to keep a
  gene (default `3L`).

- min_prop:

  Optional proportion of samples (`(0, 1]`) overriding `min_samples`
  when `ceiling(min_prop * M) > min_samples`.

- normalize:

  Normalization applied after filtering: `"none"` (default),
  `"log1p_cpm"`, `"log2p1"`, or `"vst"` (requires `DESeq2`).

- check_design:

  Optional nuisance formula or design matrix checked for rank deficiency
  and condition number (`kappa`).

- signal:

  Optional biological signal formula or matrix checked for collinearity
  with `check_design`.

## Value

An S3 object of class `"gensbm_prepared"` containing `expr`, `col_data`,
`kept_genes`, `n_input`, `n_kept`, `n_removed`, `normalize`, and
`design_check`.

## Examples

``` r
data(example_expression)
prep <- prepare_expression(
  example_expression$expr,
  col_data = example_expression$col_data,
  check_design = ~ batch,
  signal = ~ condition
)
prep
#> <gensbm_prepared: 120 / 120 genes kept (0 removed), 240 samples, normalize = 'none'>
#>   design check: rank 3 / 3 (df_resid = 237, kappa = 3.8)
```
