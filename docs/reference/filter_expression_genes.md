# Design-aware gene filtering via residual variance and nested-model ANOVA

Design-aware gene filtering via residual variance and nested-model ANOVA

## Usage

``` r
filter_expression_genes(
  expr,
  col_data = NULL,
  nuisance = NULL,
  signal = NULL,
  assay = NULL,
  min_var = 0,
  max_padj = 1,
  top_n = NULL
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix, a `SummarizedExperiment`, or a
  `DGEList`.

- col_data:

  Sample metadata `data.frame` (required if `nuisance` or `signal` is a
  formula; extracted automatically from Bioconductor containers when
  omitted).

- nuisance:

  Optional nuisance formula or matrix (defaults to intercept-only).

- signal:

  Optional signal formula or matrix tested beyond `nuisance` via an
  exact vectorized F-test.

- assay:

  Optional assay name or index when `expr` is a `SummarizedExperiment`.

- min_var:

  Minimum residual variance after projecting out `nuisance`.

- max_padj:

  Maximum Benjamini-Hochberg adjusted p-value (only applied when
  `signal` is provided).

- top_n:

  Optional cap on retained genes (ranked by F-statistic if `signal` is
  given, otherwise by residual variance).

## Value

List with filtered `expr` matrix, `stats` data.frame, and logical `keep`
vector.

## Examples

``` r
set.seed(1)
expr <- matrix(rnorm(30 * 12), nrow = 30, ncol = 12)
flt <- filter_expression_genes(expr, top_n = 10L)
dim(flt$expr)
#> [1] 10 12
```
