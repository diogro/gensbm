# Filter genes, normalize, and check the design

Drops low-expression and low-variance genes, optionally normalizes, and
optionally checks that the nuisance and signal terms of the design are
not collinear. Run it before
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
  normalize = c("none", "deviance", "log1p_cpm", "log2p1", "vst"),
  check_design = NULL,
  signal = NULL,
  size_factors = NULL,
  max_noise_padj = 0.05,
  min_reliability = NULL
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

  Normalization applied after filtering:

  - `"none"` (default).

  - `"deviance"`: negative binomial deviance residuals, for counts.

  - `"log1p_cpm"`: `log2(1 + CPM)`, library size from the total counts.

  - `"log2p1"`: `log2(1 + x)`, no depth correction.

  - `"vst"`: the `DESeq2` variance-stabilizing transform.

- check_design:

  Optional nuisance formula or design matrix checked for rank deficiency
  and condition number (`kappa`).

- signal:

  Optional biological signal formula or matrix checked for collinearity
  with `check_design`.

- size_factors:

  Optional size factors for `normalize = "deviance"`, one per sample.
  Estimated from all genes of `expr` by default.

- max_noise_padj:

  For `normalize = "deviance"`: keep only the genes whose biological
  variation is detected at this false discovery rate (`padj` of
  [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md),
  default `0.05`). The other genes vary between samples by no more than
  counting noise explains. They carry no recoverable co-expression, and
  leaving them in worsens the modules of the other genes. The test gains
  power with the number of samples, so more low-count genes are kept in
  larger datasets. Dropped genes are reported in a message, or in a
  warning when more than half are dropped. `NULL` keeps every gene.

- min_reliability:

  Optional, for `normalize = "deviance"`: drop the genes whose
  `reliability` in
  [`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
  is below this value (between 0 and 1), whatever the number of samples.

## Value

An object of class `"gensbm_prepared"` containing `expr`, `col_data`,
`kept_genes`, `n_input`, `n_kept`, `n_removed`, `normalize`, and
`design_check`. With `normalize = "deviance"` also `size_factors`,
`dispersion` and `reliability`: the
[`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
table of every gene that passed the expression filter, with a `kept`
column. Use its genes, not only the kept ones, as the background of an
enrichment test.

## Details

For counts, use `normalize = "deviance"`. Counting noise is larger in
shallow samples and in low-count genes. A log transform leaves that
unequal noise in the data, and when depths differ between samples the
network and module models read it as shared structure: on simulated
low-count data (median count 8, depths varying several-fold) the log
transforms gave modules on pure noise, and deviance residuals did not.
Deviance residuals divide every observation by its own standard
deviation under a negative binomial model with one dispersion for all
genes, and at high counts they behave like a log. Size factors come from
every gene in `expr`, before filtering (see
[`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md)).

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
