# Filter, normalize, remove outliers, and QR-residualize an RNA-seq cohort

Runs the end-to-end preprocessing pipeline used by `expVar2` / `gensbm`:
optional control-tissue restriction, technical replicate summing,
low-CPM and mitochondrial gene filtering, curated nuisance-covariate
selection, `DESeq2` variance-stabilizing transformation (with
`log1p_cpm` fallback when `DESeq2` is unavailable), robust-PCA or MAD
sample outlier removal, exact QR fixed-effect orthogonal projection via
[`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md),
and optional Ensembl-to-symbol gene annotation.

## Usage

``` r
residualize_expression_dataset(
  raw_obj,
  id = NULL,
  group = "",
  tissue = "",
  name = NULL,
  columns_to_ignore = character(),
  control_only = TRUE,
  remove_outliers = TRUE,
  outlier_method = c("rpca", "mad"),
  outlier_crit = 0.99,
  min_max_cpm = 1,
  min_mean_cpm = 5,
  drop_mt = TRUE,
  annotate_genes = TRUE
)
```

## Arguments

- raw_obj:

  Object from
  [`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md),
  a `SummarizedExperiment`, `DGEList`, count matrix, or
  `list(counts, metadata)`.

- id:

  Optional study identifier.

- group:

  Study group determining covariate curation rules (e.g. `"GTEx"`,
  `"TCGA"`, or `""` for general heuristic curation).

- tissue:

  Optional tissue annotation string.

- name:

  Optional descriptive study title.

- columns_to_ignore:

  Character vector of metadata columns excluded from nuisance
  adjustment.

- control_only:

  Logical; whether to filter to control/normal-tissue samples using
  known clinical metadata columns (default `TRUE`).

- remove_outliers:

  Logical; whether to remove sample outliers detected on first-pass
  residuals before final VST + QR projection (default `TRUE`).

- outlier_method:

  Outlier detector: `"rpca"` (uses
  [`rrcov::PcaGrid()`](https://rdrr.io/pkg/rrcov/man/PcaGrid.html) on
  thin-SVD scores when installed) or `"mad"`
  ([`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)).

- outlier_crit:

  Quantile threshold passed to
  [`rrcov::PcaGrid()`](https://rdrr.io/pkg/rrcov/man/PcaGrid.html) when
  `outlier_method = "rpca"` (default `0.99`).

- min_max_cpm:

  Minimum max-sample CPM required to retain a gene (default `1`).

- min_mean_cpm:

  Minimum mean CPM across samples required to retain a gene (default
  `5`).

- drop_mt:

  Logical; whether to exclude human mitochondrial genes (default
  `TRUE`).

- annotate_genes:

  Logical; whether to map Ensembl IDs to HGNC symbols via `org.Hs.eg.db`
  when available (default `TRUE`).

## Value

An S3 object of class `"gensbm_dataset"` containing `projected`
(`N x df_resid`), `vst`, `residuals`, `counts`, `design`, `metadata`,
`genes`, `df_resid`, `n_genes`, `n_samples`, `n_outliers_removed`,
`pca`, and `qc`.

## Details

The returned `"gensbm_dataset"` object can be passed directly into
[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
[`cv_expression_network()`](https://diogro.github.io/gensbm/reference/cv_expression_network.md),
or
[`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md).

## Examples

``` r
set.seed(1)
cnt <- matrix(rpois(40 * 24, lambda = 80), nrow = 40, ncol = 24,
              dimnames = list(paste0("G", 1:40), paste0("S", 1:24)))
meta <- data.frame(batch = rep(c("B1", "B2"), each = 12),
                   row.names = colnames(cnt))
ds <- residualize_expression_dataset(
  list(counts = cnt, metadata = meta),
  id = "DEMO", remove_outliers = FALSE, min_max_cpm = 0, min_mean_cpm = 0,
  drop_mt = FALSE, annotate_genes = FALSE
)
ds
#> <gensbm_dataset 'DEMO': 40 genes x 24 samples -> 22 df_resid (small (<80: pcor_shrink)), outliers removed = 0, covariates = 1>
```
