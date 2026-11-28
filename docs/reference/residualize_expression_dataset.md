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
  annotate_genes = TRUE,
  covariates = NULL,
  continuous_covariates = character(),
  min_mean_count = 0,
  max_low_cpm_prop = 1,
  drop_genes = NULL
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

  Outlier detector: `"rpca"` (uses `rrcov::PcaGrid()` on thin-SVD scores
  when installed) or `"mad"`
  ([`detect_sample_outliers()`](https://diogro.github.io/gensbm/reference/detect_sample_outliers.md)).

- outlier_crit:

  Quantile threshold passed to `rrcov::PcaGrid()` when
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
  when available (default `TRUE`). Or a function taking the gene IDs and
  returning `list(ensembl_id, ensembl_id_raw, symbol)`, for other
  organisms.

- covariates:

  Optional character vector of metadata columns to use as the nuisance
  design, instead of the automatic selection. Columns still pass the
  validity checks (at most 10% missing, two or more levels, no level
  above 98%); exact duplicates are dropped.

- continuous_covariates:

  Subset of `covariates` treated as continuous (standardized); the rest
  are factors.

- min_mean_count:

  Minimum mean raw count required to retain a gene (default `0`, off).

- max_low_cpm_prop:

  Maximum fraction of samples in which a gene may have CPM below
  `min_max_cpm` (default `1`, off).

- drop_genes:

  Optional gene IDs to remove, or a function taking the gene IDs and
  returning one logical per gene (`TRUE` = drop); e.g. mitochondrial
  genes of another organism.

## Value

An S3 object of class `"gensbm_dataset"` containing `projected`
(`N x df_resid`), `vst`, `residuals`, `counts`, `design`, `metadata`,
`genes`, `df_resid`, `n_genes`, `n_samples`, `n_outliers_removed`,
`pca`, and `qc`. `qc` records the methods actually used
(`normalization`, `cpm`, `outlier_method`, `covariate_selection`) and
`design_columns`: missing optional packages change them, with a warning
(log2 CPM without DESeq2, library-size CPM without edgeR, MAD outliers
without rrcov).

## Details

Automatic nuisance covariates (when `covariates = NULL`): GTEx and TCGA
use curated column lists. Other studies use every metadata column that
looks technical. Columns whose names describe the biology (disease,
condition, treatment, genotype, cell type, ...) are never regressed out;
they are listed in `qc$condition_columns`. Numeric columns with 10 or
more distinct values, including numbers stored as text, are continuous.
Factor levels with 2 or fewer samples are pooled into "other". A factor
is dropped when more than 10% of samples are missing, it has one level,
one level holds more than 98% of samples, or it has more than 20 levels
(identifiers, free text). If the design would use more than a quarter of
the samples, the factors with the most levels are dropped, with a
warning (`qc$budget_dropped`). Samples are summed only over explicit
technical replicate columns; several samples per individual are kept,
with a warning. Automatic selection cannot know a study's design: check
`qc` and pass `covariates` when it matters.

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
#> Warning: edgeR not installed: gene filters use library-size CPM instead of TMM CPM.
#> Warning: DESeq2 / SummarizedExperiment not installed: using log2(1 + CPM) instead of the DESeq2 variance-stabilizing transformation; results differ from a VST cache.
ds
#> <gensbm_dataset 'DEMO': 40 genes x 24 samples -> 22 df_resid (small (<80: pcor_shrink)), outliers removed = 0, covariates = 1>
```
