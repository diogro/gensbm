# Curated Public RNA-seq Datasets & Local Caching

Real-world co-expression benchmarks and meta-analyses require consistent
normalization, sample filtering, technical replicate collapsing,
covariate curation, outlier screening, and exact orthogonal
residualization across public cohorts. `gensbm` includes a complete
download, residualization, outlier-removal, and caching pipeline
covering GTEx v8, TCGA, SRA (`recount3`), and Expression Atlas.

## 1. Browsing the curated dataset catalog

`gensbm` bundles a catalog of 57 curated human studies spanning small,
transitional, and large sample regimes (`df_resid` from ~28 to \>700):

``` r

library(gensbm)

cat_all <- expression_dataset_catalog()
table(cat_all$group)
#> 
#>                     GTEx Other - Expression Atlas         Other - recount3 
#>                       24                        4                       18 
#>                     TCGA 
#>                       11

cat_curated <- expression_dataset_catalog(preset = "curated")
head(cat_curated[, c("id", "source", "group", "tissue", "preset")], 8L)
#>               id   source group   tissue  preset
#> 1          BLOOD recount3  GTEx    blood curated
#> 2          COLON recount3  GTEx    colon curated
#> 3           LUNG recount3  GTEx     lung curated
#> 4         BREAST recount3  GTEx   breast curated
#> 5          LIVER recount3  GTEx    liver curated
#> 6       PANCREAS recount3  GTEx pancreas curated
#> 7 SALIVARY_GLAND recount3  GTEx salivary curated
#> 8           BRCA recount3  TCGA   breast curated
```

## 2. Downloading & caching cohorts from recount3 or Expression Atlas

Any catalog study (or any arbitrary `recount3` SRA / `ExpressionAtlas`
study ID) can be downloaded, residualized with sensible defaults,
stripped of sample outliers, and cached locally under
`tools::R_user_dir("gensbm", "cache")` (or a user-chosen `cache_dir`):

``` r

# Build local cache for selected GTEx / TCGA / SRA cohorts
build_expression_cache(ids = c("STAD", "SALIVARY_GLAND", "SRP035988"))

# Inspect cached manifest (n_genes, n_samples, df_resid, regime, outliers, covariates)
list_cached_expression()

# Load a processed gensbm_dataset object and fit directly
ds <- load_cached_expression("SALIVARY_GLAND")
ds
net <- fit_expression_network(ds, polish = "equilibrate")
```

For fine-grained control,
[`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
returns raw integer counts and sample metadata, which can then be passed
into
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md).

## 3. Sensible defaults inside `residualize_expression_dataset()`

When preparing a cohort,
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
applies:

- **Control/normal restriction** (`control_only = TRUE`): keeps
  normal/control tissues (`Solid Tissue Normal`, non-cell-line GTEx
  RNA-seq, `control` / `healthy`).
- **Technical replicate summing**: collapses replicated
  individuals/assays prior to normalization (`edgeR::sumTechReps()` when
  available).
- **Gene screening & annotation**: filters zero-count, low-CPM
  (`max CPM < 1` or `mean CPM < 5`), and human mitochondrial (`MT-*`)
  genes, mapping Ensembl IDs to HGNC symbols via `org.Hs.eg.db`.
- **Study-aware covariate curation**: uses validated GTEx/TCGA technical
  & donor covariates (or automated redundancy/missingness heuristics for
  SRA/EA).
- **Normalization + two-pass outlier removal**: applies `DESeq2` VST
  normalization (falling back cleanly to `log1p_cpm` when `DESeq2` is
  absent), screens outliers via `rrcov::PcaGrid()`
  (`outlier_method = "rpca"`) or MAD PCA (`"mad"`), re-runs VST, and
  removes covariates via exact QR orthogonal projection
  ([`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)).

## 4. Offline reproducible demonstration

To verify the full pipeline without network access, we pass a synthetic
GTEx-like count matrix (containing a silent gene, mitochondrial gene
`ENSG00000198888`, technical batch effect, and one outlier sample) into
a temporary local cache:

``` r

set.seed(2026L)
N <- 42L
M <- 36L
cnt <- matrix(
  rpois(N * M, lambda = 120),
  nrow = N, ncol = M,
  dimnames = list(paste0("ENSG", sprintf("%011d", seq_len(N))),
                  paste0("Sample", seq_len(M)))
)

batch <- rep(c("B1", "B2"), each = M / 2L)
cnt[10:25, batch == "B2"] <- cnt[10:25, batch == "B2"] + 80L
cnt[, 1L] <- cnt[, 1L] + rep(c(500L, 5L), length.out = N)  # outlier sample
cnt[1L, ] <- 0L                                             # silent gene
rownames(cnt)[2L] <- "ENSG00000198888"                      # MT gene

meta <- data.frame(
  gtex.sex = rep(c("Male", "Female"), times = M / 2L),
  gtex.smcenter = batch,
  gtex.smrin = seq(5.5, 8.8, length.out = M),
  disease = rep("normal", M),
  row.names = colnames(cnt),
  stringsAsFactors = FALSE
)

tmp_cache <- tempfile("gensbm_vignette_cache_")
dir.create(file.path(tmp_cache, "raw"), recursive = TRUE)
saveRDS(
  list(id = "DEMO_GTEX", source = "custom", counts = cnt, metadata = meta),
  file = file.path(tmp_cache, "raw", "DEMO_GTEX.rds")
)
cat_csv <- file.path(tmp_cache, "datasets.csv")
utils::write.csv(data.frame(
  id = "DEMO_GTEX", source = "recount3", group = "GTEx",
  tissue = "demo", class = "control", columns_to_ignore = "",
  preset = "curated", name = "Offline GTEx demo", stringsAsFactors = FALSE
), cat_csv, row.names = FALSE)

build_expression_cache(
  ids = "DEMO_GTEX",
  cache_dir = tmp_cache,
  catalog_path = cat_csv,
  outlier_method = "mad",
  annotate_genes = FALSE
)
#> Warning: edgeR not installed: gene filters use library-size CPM instead of TMM
#> CPM.
#> Warning: DESeq2 / SummarizedExperiment not installed: using log2(1 + CPM)
#> instead of the DESeq2 variance-stabilizing transformation; results differ from
#> a VST cache.
#> Warning: DESeq2 / SummarizedExperiment not installed: using log2(1 + CPM)
#> instead of the DESeq2 variance-stabilizing transformation; results differ from
#> a VST cache.

list_cached_expression(cache_dir = tmp_cache)[, c("id", "n_genes", "n_samples", "df_resid", "outliers_removed")]
#>          id n_genes n_samples df_resid outliers_removed
#> 1 DEMO_GTEX      40        35       31                1

ds <- load_cached_expression("DEMO_GTEX", cache_dir = tmp_cache)
ds
#> <gensbm_dataset 'DEMO_GTEX': 40 genes x 35 samples -> 31 df_resid (small (<80: pcor_shrink)), outliers removed = 1, covariates = 3>

net <- fit_expression_network(ds, method = "pcor_shrink", density = 0.15)
#> Warning: pcor_shrink: every partial correlation is 0 (shrinkage intensity 1);
#> the data hold no estimable correlation signal, so the network has no edges
net
#> <gensbm_network (pcor_shrink, null): 40 genes, 0 edges, B0 = 1, df_resid = 31, DL = 0.00 [null: no modular structure]>
#>   blocks gain 0.0 nats over one block

unlink(tmp_cache, recursive = TRUE)
```
