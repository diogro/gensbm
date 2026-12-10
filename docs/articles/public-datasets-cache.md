# Public datasets and the local cache

Comparing networks across public cohorts only works if every cohort is
processed the same way. `gensbm` can download a study from `recount3`
(GTEx v8, TCGA, SRA) or Expression Atlas, filter and normalize it,
remove outlier samples, project out the covariates, and cache the
result.

## 1. The catalog

The package lists 57 human studies, from small ones (about 28 residual
degrees of freedom) to large ones (more than 700):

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

## 2. Download and cache

[`build_expression_cache()`](https://diogro.github.io/gensbm/reference/build_expression_cache.md)
processes studies from the catalog, or any other `recount3` or
Expression Atlas study id, and stores them under
`tools::R_user_dir("gensbm", "cache")` or a `cache_dir` of your choice:

``` r

# Process and cache three studies
build_expression_cache(ids = c("STAD", "SALIVARY_GLAND", "SRP035988"))

# What is cached: genes, samples, residual df, outliers, covariates
list_cached_expression()

# Load one processed study and fit a network to it
ds <- load_cached_expression("SALIVARY_GLAND")
ds
net <- fit_expression_network(ds, polish = "equilibrate")
```

To run the two steps separately,
[`download_expression_dataset()`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)
returns the raw counts and sample metadata, and
[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
processes them.

The counts are read counts at the real sequencing depth. `recount3`
stores base-pair coverage, and gensbm divides it by each sample’s
average mapped read length to recover them. It does not use
[`recount3::transform_counts()`](https://rdrr.io/pkg/recount3/man/transform_counts.html),
which rescales every sample to 40 million reads.

## 3. What the processing does

[`residualize_expression_dataset()`](https://diogro.github.io/gensbm/reference/residualize_expression_dataset.md)
applies these steps in order:

1.  **Keep control samples** (`control_only = TRUE`): normal tissue in
    TCGA, non-cell-line RNA-seq in GTEx, samples labelled control or
    healthy elsewhere.
2.  **Sum technical replicates** of one individual, with
    [`edgeR::sumTechReps()`](https://rdrr.io/pkg/edgeR/man/sumTechReps.html)
    when `edgeR` is installed.
3.  **Filter genes:** drop genes with no counts, with low counts
    (maximum CPM below 1 or mean CPM below 5), and mitochondrial genes.
    Map Ensembl ids to gene symbols with `org.Hs.eg.db`.
4.  **Choose covariates:** a fixed list of technical and donor
    covariates for GTEx and TCGA. For other studies, covariates that are
    mostly missing or redundant with another are dropped.
5.  **Normalize** with the `DESeq2` variance-stabilizing transform, or
    `log1p_cpm` when `DESeq2` is not installed.
6.  **Remove outlier samples**, found by robust PCA
    ([`rrcov::PcaGrid()`](https://rdrr.io/pkg/rrcov/man/PcaGrid.html),
    `outlier_method = "rpca"`) or by median absolute deviation on
    principal components (`"mad"`), then normalize again without them.
7.  **Project out the covariates** with
    [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md).

## 4. An example that runs offline

This example runs the whole pipeline without a download. It builds a
small count matrix with GTEx-style metadata, containing two groups of
co-expressed genes, one gene with no counts, one mitochondrial gene
(`ENSG00000198888`), a batch effect and one outlier sample, and places
it in a temporary cache:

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

# two groups of genes, each following its own sample-level factor
for (rows in list(3:9, 26:40)) {
  f <- exp(runif(M, -0.35, 0.35))
  cnt[rows, ] <- rpois(length(rows) * M, lambda = 120 * rep(f, each = length(rows)))
}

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
#> calcNormFactors has been renamed to normLibSizes
#> calcNormFactors has been renamed to normLibSizes

list_cached_expression(cache_dir = tmp_cache)[, c("id", "n_genes", "n_samples", "df_resid", "outliers_removed")]
#>          id n_genes n_samples df_resid outliers_removed
#> 1 DEMO_GTEX      40        35       31                1

ds <- load_cached_expression("DEMO_GTEX", cache_dir = tmp_cache)
ds
#> <gensbm_dataset 'DEMO_GTEX': 40 genes x 35 samples -> 31 df_resid (small (<80: pcor_shrink)), outliers removed = 1, covariates = 3>

net <- fit_expression_network(ds, method = "pcor_shrink", density = 0.15)
net
#> <gensbm_network (pcor_shrink, null): 40 genes, 117 edges, B0 = 1, df_resid = 31, DL = 190.83 [null: no modular structure]>
#>   blocks gain 0.0 nats over one block

unlink(tmp_cache, recursive = TRUE)
```
