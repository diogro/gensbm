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

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
\
`cat_all`` ``<-`` `[`expression_dataset_catalog`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)`(``)`\
[`table`](https://rdrr.io/r/base/table.html)`(``cat_all``$``group``)`\
`#> `\
`#>                     GTEx Other - Expression Atlas         Other - recount3 `\
`#>                       24                        4                       18 `\
`#>                     TCGA `\
`#>                       11`\
\
`cat_curated`` ``<-`` `[`expression_dataset_catalog`](https://diogro.github.io/gensbm/reference/expression_dataset_catalog.md)`(``preset ``=`` ``"curated"``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``cat_curated``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"source"``, ``"group"``, ``"tissue"``, ``"preset"``)``]``, ``8L``)`\
`#>               id   source group   tissue  preset`\
`#> 1          BLOOD recount3  GTEx    blood curated`\
`#> 2          COLON recount3  GTEx    colon curated`\
`#> 3           LUNG recount3  GTEx     lung curated`\
`#> 4         BREAST recount3  GTEx   breast curated`\
`#> 5          LIVER recount3  GTEx    liver curated`\
`#> 6       PANCREAS recount3  GTEx pancreas curated`\
`#> 7 SALIVARY_GLAND recount3  GTEx salivary curated`\
`#> 8           BRCA recount3  TCGA   breast curated`

## 2. Downloading & caching cohorts from recount3 or Expression Atlas

Any catalog study (or any arbitrary `recount3` SRA / `ExpressionAtlas`
study ID) can be downloaded, residualized with sensible defaults,
stripped of sample outliers, and cached locally under
`tools::R_user_dir("gensbm", "cache")` (or a user-chosen `cache_dir`):

\
`# Build local cache for selected GTEx / TCGA / SRA cohorts`\
[`build_expression_cache`](https://diogro.github.io/gensbm/reference/build_expression_cache.md)`(``ids ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"STAD"``, ``"SALIVARY_GLAND"``, ``"SRP035988"``)``)`\
\
`# Inspect cached manifest (n_genes, n_samples, df_resid, regime, outliers, covariates)`\
[`list_cached_expression`](https://diogro.github.io/gensbm/reference/list_cached_expression.md)`(``)`\
\
`# Load a processed gensbm_dataset object and fit directly`\
`ds`` ``<-`` `[`load_cached_expression`](https://diogro.github.io/gensbm/reference/load_cached_expression.md)`(``"SALIVARY_GLAND"``)`\
`ds`\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(``ds``, polish ``=`` ``"equilibrate"``)`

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
  individuals/assays prior to normalization
  ([`edgeR::sumTechReps()`](https://rdrr.io/pkg/edgeR/man/sumTechReps.html)
  when available).
- **Gene screening & annotation**: filters zero-count, low-CPM
  (`max CPM < 1` or `mean CPM < 5`), and human mitochondrial (`MT-*`)
  genes, mapping Ensembl IDs to HGNC symbols via `org.Hs.eg.db`.
- **Study-aware covariate curation**: uses validated GTEx/TCGA technical
  & donor covariates (or automated redundancy/missingness heuristics for
  SRA/EA).
- **Normalization + two-pass outlier removal**: applies `DESeq2` VST
  normalization (falling back cleanly to `log1p_cpm` when `DESeq2` is
  absent), screens outliers via
  [`rrcov::PcaGrid()`](https://rdrr.io/pkg/rrcov/man/PcaGrid.html)
  (`outlier_method = "rpca"`) or MAD PCA (`"mad"`), re-runs VST, and
  removes covariates via exact QR orthogonal projection
  ([`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)).

## 4. Offline reproducible demonstration

To verify the full pipeline without network access, we pass a synthetic
GTEx-like count matrix (containing a silent gene, mitochondrial gene
`ENSG00000198888`, technical batch effect, and one outlier sample) into
a temporary local cache:

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2026L``)`\
`N`` ``<-`` ``42L`\
`M`` ``<-`` ``36L`\
`cnt`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  `[`rpois`](https://rdrr.io/r/stats/Poisson.html)`(``N`` ``*`` ``M``, lambda ``=`` ``120``)``,`\
`  nrow ``=`` ``N``, ncol ``=`` ``M``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"ENSG"``, `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%011d"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``N``)``)``)``,`\
`                  `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"Sample"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``M``)``)``)`\
`)`\
\
`batch`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"B1"``, ``"B2"``)``, each ``=`` ``M`` ``/`` ``2L``)`\
`cnt``[``10``:``25``, ``batch`` ``==`` ``"B2"``]`` ``<-`` ``cnt``[``10``:``25``, ``batch`` ``==`` ``"B2"``]`` ``+`` ``80L`\
`cnt``[``, ``1L``]`` ``<-`` ``cnt``[``, ``1L``]`` ``+`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``500L``, ``5L``)``, length.out ``=`` ``N``)``  ``# outlier sample`\
`cnt``[``1L``, ``]`` ``<-`` ``0L``                                             ``# silent gene`\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``cnt``)``[``2L``]`` ``<-`` ``"ENSG00000198888"``                      ``# MT gene`\
\
`meta`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  gtex.sex ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"Male"``, ``"Female"``)``, times ``=`` ``M`` ``/`` ``2L``)``,`\
`  gtex.smcenter ``=`` ``batch``,`\
`  gtex.smrin ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``5.5``, ``8.8``, length.out ``=`` ``M``)``,`\
`  disease ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``"normal"``, ``M``)``,`\
`  row.names ``=`` `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``cnt``)``,`\
`  stringsAsFactors ``=`` ``FALSE`\
`)`\
\
`tmp_cache`` ``<-`` `[`tempfile`](https://rdrr.io/r/base/tempfile.html)`(``"gensbm_vignette_cache_"``)`\
[`dir.create`](https://rdrr.io/r/base/files2.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``tmp_cache``, ``"raw"``)``, recursive ``=`` ``TRUE``)`\
[`saveRDS`](https://rdrr.io/r/base/readRDS.html)`(`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``id ``=`` ``"DEMO_GTEX"``, source ``=`` ``"custom"``, counts ``=`` ``cnt``, metadata ``=`` ``meta``)``,`\
`  file ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(``tmp_cache``, ``"raw"``, ``"DEMO_GTEX.rds"``)`\
`)`\
`cat_csv`` ``<-`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(``tmp_cache``, ``"datasets.csv"``)`\
`utils``::`[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  id ``=`` ``"DEMO_GTEX"``, source ``=`` ``"recount3"``, group ``=`` ``"GTEx"``,`\
`  tissue ``=`` ``"demo"``, class ``=`` ``"control"``, columns_to_ignore ``=`` ``""``,`\
`  preset ``=`` ``"curated"``, name ``=`` ``"Offline GTEx demo"``, stringsAsFactors ``=`` ``FALSE`\
`)``, ``cat_csv``, row.names ``=`` ``FALSE``)`\
\
[`build_expression_cache`](https://diogro.github.io/gensbm/reference/build_expression_cache.md)`(`\
`  ids ``=`` ``"DEMO_GTEX"``,`\
`  cache_dir ``=`` ``tmp_cache``,`\
`  catalog_path ``=`` ``cat_csv``,`\
`  outlier_method ``=`` ``"mad"``,`\
`  annotate_genes ``=`` ``FALSE`\
`)`\
\
[`list_cached_expression`](https://diogro.github.io/gensbm/reference/list_cached_expression.md)`(``cache_dir ``=`` ``tmp_cache``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"n_genes"``, ``"n_samples"``, ``"df_resid"``, ``"outliers_removed"``)``]`\
`#>          id n_genes n_samples df_resid outliers_removed`\
`#> 1 DEMO_GTEX      40        35       31                1`\
\
`ds`` ``<-`` `[`load_cached_expression`](https://diogro.github.io/gensbm/reference/load_cached_expression.md)`(``"DEMO_GTEX"``, cache_dir ``=`` ``tmp_cache``)`\
`ds`\
`#> <gensbm_dataset 'DEMO_GTEX': 40 genes x 35 samples -> 31 df_resid (small (<80: pcor_shrink)), outliers removed = 1, covariates = 3>`\
\
`net`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(``ds``, method ``=`` ``"pcor_shrink"``, density ``=`` ``0.15``)`\
`net`\
`#> <gensbm_network (pcor_shrink, null): 40 genes, 117 edges, B0 = 1, df_resid = 31, DL = 160.11 [null: no modular structure]>`\
\
[`unlink`](https://rdrr.io/r/base/unlink.html)`(``tmp_cache``, recursive ``=`` ``TRUE``)`
