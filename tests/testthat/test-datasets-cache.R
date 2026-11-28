test_that("expression_dataset_catalog reads bundled human studies cleanly", {
  cat_all <- expression_dataset_catalog()
  expect_true(is.data.frame(cat_all))
  expect_gte(nrow(cat_all), 50L)
  expect_false(any(cat_all$source == "local_dmel"))

  cat_cur <- expression_dataset_catalog(preset = "curated")
  expect_true(all(cat_cur$preset == "curated"))
  expect_true("SALIVARY_GLAND" %in% cat_cur$id)

  cat_ea <- expression_dataset_catalog(source = "EA")
  expect_true(all(cat_ea$source == "EA"))
  expect_true("E-GEUV-1" %in% cat_ea$id)
})

test_that("residualize_expression_dataset filters, VST-normalizes, removes outliers, QR-projects, and feeds fit_expression_network", {
  set.seed(2026L)
  N <- 42L
  M <- 36L
  cnt <- matrix(rpois(N * M, lambda = 120), nrow = N, ncol = M,
                dimnames = list(paste0("ENSG", sprintf("%011d", seq_len(N))),
                                paste0("Sample", seq_len(M))))
  # Inject batch shift and 1 extreme outlier, then zero out silent & MT genes
  batch <- rep(c("B1", "B2"), each = M / 2L)
  cnt[10:25, batch == "B2"] <- cnt[10:25, batch == "B2"] + 80L
  cnt[, 1L] <- cnt[, 1L] + rep(c(500L, 5L), length.out = N)
  cnt[1L, ] <- 0L
  rownames(cnt)[2L] <- "ENSG00000198888"

  meta <- data.frame(
    gtex.sex = rep(c("Male", "Female"), times = M / 2L),
    gtex.smcenter = batch,
    gtex.smrin = seq(5.5, 8.8, length.out = M),
    disease = rep("normal", M),
    row.names = colnames(cnt),
    stringsAsFactors = FALSE
  )

  ds <- residualize_expression_dataset(
    list(counts = cnt, metadata = meta),
    id = "TEST_GTEX",
    group = "GTEx",
    tissue = "test",
    outlier_method = "mad",
    min_max_cpm = 1,
    min_mean_cpm = 5,
    annotate_genes = FALSE
  )
  expect_s3_class(ds, "gensbm_dataset")
  expect_false("ENSG00000198888" %in% rownames(ds$projected))
  expect_false(rownames(cnt)[1L] %in% rownames(ds$projected))
  expect_equal(nrow(ds$projected), ds$n_genes)
  expect_equal(ncol(ds$projected), ds$df_resid)
  expect_gte(ds$n_outliers_removed, 1L)
  expect_false("Sample1" %in% colnames(ds$vst))

  # Offline build_expression_cache + manifest + load_cached_expression
  tmp_dir <- tempfile("gensbm_cache_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  dir.create(file.path(tmp_dir, "raw"), recursive = TRUE)
  saveRDS(list(id = "TEST_GTEX", source = "custom", counts = cnt, metadata = meta),
          file = file.path(tmp_dir, "raw", "TEST_GTEX.rds"))

  cat_path <- file.path(tmp_dir, "datasets.csv")
  utils::write.csv(data.frame(
    id = "TEST_GTEX", source = "recount3", group = "GTEx",
    tissue = "test", class = "control", columns_to_ignore = "",
    preset = "curated", name = "Offline test", stringsAsFactors = FALSE
  ), cat_path, row.names = FALSE)

  cache_res <- build_expression_cache(
    ids = "TEST_GTEX", cache_dir = tmp_dir, catalog_path = cat_path,
    keep_raw = FALSE, outlier_method = "mad", annotate_genes = FALSE
  )
  expect_equal(length(cache_res$failed), 0L)
  expect_false(file.exists(file.path(tmp_dir, "raw", "TEST_GTEX.rds")))

  man <- list_cached_expression(cache_dir = tmp_dir)
  expect_equal(nrow(man), 1L)
  expect_equal(man$id[1L], "TEST_GTEX")

  ds_loaded <- load_cached_expression("TEST_GTEX", cache_dir = tmp_dir)
  expect_s3_class(ds_loaded, "gensbm_dataset")

  # Direct fit_expression_network on gensbm_dataset object
  net <- fit_expression_network(ds_loaded, method = "pcor_shrink", density = 0.15)
  expect_s3_class(net, "gensbm_network")
  expect_equal(net$n_genes, ds_loaded$n_genes)
})

test_that("residualize_expression_dataset handles constant genes and permuted metadata", {
  set.seed(77L)
  N <- 30L
  M <- 24L
  cnt <- matrix(rpois(N * M, lambda = 150), N, M,
                dimnames = list(paste0("ENSG", sprintf("%011d", seq_len(N))),
                                paste0("Sample", seq_len(M))))
  cnt[5L, ] <- 200L  # constant but well expressed: passes CPM filters
  batch <- rep(c("B1", "B2"), each = M / 2L)
  meta <- data.frame(gtex.smcenter = batch, gtex.smrin = seq(6, 9, length.out = M),
                     row.names = colnames(cnt), stringsAsFactors = FALSE)
  meta_perm <- meta[rev(seq_len(M)), , drop = FALSE]

  args <- list(id = "TEST_CONST", group = "GTEx", tissue = "test",
               remove_outliers = FALSE, min_max_cpm = 1, min_mean_cpm = 1,
               annotate_genes = FALSE)
  ds <- do.call(residualize_expression_dataset,
                c(list(list(counts = cnt, metadata = meta)), args))
  ds_p <- do.call(residualize_expression_dataset,
                  c(list(list(counts = cnt, metadata = meta_perm)), args))
  expect_equal(nrow(ds$projected), ds$n_genes)
  expect_equal(ds_p$projected, ds$projected)
})
