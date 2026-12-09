# Muffle only the expected "optional package missing" fallback warnings, so
# these tests run quietly with or without DESeq2 / edgeR / rrcov installed.
quiet_fallbacks <- function(expr, pattern = "not installed|transformation failed") {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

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
  # two groups of genes that follow their own sample-level factor, so the
  # network has correlations to find once batch is projected out
  for (rows in list(3:9, 26:40)) {
    f <- exp(runif(M, -0.35, 0.35))
    cnt[rows, ] <- rpois(length(rows) * M, lambda = 120 * rep(f, each = length(rows)))
  }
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

  ds <- quiet_fallbacks(residualize_expression_dataset(
    list(counts = cnt, metadata = meta),
    id = "TEST_GTEX",
    group = "GTEx",
    tissue = "test",
    outlier_method = "mad",
    min_max_cpm = 1,
    min_mean_cpm = 5,
    annotate_genes = FALSE
  ))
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

  cache_res <- quiet_fallbacks(build_expression_cache(
    ids = "TEST_GTEX", cache_dir = tmp_dir, catalog_path = cat_path,
    keep_raw = FALSE, outlier_method = "mad", annotate_genes = FALSE
  ))
  expect_equal(length(cache_res$failed), 0L)
  expect_false(file.exists(file.path(tmp_dir, "raw", "TEST_GTEX.rds")))

  man <- list_cached_expression(cache_dir = tmp_dir)
  expect_equal(nrow(man), 1L)
  expect_equal(man$id[1L], "TEST_GTEX")

  ds_loaded <- load_cached_expression("TEST_GTEX", cache_dir = tmp_dir)
  expect_s3_class(ds_loaded, "gensbm_dataset")

  # Direct fit_expression_network on gensbm_dataset object
  net <- expect_no_warning(fit_expression_network(ds_loaded, method = "pcor_shrink", density = 0.15))
  expect_s3_class(net, "gensbm_network")
  expect_equal(net$n_genes, ds_loaded$n_genes)
  expect_lt(net$shrink_lambda, 1)
  expect_gt(nrow(net$edges), 0L)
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
  ds <- quiet_fallbacks(do.call(residualize_expression_dataset,
                                c(list(list(counts = cnt, metadata = meta)), args)))
  ds_p <- quiet_fallbacks(do.call(residualize_expression_dataset,
                                  c(list(list(counts = cnt, metadata = meta_perm)), args)))
  expect_equal(nrow(ds$projected), ds$n_genes)
  expect_equal(ds_p$projected, ds$projected)
})

test_that("residualize_expression_dataset takes given covariates, extra filters and gene hooks", {
  set.seed(3)
  n <- 30
  cnt <- matrix(rpois(60 * n, lambda = 60), 60, n,
                dimnames = list(c(paste0("FBgn", 1:58), "mt:CoI", "mt:ND1"), paste0("S", 1:n)))
  cnt[1:5, ] <- rpois(5 * n, 2)  # low-count genes
  meta <- data.frame(plate = rep(c("p1", "p2", "p3"), length.out = n),
                     sv1 = rnorm(n), constant = "a", junk = rep(c("x", "y"), length.out = n),
                     row.names = colnames(cnt))
  ds <- quiet_fallbacks(residualize_expression_dataset(
    list(counts = cnt, metadata = meta), id = "FLY", remove_outliers = FALSE,
    min_max_cpm = 0, min_mean_cpm = 0, min_mean_count = 10, drop_mt = FALSE,
    covariates = c("plate", "sv1", "constant"), continuous_covariates = "sv1",
    drop_genes = function(g) grepl("^mt:", g),
    annotate_genes = function(g) list(ensembl_id = g, ensembl_id_raw = g, symbol = toupper(g))))
  expect_false(any(grepl("^mt:", rownames(ds$counts))))
  expect_false(any(rownames(ds$counts) %in% paste0("FBgn", 1:5)))
  expect_setequal(colnames(ds$metadata), c("plate", "sv1"))  # constant dropped, junk never used
  expect_equal(ds$qc$covariate_selection, "given")
  expect_equal(ds$qc$continuous_covariates, "sv1")
  expect_equal(ds$genes$symbol, toupper(rownames(ds$counts)))
  expect_equal(ds$df_resid, n - ds$qc$design_columns)
  expect_error(quiet_fallbacks(residualize_expression_dataset(
    list(counts = cnt, metadata = meta), covariates = "nope", remove_outliers = FALSE)),
    "not found")
  expect_error(residualize_expression_dataset(list(counts = cnt, metadata = meta),
                                              covariates = "plate", continuous_covariates = "sv1"),
               "subset")
})

test_that("missing optional packages are reported, never silent", {
  skip_if(requireNamespace("DESeq2", quietly = TRUE), "DESeq2 installed")
  cnt <- matrix(rpois(40 * 24, 80), 40, 24, dimnames = list(paste0("G", 1:40), paste0("S", 1:24)))
  expect_warning(
    ds <- quiet_fallbacks(
      residualize_expression_dataset(list(counts = cnt), id = "D", remove_outliers = FALSE,
                                     min_max_cpm = 0, min_mean_cpm = 0, drop_mt = FALSE,
                                     annotate_genes = FALSE),
      pattern = "edgeR not installed"),
    "log2")
  expect_equal(ds$qc$normalization, "log2_cpm")
})

test_that("automatic covariate selection keeps technical covariates and leaves biology alone", {
  set.seed(1)
  n <- 60
  meta <- data.frame(
    rin = round(runif(n, 5, 9), 2), age = sample(20:80, n, TRUE),
    age_txt = as.character(sample(20:80, n, TRUE)),
    batch = rep(c("b1", "b2", "b3", "b4"), c(29, 28, 2, 1)),
    sex = rep(c("F", "M"), c(48, 12)), disease = rep(c("case", "healthy"), each = 30),
    sample_name = paste0("x", 1:n), stringsAsFactors = FALSE)
  s <- .select_study_covariates(meta)
  expect_setequal(s$continuous_cols, c("rin", "age", "age_txt"))
  expect_setequal(s$categorical_cols, c("batch", "sex"))
  expect_identical(s$audit$condition_columns, "disease")
  expect_false("sample_name" %in% colnames(s$metadata))
  expect_setequal(unique(s$metadata$batch), c("b1", "b2", "other"))  # b3, b4 pooled
  expect_type(s$metadata$age_txt, "double")

  # the design is capped at a quarter of the samples, dropping the widest factor
  meta2 <- data.frame(plate = rep(paste0("p", 1:10), each = 3), lane = rep(c("l1", "l2"), 15))
  expect_warning(s2 <- .select_study_covariates(meta2), "not adjusting for: plate")
  expect_identical(s2$categorical_cols, "lane")
})

test_that("repeated individuals are not summed and NA is not a control label", {
  cnt <- matrix(rpois(5 * 60, 50), 5, dimnames = list(NULL, paste0("S", 1:60)))
  md <- data.frame(individual = rep(paste0("D", 1:20), each = 3), row.names = colnames(cnt))
  expect_warning(r <- .sum_technical_replicates(cnt, md), "several samples per individual")
  expect_equal(ncol(r$counts), 60L)
  md2 <- data.frame(technical_replicate_group = rep(paste0("L", 1:30), each = 2),
                    row.names = colnames(cnt))
  expect_equal(ncol(.sum_technical_replicates(cnt, md2)$counts), 30L)

  meta <- data.frame(disease = c(rep("control", 12), rep(NA, 10), rep("asthma", 8)),
                     row.names = paste0("S", 1:30))
  cnt3 <- matrix(1, 2, 30, dimnames = list(NULL, rownames(meta)))
  f <- .filter_control_samples(cnt3, meta)
  expect_equal(ncol(f$counts), 12L)
  expect_warning(.filter_control_samples(cnt3[, 13:30], meta[13:30, , drop = FALSE]), NA)
  few <- meta[c(1:5, 23:30), , drop = FALSE]
  expect_warning(f2 <- .filter_control_samples(cnt3[, rownames(few)], few), "not restricting")
  expect_equal(ncol(f2$counts), 13L)
})

test_that("recount3 coverage is turned into read counts, and old rescaled caches warn", {
  cov <- matrix(c(1000, 0, 250, 3000, 150, 75), nrow = 3L,
                dimnames = list(paste0("g", 1:3), c("s1", "s2")))
  rc <- .coverage_to_read_counts(cov, c(s1 = 100, s2 = 150))
  expect_identical(storage.mode(rc), "integer")
  expect_equal(unname(rc[, "s1"]), c(10L, 0L, 2L))   # 2.5 rounds to even
  expect_equal(unname(rc[, "s2"]), c(20L, 1L, 0L))
  expect_identical(dimnames(rc), dimnames(cov))
  expect_error(.coverage_to_read_counts(cov, c(100, NA)), "average mapped read length")
  expect_error(.coverage_to_read_counts(cov, 100), "one value per sample")

  tmp_dir <- tempfile("gensbm_cache_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  dir.create(file.path(tmp_dir, "raw"), recursive = TRUE)
  old <- list(id = "OLD", source = "recount3", counts = rc, metadata = data.frame(row.names = colnames(rc)))
  saveRDS(old, file.path(tmp_dir, "raw", "OLD.rds"))
  expect_warning(download_expression_dataset("OLD", cache_dir = tmp_dir), "rescaled to 40 million")
  saveRDS(c(old, list(count_type = "read_counts")), file.path(tmp_dir, "raw", "NEW.rds"))
  expect_no_warning(download_expression_dataset("NEW", cache_dir = tmp_dir))
})
