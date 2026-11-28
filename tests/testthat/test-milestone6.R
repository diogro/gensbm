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

test_that("polish_network supports equilibrate, anneal, mcmc, restarts across single, dynamics, and layered states", {
  set.seed(123L)
  N <- 20L
  M <- 40L
  Om <- matrix(0, N, N)
  for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.18
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(expr) <- paste0("G", seq_len(N))

  # 1. Nested weighted SBM (pcor_shrink) + anneal history + plot_polish_history
  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "general",
                                nested = TRUE, density = 0.2)
  p_eq <- polish_network(net, method = "equilibrate", wait = 10L, nbreaks = 1L,
                         max_niter = 30L, quench_niter = 5L, expr = expr)
  expect_s3_class(p_eq, "gensbm_network")
  expect_lte(p_eq$polish$dl_after, p_eq$polish$dl_before + 1e-6)

  p_an <- polish_network(net, method = "anneal", niter = 8L, wait = 8L, nbreaks = 1L,
                         max_niter = 25L, quench_niter = 5L, history = TRUE)
  expect_true(is.data.frame(p_an$polish$history))
  expect_gt(nrow(p_an$polish$history), 0L)
  expect_lte(p_an$polish$dl_after, p_an$polish$dl_before + 1e-6)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    gp <- plot_polish_history(p_an)
    expect_s3_class(gp, "ggplot")
    expect_no_error(ggplot2::ggplot_build(gp))
  }

  # 2. mcmc + restarts on modular PP + integrated polish arg in fit_expression_network
  p_mcmc <- polish_network(
    fit_expression_network(expr, method = "pcor_shrink", blocks = "modular", density = 0.2),
    method = "mcmc", niter = 10L, quench_niter = 5L
  )
  expect_lte(p_mcmc$polish$dl_after, p_mcmc$polish$dl_before + 1e-6)

  net_rst <- fit_expression_network(
    expr, method = "pcor_shrink", blocks = "general", density = 0.2,
    polish = "restarts",
    polish_args = list(nruns = 2L, niter = 5L, wait = 5L, nbreaks = 1L,
                       max_niter = 15L, quench_niter = 3L)
  )
  expect_equal(net_rst$polish$method, "restarts")
  expect_lte(net_rst$polish$dl_after, net_rst$polish$dl_before + 1e-6)

  # 3. Dynamics state (shrink_cov): joint = FALSE and joint = TRUE
  set.seed(99L)
  expr_dyn <- t(matrix(rnorm(90L * 16L), 90L, 16L) %*% chol(solve(
    diag(1.05, 16L) - 0.45 * (abs(row(diag(16L)) - col(diag(16L))) == 1 &
                                 ((row(diag(16L)) <= 8 & col(diag(16L)) <= 8) |
                                    (row(diag(16L)) >= 9 & col(diag(16L)) >= 9)))
  )))
  net_dyn <- fit_expression_network(expr_dyn, method = "shrink_cov", xl1 = 0.1, niter = 10L)
  pd_sep <- polish_network(net_dyn, method = "mcmc", niter = 8L, joint = FALSE)
  expect_s3_class(pd_sep$state, "rgraphtool_nested_weighted_block_state")
  expect_lte(pd_sep$polish$dl_after, pd_sep$polish$dl_before + 1e-6)

  pd_jnt <- polish_network(net_dyn, method = "mcmc", niter = 4L, quench_niter = 3L,
                           joint = TRUE, expr = expr_dyn)
  expect_s3_class(pd_jnt$state, "rgraphtool_dynamics_block_state")
  expect_lte(pd_jnt$polish$dl_after, pd_jnt$polish$dl_before + 1e-6)

  # 4. Layered network integrated polishing
  lnet <- fit_layered_expression_network(
    list(ctrl = expr, treat = expr + rnorm(length(expr), sd = 0.1)),
    method = "pcor_shrink", density = 0.2,
    polish = "equilibrate",
    polish_args = list(wait = 8L, nbreaks = 1L, max_niter = 20L, quench_niter = 4L)
  )
  expect_s3_class(lnet, "gensbm_layered_network")
  expect_equal(lnet$polish$method, "equilibrate")
  expect_lte(lnet$polish$dl_after, lnet$polish$dl_before + 1e-6)
})

test_that("polish_network clears stale posterior samples", {
  set.seed(9L)
  N <- 16L
  M <- 40L
  Om <- matrix(0, N, N)
  for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.2
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "general",
                                nested = FALSE, density = 0.2)
  net$bs_samples <- list(list(rep(1L, N)), list(rep(2L, N)))
  pol <- polish_network(net, method = "mcmc", niter = 3L)
  expect_null(pol$bs_samples)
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
