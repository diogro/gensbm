test_that("select_network_method dispatches correctly by df_resid", {
  expect_equal(select_network_method(500L, 30L)$method, "pcor_shrink")
  expect_equal(select_network_method(500L, 79L)$method, "pcor_shrink")
  expect_equal(select_network_method(500L, 80L)$method, "shrink_cov")
  expect_equal(select_network_method(500L, 119L)$method, "shrink_cov")
  expect_equal(select_network_method(500L, 120L)$method, "mdl_cov")
})

test_that("fit_expression_network works across blocks options and design projection", {
  set.seed(42)
  N <- 24L
  M <- 36L
  g_true <- rgraphtool::graph_create(N, directed = FALSE)
  rgraphtool::graph_add_edges(
    g_true,
    rbind(t(combn(1:8, 2L)), t(combn(9:16, 2L)), t(combn(17:24, 2L)))
  )
  E <- rgraphtool::simulate_normal_dynamics(
    g_true, weights = 0.35, sigma = 0.7, n_samples = M, burnin = 100L, mode = "equilibrium"
  )
  meta <- data.frame(batch = factor(rep(c("B1", "B2"), each = M / 2L)))
  X <- model.matrix(~ batch, data = meta)
  Y <- matrix(rnorm(N, 0, 3), N, 1L) %*% t(X[, 2L, drop = FALSE]) + E
  rownames(Y) <- paste0("G", seq_len(N))
  colnames(Y) <- paste0("S", seq_len(M))

  # auto should pick pcor_shrink since df_resid = 34 < 80
  net_nested <- fit_expression_network(Y, col_data = meta, design = ~ batch,
                                       method = "auto", blocks = "general",
                                       nested = TRUE, density = 0.25)
  expect_s3_class(net_nested, "gensbm_network")
  expect_equal(net_nested$method, "pcor_shrink")
  expect_equal(net_nested$block_structure, "general")
  expect_equal(net_nested$model, "sbm_nested")
  expect_equal(net_nested$df_resid, M - 2L)
  expect_length(net_nested$blocks, N)
  expect_true(is.data.frame(net_nested$edges))

  hubs <- hub_genes(net_nested, top_n = 2L)
  expect_true(all(c("gene", "block", "k_in", "k_in_frac") %in% names(hubs)))

  assoc <- correlate_eigengenes(net_nested, traits = data.frame(batch = meta$batch))
  expect_s3_class(assoc, "gensbm_eigengene_traits")

  net_flat <- fit_expression_network(Y, method = "pcor_shrink", blocks = "general",
                                     nested = FALSE, density = 0.25)
  expect_equal(net_flat$model, "sbm_flat")
  expect_null(net_flat$blocks_l1)

  net_mod <- fit_expression_network(Y, method = "pcor_shrink", blocks = "modular",
                                    density = 0.25)
  expect_equal(net_mod$block_structure, "modular")
  expect_true(net_mod$model %in% c("pp", "pp_uniform", "null"))
})

test_that("fit_expression_network supports shrink_cov, mdl_cov, modular blocks, and SummarizedExperiment", {
  set.seed(108)
  N_sh <- 20L
  M_sh <- 130L
  Omega_sh <- diag(1.0, N_sh)
  for (i in seq(1L, N_sh - 1L, by = 2L)) {
    Omega_sh[i, i + 1L] <- Omega_sh[i + 1L, i] <- -0.55
  }
  S_sh <- t(matrix(rnorm(M_sh * N_sh), nrow = M_sh, ncol = N_sh) %*% chol(solve(Omega_sh)))
  rownames(S_sh) <- paste0("Gene", seq_len(N_sh))
  colnames(S_sh) <- paste0("Sample", seq_len(M_sh))

  net_sh <- fit_expression_network(S_sh, method = "shrink_cov", niter = 10L)
  expect_s3_class(net_sh, "gensbm_network")
  expect_equal(net_sh$method, "shrink_cov")
  expect_gte(nrow(net_sh$edges), 1L)

  net_sh_mod <- fit_expression_network(S_sh, method = "shrink_cov",
                                       blocks = "modular", niter = 10L)
  expect_equal(net_sh_mod$block_structure, "modular")
  expect_true(net_sh_mod$model %in% c("pp", "pp_uniform", "null"))
  expect_null(net_sh_mod$blocks_l1)

  N_mdl <- 60L
  M_mdl <- 250L
  Omega_mdl <- diag(1.0, N_mdl)
  for (i in seq(1L, N_mdl - 1L, by = 2L)) {
    Omega_mdl[i, i + 1L] <- Omega_mdl[i + 1L, i] <- -0.65
  }
  S_mdl <- t(matrix(rnorm(M_mdl * N_mdl), nrow = M_mdl, ncol = N_mdl) %*% chol(solve(Omega_mdl)))
  rownames(S_mdl) <- paste0("Gene", seq_len(N_mdl))
  colnames(S_mdl) <- paste0("Sample", seq_len(M_mdl))

  net_mdl <- fit_expression_network(S_mdl, method = "auto", niter = 10L)
  expect_equal(net_mdl$method, "mdl_cov")
  expect_gte(nrow(net_mdl$edges), 10L)

  if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    se <- SummarizedExperiment::SummarizedExperiment(assays = list(vst = S_sh))
    net_se <- fit_expression_network(se, method = "pcor_shrink", density = 0.25)
    expect_s3_class(net_se, "gensbm_network")
    expect_equal(net_se$n_genes, N_sh)
  }
})
