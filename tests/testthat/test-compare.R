test_that("compare_expression_models detects modular structure vs B = 1 null", {
  set.seed(42)
  N <- 24L
  M <- 80L
  Omega <- matrix(0, N, N)
  for (b in 0:2) {
    idx <- (b * 8L + 1L):((b + 1L) * 8L)
    pairs <- t(combn(idx, 2L))
    for (r in seq_len(nrow(pairs))) {
      Omega[pairs[r, 1L], pairs[r, 2L]] <- Omega[pairs[r, 2L], pairs[r, 1L]] <- -0.15
    }
  }
  diag(Omega) <- rowSums(abs(Omega)) + 0.15
  expr <- t(matrix(rnorm(M * N), nrow = M, ncol = N) %*% chol(solve(Omega)))
  rownames(expr) <- paste0("G", seq_len(N))

  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "auto", density = 0.25)
  expect_s3_class(net, "gensbm_network")
  expect_true(net$is_modular)
  expect_s3_class(net$model_comparison, "gensbm_model_comparison")

  cmp <- net$model_comparison
  expect_true(cmp$is_modular)
  expect_gt(cmp$log_bf_vs_null, 5)
  expect_equal(sum(cmp$summary$posterior_weight), 1, tolerance = 1e-10)
  expect_lt(max(abs(cmp$log_bayes_factors + t(cmp$log_bayes_factors))), 1e-10)

  expect_output(print(cmp), "modular structure supported")
  expect_output(print(net), "<gensbm_network")
})

test_that("B = 1 null comparison matches exact weighted_description_length on pure noise", {
  set.seed(123)
  N <- 24L
  M <- 40L
  noise <- matrix(rnorm(N * M), nrow = N, ncol = M)

  net <- fit_expression_network(noise, method = "pcor_shrink", blocks = "auto", density = 0.15)
  cmp <- compare_expression_models(net)
  expect_true("null" %in% cmp$summary$model)
  if (!isTRUE(cmp$is_modular)) {
    expect_equal(cmp$best_model, "null")
  }

  w_vec <- rgraphtool::graph_edge_property(net$graph, "z_pcor")
  st_null_ref <- rgraphtool::weighted_block_state(
    net$graph, weights = w_vec, types = "real-normal",
    blocks = rep.int(1L, N), degree_corrected = TRUE
  )
  dl_null_ref <- rgraphtool::weighted_description_length(st_null_ref)
  dl_null_cmp <- cmp$summary$description_length[cmp$summary$model == "null"]
  expect_equal(dl_null_cmp, dl_null_ref, tolerance = 1e-10)
})

test_that("Stage 1 collapse guardrail falls back when mdl_cov returns 0 edges", {
  set.seed(7)
  N <- 20L
  M <- 130L
  noise <- matrix(rnorm(N * M), nrow = N, ncol = M)

  # Without fallback: mdl_cov returns 0 edges and is_modular = FALSE
  net_nofb <- fit_expression_network(noise, method = "auto", fallback = FALSE, niter = 6L)
  expect_equal(net_nofb$method, "mdl_cov")
  expect_equal(nrow(net_nofb$edges), 0L)
  expect_false(net_nofb$is_modular)
  expect_null(net_nofb$fallback_from)

  # With fallback = TRUE: falls back cleanly with diagnostic message(s)
  suppressMessages(expect_message(
    net_fb <- fit_expression_network(noise, method = "auto", fallback = TRUE,
                                     niter = 6L, density = 0.15),
    "falling back"
  ))
  expect_true(net_fb$method %in% c("shrink_cov", "pcor_shrink"))
  expect_true("mdl_cov" %in% net_fb$fallback_from)
  expect_gt(nrow(net_fb$edges), 0L)
})

test_that("fit_expression_network supports blocks = 'modular' and posterior comparison", {
  set.seed(99)
  N <- 20L
  M <- 80L
  Omega <- matrix(0, N, N)
  for (b in 0:1) {
    idx <- (b * 10L + 1L):((b + 1L) * 10L)
    pairs <- t(combn(idx, 2L))
    for (r in seq_len(nrow(pairs))) {
      Omega[pairs[r, 1L], pairs[r, 2L]] <- Omega[pairs[r, 2L], pairs[r, 1L]] <- -0.14
    }
  }
  diag(Omega) <- rowSums(abs(Omega)) + 0.15
  expr <- t(matrix(rnorm(M * N), nrow = M, ncol = N) %*% chol(solve(Omega)))

  net_mod <- fit_expression_network(expr, method = "pcor_shrink", blocks = "modular",
                                    density = 0.25)
  expect_equal(net_mod$block_structure, "modular")
  expect_true(net_mod$model %in% c("pp", "pp_uniform"))
  expect_true(net_mod$is_modular)
  expect_null(net_mod$blocks_l1)

  cmp_post <- compare_expression_models(
    net_mod,
    models = c("sbm_nested", "pp", "null"),
    method = "posterior",
    nsamples = 15L, burnin = 10L, thin = 1L
  )
  expect_equal(cmp_post$method, "posterior")
  expect_true("neg_log_evidence" %in% names(cmp_post$summary))
  expect_equal(cmp_post$summary$posterior_entropy[cmp_post$summary$model == "null"], 0)

  wcmp <- compare_expression_weights(net_mod, candidates = c("real-normal"))
  expect_s3_class(wcmp, "rgraphtool_weight_model_comparison")
})

test_that("compare_expression_models handles empty graphs gracefully", {
  g_empty <- rgraphtool::graph_create(10L, directed = FALSE)
  cmp_empty <- compare_expression_models(g_empty)
  expect_equal(cmp_empty$best_model, "null")
  expect_false(cmp_empty$is_modular)
  expect_equal(cmp_empty$log_bf_vs_null, 0)
})
