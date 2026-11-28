.make_modular_expr <- function(n_per, n_blk, M, seed) {
  set.seed(seed)
  N <- n_per * n_blk
  Om <- diag(1.0, N)
  for (b in seq_len(n_blk)) {
    idx <- ((b - 1L) * n_per + 1L):(b * n_per)
    A <- matrix(0, n_per, n_per)
    for (i in seq_len(n_per)) {
      for (sh in c(1L, 2L, 3L)) {
        j <- ((i - 1L + sh) %% n_per) + 1L
        A[i, j] <- 1
        A[j, i] <- 1
      }
    }
    ut <- which(upper.tri(A) & A != 0)
    best_lm <- Inf
    best_S <- NULL
    for (tr in seq_len(30L)) {
      S <- matrix(0, n_per, n_per)
      S[ut] <- sample(rep(c(1, -1), length.out = length(ut)))
      S <- S + t(S)
      lm <- max(abs(eigen(S, symmetric = TRUE, only.values = TRUE)$values))
      if (lm < best_lm) {
        best_lm <- lm
        best_S <- S
      }
    }
    Om[idx, idx] <- diag(n_per) - (0.95 / best_lm) * best_S
  }
  expr <- t(matrix(rnorm(M * N), nrow = M, ncol = N) %*% chol(solve(Om)))
  rownames(expr) <- paste0("G", seq_len(N))
  expr
}

test_that("compare_expression_models detects modular structure vs B = 1 null", {
  expr <- .make_modular_expr(16L, 3L, 140L, seed = 42L)

  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "auto", density = 0.13)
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

  net <- fit_expression_network(noise, method = "pcor_shrink", blocks = "auto", density = 0.15,
                                weight_model = "magnitude")
  expect_equal(net$weight_attr, "abs_z_pcor")
  expect_equal(net$weight_type, "real-exponential")
  expect_false(net$is_modular)

  cmp <- compare_expression_models(net)
  expect_true("null" %in% cmp$summary$model)
  expect_false(cmp$is_modular)
  expect_equal(cmp$best_model, "null")

  w_vec <- rgraphtool::graph_edge_property(net$graph, "abs_z_pcor")
  st_null_ref <- rgraphtool::weighted_block_state(
    net$graph, weights = w_vec, types = "real-exponential",
    blocks = rep.int(1L, N), degree_corrected = TRUE
  )
  dl_null_ref <- rgraphtool::weighted_description_length(st_null_ref)
  dl_null_cmp <- cmp$summary$description_length[cmp$summary$model == "null"]
  expect_equal(dl_null_cmp, dl_null_ref, tolerance = 1e-10)

  # Explicit signed real-normal weights also match exact weighted DL
  cmp_rn <- compare_expression_models(net, weights = "z_pcor", types = "real-normal")
  w_rn <- rgraphtool::graph_edge_property(net$graph, "z_pcor")
  st_rn_ref <- rgraphtool::weighted_block_state(
    net$graph, weights = w_rn, types = "real-normal",
    blocks = rep.int(1L, N), degree_corrected = TRUE
  )
  expect_equal(
    cmp_rn$summary$description_length[cmp_rn$summary$model == "null"],
    rgraphtool::weighted_description_length(st_rn_ref),
    tolerance = 1e-10
  )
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
  expr <- .make_modular_expr(16L, 2L, 140L, seed = 99L)

  net_mod <- fit_expression_network(expr, method = "pcor_shrink", blocks = "modular",
                                    density = 0.20)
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

test_that("unweighted B = 1 null uses the requested degree prior", {
  g <- rgraphtool::graph_create(10L, directed = FALSE)
  rgraphtool::graph_add_edges(g, rbind(t(combn(1:5, 2L)), t(combn(6:10, 2L)), c(5L, 6L)))
  dl_dist <- gensbm:::.null_block_state(g, degree_prior = "distributed")$dl
  dl_unif <- gensbm:::.null_block_state(g, degree_prior = "uniform")$dl
  st <- rgraphtool::block_state(g, blocks = rep(1L, 10L))
  expect_equal(dl_unif, rgraphtool::block_description_length(st, degree_prior = "uniform"))
  expect_false(isTRUE(all.equal(dl_dist, dl_unif)))
})

test_that("compare_expression_models keeps unweighted fits unweighted", {
  expr <- .make_modular_expr(n_per = 8L, n_blk = 2L, M = 60L, seed = 5L)
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.15,
                                weight_model = "unweighted", blocks = "modular")
  cmp <- compare_expression_models(net, models = c("pp", "null"))
  expect_false(cmp$weighted)
})

test_that("numeric weights are read in network$edges order, not graph order", {
  expr <- .make_modular_expr(n_per = 8L, n_blk = 2L, M = 60L, seed = 7L)
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.15,
                                blocks = "modular")
  ex_prop <- gensbm:::.extract_graph_and_weights(net, weights = "abs_z_pcor")
  ex_num <- gensbm:::.extract_graph_and_weights(net, weights = abs(net$edges$z_pcor))
  expect_equal(ex_num$weights, ex_prop$weights)
  expect_error(gensbm:::.extract_graph_and_weights(net, weights = 1:3), "one value per row")
})
