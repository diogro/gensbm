test_that("cv_expression_network evaluates held-out R2, loglik, and fold stability", {
  set.seed(42)
  N <- 20L
  M <- 60L
  Om <- diag(1.0, N)
  for (i in seq(1L, N - 1L, by = 2L)) {
    Om[i, i + 1L] <- Om[i + 1L, i] <- -0.55
  }
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(expr) <- paste0("G", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))

  cv <- cv_expression_network(
    expr, method = "pcor_shrink", blocks = "modular",
    k = 3L, density = c(0.08, 0.20), seed = 10L
  )
  expect_s3_class(cv, "gensbm_cv")
  expect_equal(cv$k, 3L)
  expect_equal(cv$param_name, "density")
  expect_equal(nrow(cv$summary), 2L)
  expect_equal(nrow(cv$fold_results), 6L)
  expect_gt(cv$summary$mean_r2[1L], 0.1)
  expect_true(all(is.finite(cv$summary$mean_loglik)))
  expect_true(all(cv$summary$mean_nmi >= 0 & cv$summary$mean_nmi <= 1))
  expect_true(all(cv$summary$mean_ari <= 1))
  expect_length(cv$gene_stability, N)
  expect_true(all(cv$gene_stability >= 0 & cv$gene_stability <= 1))
  expect_output(print(cv), "<gensbm_cv")

  # Trivial B = 1 partitions must not inflate fold NMI / ARI stability
  pm_triv <- .partition_metrics(rep.int(1L, 20L), rep.int(1L, 20L))
  expect_equal(pm_triv$nmi, 0)
  expect_equal(pm_triv$ari, 0)
})

test_that("cv_expression_network performs leakage-free nuisance projection and supports shrink_cov", {
  set.seed(7)
  N <- 16L
  M <- 60L
  Om <- diag(1.0, N)
  for (i in seq(1L, N - 1L, by = 2L)) {
    Om[i, i + 1L] <- Om[i + 1L, i] <- -0.60
  }
  E <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  meta <- data.frame(batch = factor(rep(c("B1", "B2"), each = M / 2L)))
  X <- model.matrix(~ batch, data = meta)
  Y <- matrix(rnorm(N, 0, 3), N, 1L) %*% t(X[, 2L, drop = FALSE]) + E
  rownames(Y) <- paste0("Gene", seq_len(N))
  colnames(Y) <- paste0("Sample", seq_len(M))

  cv_nuis <- cv_expression_network(
    Y, col_data = meta, design = ~ batch,
    method = "pcor_shrink", k = 3L, density = 0.08, seed = 2L
  )
  expect_gt(cv_nuis$summary$mean_r2[1L], 0.15)

  cv_sh <- cv_expression_network(
    E, method = "shrink_cov", k = 3L, xl1 = c(0.25, 0.5),
    niter = 6L, seed = 3L
  )
  expect_equal(cv_sh$param_name, "xl1")
  expect_equal(nrow(cv_sh$summary), 2L)

  if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(vst = Y), colData = meta
    )
    cv_se <- cv_expression_network(
      se, design = ~ batch, method = "pcor_shrink",
      k = 2L, density = 0.20, seed = 4L
    )
    expect_equal(cv_se$k, 2L)
  }
})

test_that("sample_module_posterior quantifies gene certainty across single and layered networks", {
  set.seed(123)
  N <- 20L
  M <- 80L
  Om <- matrix(0, N, N)
  for (g in list(1:10, 11:20)) {
    pairs <- t(combn(g, 2L))
    for (r in seq_len(nrow(pairs))) {
      Om[pairs[r, 1L], pairs[r, 2L]] <- Om[pairs[r, 2L], pairs[r, 1L]] <- -0.14
    }
  }
  diag(Om) <- rowSums(abs(Om)) + 0.15
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(expr) <- paste0("G", seq_len(N))

  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "general",
                                nested = TRUE, density = 0.25)
  post <- sample_module_posterior(net, nsamples = 20L, thin = 2L, burnin = 10L)
  expect_s3_class(post, "gensbm_posterior")
  expect_equal(nrow(post$marginals), N)
  expect_equal(rowSums(post$marginals), stats::setNames(rep(1, N), rownames(expr)),
               tolerance = 1e-10)
  expect_true(all(c("gene", "consensus_block", "max_prob", "entropy",
                    "second_block", "second_prob", "role") %in% names(post$gene_certainty)))
  expect_true(all(post$gene_certainty$role %in% c("core", "bridge")))
  # consensus labels refer to the fitted network's blocks
  gc <- post$gene_certainty
  expect_gt(mean(gc$consensus_block == net$blocks), 0.7)
  top_col <- colnames(post$marginals)[apply(post$marginals, 1L, which.max)]
  expect_gt(mean(top_col == paste0("B", gc$consensus_block)), 0.7)
  expect_gte(post$n_modes, 1L)
  expect_output(print(post), "<gensbm_posterior")

  # Level 1 hierarchy projection
  if (!is.null(net$blocks_l1)) {
    post_l1 <- sample_module_posterior(net, nsamples = 15L, thin = 2L,
                                       burnin = 5L, level = 1L)
    expect_equal(nrow(post_l1$marginals), N)
  }

  # Reuse bs_samples from shrink_cov dynamics reconstruction
  net_dyn <- fit_expression_network(expr, method = "shrink_cov",
                                    niter = 6L, nsamples = 6L)
  post_dyn <- sample_module_posterior(net_dyn)
  expect_s3_class(post_dyn, "gensbm_posterior")
  expect_equal(post_dyn$nsamples, 6L)

  # Layered network posterior
  e2 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(e2) <- rownames(expr)
  lnet <- fit_layered_expression_network(list(c1 = expr, c2 = e2),
                                         blocks = "general", density = 0.25)
  post_lay <- sample_module_posterior(lnet, nsamples = 15L, thin = 2L, burnin = 5L)
  expect_s3_class(post_lay, "gensbm_posterior")
  expect_equal(nrow(post_lay$marginals), N)

  # Empty graph graceful fallback
  noise <- matrix(rnorm(12L * 100L), nrow = 12L, ncol = 100L)
  net_empty <- fit_expression_network(noise, method = "mdl_cov", fallback = FALSE, niter = 4L)
  post_empty <- sample_module_posterior(net_empty)
  expect_equal(post_empty$n_modes, 1L)
  expect_false(post_empty$is_multimodal)
  expect_equal(post_empty$gene_certainty$max_prob, rep(1, 12L))
})

test_that("CV nonparanormal maps test folds through training marginals", {
  set.seed(8L)
  E_tr <- matrix(rnorm(3 * 20), 3, 20)
  np <- gensbm:::.nonparanormal_train_test(E_tr, E_tr[, 1:5, drop = FALSE])
  expect_equal(np$Z_te, np$Z_tr[, 1:5], ignore_attr = TRUE)
  # a test value beyond the training range maps half a rank past the extreme
  np2 <- gensbm:::.nonparanormal_train_test(E_tr, matrix(c(100, -100), 3, 2, byrow = TRUE))
  expect_true(all(is.finite(np2$Z_te)))
  expect_true(all(np2$Z_te[, 1] > apply(np$Z_tr, 1L, max)))
  expect_true(all(np2$Z_te[, 2] < apply(np$Z_tr, 1L, min)))
})

test_that("CV folds are stratified by categorical design variables", {
  set.seed(9L)
  cd <- data.frame(batch = factor(rep(c("a", "b"), c(30L, 6L))), age = rnorm(36))
  st <- gensbm:::.design_strata(~ batch + age, cd, 36L)
  folds <- gensbm:::.stratified_folds(36L, 3L, st)
  tab <- table(folds, cd$batch)
  expect_true(all(tab[, "b"] == 2L))
  expect_true(all(tab[, "a"] == 10L))
})

test_that("multi-chain posterior pools chains and reports what holds across modes", {
  data(example_expression)
  set.seed(1)
  net <- fit_expression_network(example_expression$expr, col_data = example_expression$col_data,
                                design = ~ batch, method = "pcor_shrink", density = 0.025,
                                blocks = "general", nruns = 2L)
  post <- sample_module_posterior(net, nsamples = 15L, thin = 2L, burnin = 10L, chains = 3L)
  expect_equal(post$chains, 3L)
  expect_equal(sum(post$chain_modes), post$nsamples)
  expect_equal(nrow(post$mode_table), post$n_modes)
  expect_equal(sum(post$mode_table$sample_share), 1)
  expect_equal(sum(post$mode_table$evidence_weight), 1)
  expect_true(all(post$gene_certainty$cross_mode_stability >= 0 &
                    post$gene_certainty$cross_mode_stability <= 1))
  expect_setequal(post$module_robustness$module, unique(post$consensus))
  expect_equal(sum(post$module_robustness$size), net$n_genes)
  one <- sample_module_posterior(net, nsamples = 15L, thin = 2L, burnin = 10L, chains = 1L)
  expect_equal(one$chains, 1L)
  expect_false(one$chains_mix)
})
