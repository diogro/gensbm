test_that("build_layered_expression_graph and compare_condition_networks detect conserved vs rewired co-expression", {
  set.seed(2026)
  N <- 24L
  M <- 100L

  # Sparse 2-regular ring-block precision matrix (true |pcor| ~ 0.40)
  make_ring_omega <- function(groups, w = -0.40) {
    Om <- diag(1.0, N)
    for (g in groups) {
      k <- length(g)
      for (i in seq_len(k)) {
        u <- g[i]
        v <- g[(i %% k) + 1L]
        Om[u, v] <- Om[v, u] <- w
      }
    }
    diag(Om) <- rowSums(abs(Om)) - diag(Om) + 0.20
    Om
  }

  Om_A <- make_ring_omega(list(1:12, 13:24), w = -0.40)
  S_A <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om_A)))
  S_A2 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om_A)))
  rownames(S_A) <- rownames(S_A2) <- paste0("G", seq_len(N))
  colnames(S_A) <- paste0("A1_", seq_len(M))
  colnames(S_A2) <- paste0("A2_", seq_len(M))

  # Add strong batch shift on combined matrix + condition split
  meta_cons <- data.frame(
    condition = factor(rep(c("ctrl", "treat"), each = M)),
    batch = factor(rep(c("b1", "b2"), times = M))
  )
  X_b <- model.matrix(~ batch, data = meta_cons)
  Y_cons <- cbind(S_A, S_A2) + matrix(rnorm(N, 0, 3), N, 1L) %*% t(X_b[, 2L, drop = FALSE])
  rownames(Y_cons) <- paste0("G", seq_len(N))
  colnames(Y_cons) <- rownames(meta_cons) <- paste0("S", seq_len(2L * M))

  lg_cons <- build_layered_expression_graph(
    Y_cons, condition = "condition", col_data = meta_cons,
    design = ~ batch, density = 0.15
  )
  expect_s3_class(lg_cons, "gensbm_layered_graph")
  expect_equal(lg_cons$n_layers, 2L)
  expect_equal(lg_cons$layer_names, c("ctrl", "treat"))
  expect_gt(lg_cons$pairwise_jaccard[1L, 2L], 0.35)

  cmp_cons <- compare_condition_networks(lg_cons, blocks = "general")
  expect_s3_class(cmp_cons, "gensbm_condition_comparison")
  expect_false(cmp_cons$is_rewired)
  expect_lt(cmp_cons$log_bf_rewired_vs_conserved, 0)
  expect_output(print(cmp_cons), "conserved co-expression supported")

  # Rewired condition B: permuted blocks + positive off-diagonal (sign flip)
  Om_B <- make_ring_omega(list(c(1:6, 13:18), c(7:12, 19:24)), w = 0.40)
  S_B <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om_B)))
  rownames(S_B) <- paste0("G", seq_len(N))
  colnames(S_B) <- paste0("B_", seq_len(M))

  lg_rw <- build_layered_expression_graph(list(ctrl = S_A, treat = S_B), density = 0.15)
  cmp_rw <- compare_condition_networks(lg_rw, blocks = "auto")
  expect_true(cmp_rw$is_rewired)
  expect_gt(cmp_rw$log_bf_rewired_vs_conserved, 5)
  expect_output(print(cmp_rw), "rewiring supported")
})

test_that("fit_layered_expression_network and rewiring diagnostics work end-to-end", {
  set.seed(17)
  N <- 20L
  M <- 90L

  make_ring_20 <- function(w1 = -0.40, w2 = -0.40) {
    Om <- diag(1.0, N)
    g1 <- 1:10
    g2 <- 11:20
    for (i in seq_along(g1)) {
      u <- g1[i]; v <- g1[(i %% length(g1)) + 1L]
      Om[u, v] <- Om[v, u] <- w1
    }
    for (i in seq_along(g2)) {
      u <- g2[i]; v <- g2[(i %% length(g2)) + 1L]
      Om[u, v] <- Om[v, u] <- w2
    }
    diag(Om) <- rowSums(abs(Om)) - diag(Om) + 0.20
    Om
  }

  Om_A <- make_ring_20(w1 = -0.40, w2 = -0.40)
  # Condition B flips block 1 sign and weakens block 2
  Om_B <- make_ring_20(w1 = 0.40, w2 = -0.05)

  e_a <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om_A)))
  e_b <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om_B)))
  rownames(e_a) <- rownames(e_b) <- paste0("Gene", seq_len(N))

  lnet <- fit_layered_expression_network(
    list(ctrl = e_a, stim = e_b),
    blocks = "auto", layers_mode = "auto", density = 0.15
  )
  expect_s3_class(lnet, "gensbm_layered_network")
  expect_equal(lnet$n_layers, 2L)
  expect_length(lnet$blocks, N)
  expect_length(lnet$eigengenes, 2L)
  expect_output(print(lnet), "<gensbm_layered_network")

  # Works with module_eigengenes() directly on gensbm_layered_network
  me_a <- module_eigengenes(e_a, lnet, level = 0L, min_module_size = 1L)
  expect_equal(nrow(me_a$eigengenes), M)

  # Localized rewiring tables
  mr <- module_rewiring(lnet)
  expect_true(all(c("block", "size", "mean_jaccard", "max_delta_z") %in% names(mr)))
  expect_gte(nrow(mr), 1L)

  dh <- differential_hubs(lnet, top_n = 5L)
  expect_equal(nrow(dh), 5L)
  expect_true(all(c("gene", "delta_k_in", "delta_k_total") %in% names(dh)))

  de <- differential_edges(lnet)
  expect_gt(nrow(de), 0L)
  expect_true(all(de$status %in% c("gained", "lost", "sign_flipped", "rewired", "conserved")))
  expect_true(any(de$padj < 0.05))

  # Explicit general flat and modular fits
  lnet_flat <- fit_layered_expression_network(
    lnet$layered_graph, blocks = "general", layers_mode = "independent", nested = FALSE
  )
  expect_null(lnet_flat$blocks_l1)

  lnet_mod <- fit_layered_expression_network(
    lnet$layered_graph, blocks = "modular", layers_mode = "conserved"
  )
  expect_equal(lnet_mod$model, "pp_edge_covariates")
})

test_that("compare_condition_networks supports 3 layers, posterior evidence, SummarizedExperiment, and shrink_cov", {
  set.seed(55)
  N <- 16L
  M <- 40L
  Om <- diag(1.0, N)
  for (i in seq(1L, N - 1L, by = 2L)) {
    Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  }
  mats <- lapply(seq_len(3L), function(k) {
    m <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
    rownames(m) <- paste0("G", seq_len(N))
    m
  })
  names(mats) <- c("L1", "L2", "L3")

  cmp_post <- compare_condition_networks(
    mats, blocks = "general", density = 0.25,
    method = "posterior", nsamples = 15L, burnin = 10L, thin = 1L
  )
  expect_equal(cmp_post$n_layers, 3L)
  expect_equal(cmp_post$method, "posterior")
  expect_true("neg_log_evidence" %in% names(cmp_post$summary))

  lg_sh <- build_layered_expression_graph(mats[1:2], method = "shrink_cov", niter = 6L)
  expect_s3_class(lg_sh, "gensbm_layered_graph")

  if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    comb <- cbind(mats[[1L]], mats[[2L]])
    colnames(comb) <- paste0("S", seq_len(ncol(comb)))
    cd <- data.frame(
      cond = factor(rep(c("C1", "C2"), each = M)),
      row.names = colnames(comb)
    )
    se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(vst = comb), colData = cd
    )
    lg_se <- build_layered_expression_graph(se, condition = "cond", density = 0.25)
    expect_equal(lg_se$layer_names, c("C1", "C2"))
  }
})

test_that("module_rewiring reports NA Jaccard for blocks without edges", {
  set.seed(21L)
  N <- 12L
  M <- 40L
  Om <- diag(1, N)
  for (i in 1:5) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.35
  mk <- function() {
    e <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
    rownames(e) <- paste0("G", seq_len(N))
    e
  }
  lg <- build_layered_expression_graph(list(a = mk(), b = mk()), density = 0.1)
  # Put two genes that share no edge in any layer into their own block.
  ue <- lg$union_edges
  linked <- paste(pmin(ue$from, ue$to), pmax(ue$from, ue$to))
  cand <- t(combn(7:12, 2L))
  free <- cand[!paste(cand[, 1L], cand[, 2L]) %in% linked, , drop = FALSE]
  skip_if(nrow(free) == 0L, "no edge-free gene pair in fixture")
  blk <- rep(1L, N)
  blk[setdiff(7:12, free[1L, ])] <- 3L
  blk[free[1L, ]] <- 2L
  rw <- module_rewiring(lg, blocks = blk)
  expect_true(is.na(rw$mean_jaccard[rw$block == 2L]))
  na_rows <- which(is.na(rw$mean_jaccard))
  expect_equal(na_rows, seq(nrow(rw) - length(na_rows) + 1L, nrow(rw)))  # NAs sort last
})

test_that("layered top_n keeps the highest residual-variance genes", {
  set.seed(31L)
  mk <- function() {
    e <- matrix(rnorm(20 * 30), 20, 30, dimnames = list(paste0("G", 1:20), NULL))
    e[1:5, ] <- e[1:5, ] * 10
    e
  }
  lg <- build_layered_expression_graph(list(a = mk(), b = mk()), top_n = 5L,
                                       density = 0.2)
  expect_setequal(lg$genes, paste0("G", 1:5))
})

test_that("differential_edges is calibrated under unequal group sizes and detects sign flips", {
  mk_om <- function(N, flip = integer(0)) {
    Om <- matrix(0, N, N)
    for (g in list(1:10, 11:20)) {
      for (k in seq_along(g)) {
        i <- g[k]; j <- g[(k %% 10L) + 1L]
        Om[i, j] <- Om[j, i] <- -0.35
      }
    }
    for (e in flip) Om[e, e + 1L] <- Om[e + 1L, e] <- 0.35
    diag(Om) <- rowSums(abs(Om)) + 0.3
    Om
  }
  sim <- function(Om, n) {
    x <- t(matrix(rnorm(n * nrow(Om)), n) %*% chol(solve(Om)))
    rownames(x) <- paste0("G", seq_len(nrow(Om)))
    x
  }
  p_null <- c()
  for (r in 1:6) {
    set.seed(500L + r)
    lg <- build_layered_expression_graph(
      list(a = sim(mk_om(20L), 25L), b = sim(mk_om(20L), 200L)), density = 0.12
    )
    de <- differential_edges(lg, n_perm = 60L, seed = r)
    p_null <- c(p_null, de$pvalue)
  }
  expect_gt(mean(p_null < 0.05), 0.01)
  expect_lt(mean(p_null < 0.05), 0.12)

  set.seed(77L)
  flips <- c(1L, 3L, 5L)
  lg <- build_layered_expression_graph(
    list(a = sim(mk_om(20L), 80L), b = sim(mk_om(20L, flips), 80L)), density = 0.12
  )
  de <- differential_edges(lg, n_perm = 100L, seed = 1L)
  key <- paste(pmin(de$from, de$to), pmax(de$from, de$to))
  hit <- de$status[match(paste(flips, flips + 1L), key)]
  expect_gte(sum(hit == "sign_flipped", na.rm = TRUE), 2L)
  # gained / lost / rewired calls require significance
  expect_true(all(de$padj[de$status != "conserved"] <= 0.05))
})

test_that("module_rewiring is calibrated across unequal groups and flags rewired modules", {
  mk_om <- function(rewire_b2 = FALSE) {
    N <- 30L
    Om <- matrix(0, N, N)
    for (g in list(1:10, 11:20, 21:30)) {
      for (k in seq_along(g)) for (sh in 1:2) {
        i <- g[k]; j <- g[((k - 1L + sh) %% 10L) + 1L]
        Om[i, j] <- Om[j, i] <- -0.3
      }
    }
    if (rewire_b2) {
      Om[11:20, 11:20] <- 0
      for (k in 1:9) Om[10L + k, 11L + k] <- Om[11L + k, 10L + k] <- 0
      Om[11:20, 11:20][abs(row(diag(10)) - col(diag(10))) == 5L] <- -0.3
    }
    diag(Om) <- rowSums(abs(Om)) + 0.3
    Om
  }
  sim <- function(Om, n) {
    x <- t(matrix(rnorm(n * nrow(Om)), n) %*% chol(solve(Om)))
    rownames(x) <- paste0("G", seq_len(nrow(Om)))
    x
  }
  blk <- rep(1:3, each = 10L)
  p_null <- c()
  for (r in 1:4) {
    set.seed(900L + r)
    lg <- build_layered_expression_graph(list(a = sim(mk_om(), 40L), b = sim(mk_om(), 200L)),
                                         density = 0.08)
    rw <- module_rewiring(lg, blocks = blk, n_perm = 60L, seed = r)
    p_null <- c(p_null, rw$pvalue_rewired)
  }
  expect_lt(mean(p_null < 0.05, na.rm = TRUE), 0.2)

  set.seed(950L)
  lg <- build_layered_expression_graph(list(a = sim(mk_om(), 120L), b = sim(mk_om(TRUE), 120L)),
                                       density = 0.08)
  rw <- module_rewiring(lg, blocks = blk, n_perm = 100L, seed = 1L)
  expect_equal(rw$block[1L], 2L)
  expect_lt(rw$padj_rewired[rw$block == 2L], 0.05)
})
