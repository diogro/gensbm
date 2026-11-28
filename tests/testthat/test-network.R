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

  set.seed(108)
  N_mdl <- 60L
  M_mdl <- 250L
  Omega_mdl <- diag(1.0, N_mdl)
  for (i in seq(1L, N_mdl - 1L, by = 2L)) {
    Omega_mdl[i, i + 1L] <- Omega_mdl[i + 1L, i] <- -0.75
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

test_that("fit_expression_network aligns edge weights and is invariant to vertex order", {
  set.seed(99)
  N <- 32L
  M <- 140L
  Om <- diag(1.0, N)
  for (b in 0:1) {
    idx <- (b * 16L + 1L):((b + 1L) * 16L)
    A <- matrix(0, 16L, 16L)
    for (i in seq_len(16L)) {
      for (sh in c(1L, 2L, 3L)) {
        j <- ((i - 1L + sh) %% 16L) + 1L
        A[i, j] <- 1
        A[j, i] <- 1
      }
    }
    ut <- which(upper.tri(A) & A != 0)
    best_lm <- Inf
    best_S <- NULL
    for (tr in seq_len(30L)) {
      S <- matrix(0, 16L, 16L)
      S[ut] <- sample(rep(c(1, -1), length.out = length(ut)))
      S <- S + t(S)
      lm <- max(abs(eigen(S, symmetric = TRUE, only.values = TRUE)$values))
      if (lm < best_lm) {
        best_lm <- lm
        best_S <- S
      }
    }
    Om[idx, idx] <- diag(16L) - (0.95 / best_lm) * best_S
  }
  Y <- t(matrix(rnorm(M * N), nrow = M, ncol = N) %*% chol(solve(Om)))
  rownames(Y) <- paste0("G", seq_len(N))

  net1 <- fit_expression_network(
    Y, method = "pcor_shrink", blocks = "modular",
    weight_model = "magnitude", density = 0.20
  )
  # default weight_scale = "excess": exponential on |z| above the threshold
  expect_equal(net1$weight_attr, "excess_z")
  expect_equal(net1$weight_type, "real-exponential")

  cmp1 <- compare_expression_models(
    net1, models = c("pp", "pp_uniform", "null")
  )
  expect_equal(
    cmp1$summary$description_length[match(net1$model_comparison$summary$model, cmp1$summary$model)],
    net1$model_comparison$summary$description_length,
    tolerance = 1e-8
  )

  # Scramble row/vertex order: sorted-index insertion order changes completely
  perm <- c(17:32, 1:16)
  net_perm <- fit_expression_network(
    Y[perm, ], method = "pcor_shrink", blocks = "modular",
    weight_model = "magnitude", density = 0.20
  )
  null1 <- net1$model_comparison$summary$description_length[
    net1$model_comparison$summary$model == "null"
  ]
  null_perm <- net_perm$model_comparison$summary$description_length[
    net_perm$model_comparison$summary$model == "null"
  ]
  expect_equal(null_perm, null1, tolerance = 1e-8)
  expect_equal(net_perm$entropy, net1$entropy, tolerance = 1e-5)
  expect_gt(rgraphtool::partition_overlap(net1$blocks[perm], net_perm$blocks, norm = TRUE), 0.99)

  # Check signed and unweighted weight_model variants + deterministic alignment on signed weights
  net_sig <- fit_expression_network(
    Y, method = "pcor_shrink", blocks = "auto",
    weight_model = "signed", density = 0.20
  )
  expect_equal(net_sig$weight_attr, "z_pcor")
  expect_equal(net_sig$weight_type, "real-normal")
  cmp_sig <- compare_expression_models(net_sig)
  expect_equal(cmp_sig$types, "real-normal")
  expect_equal(
    cmp_sig$summary$description_length[cmp_sig$summary$model == "null"],
    net_sig$model_comparison$summary$description_length[
      net_sig$model_comparison$summary$model == "null"
    ],
    tolerance = 1e-10
  )

  net_unwt <- fit_expression_network(
    Y, method = "pcor_shrink", blocks = "auto",
    weight_model = "unweighted", density = 0.20
  )
  expect_null(net_unwt$weight_attr)
  expect_null(net_unwt$weight_type)
  expect_false(net_unwt$model_comparison$weighted)
})

test_that("network inference is a function of the design residuals only", {
  set.seed(6L)
  N <- 16L
  M <- 48L
  cd <- data.frame(batch = factor(rep(c("a", "b", "c"), each = 16L)))
  Om <- diag(1, N)
  for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.4
  for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.4
  diag(Om) <- rowSums(abs(Om)) + 0.4
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  expr <- expr + outer(rnorm(N, sd = 3), as.numeric(cd$batch))  # strong batch effect
  rownames(expr) <- paste0("G", seq_len(N))
  X <- model.matrix(~ batch, cd)
  E_lm <- t(stats::lm.fit(X, t(expr))$residuals)
  dimnames(E_lm) <- dimnames(expr)

  net_d <- fit_expression_network(expr, design = ~ batch, col_data = cd,
                                  method = "pcor_shrink", blocks = "modular",
                                  density = 0.15)
  net_r <- fit_expression_network(E_lm, method = "pcor_shrink", blocks = "modular",
                                  density = 0.15)
  key <- function(e) sort(paste(pmin(e$from, e$to), pmax(e$from, e$to)))
  expect_equal(key(net_d$edges), key(net_r$edges))
  expect_equal(net_d$df_resid, M - 3L)
  expect_equal(net_r$df_resid, M - 1L)  # no design: one df for the mean

  # eigengenes carry no batch signal by default; "raw" keeps it
  me <- net_d$eigengenes$eigengenes
  r2 <- apply(me, 2L, function(v) summary(stats::lm(v ~ cd$batch))$r.squared)
  expect_true(all(r2 < 1e-10))
  net_raw <- fit_expression_network(expr, design = ~ batch, col_data = cd,
                                    method = "pcor_shrink", blocks = "modular",
                                    density = 0.15, eigengenes = "raw")
  r2_raw <- apply(net_raw$eigengenes$eigengenes, 2L,
                  function(v) summary(stats::lm(v ~ cd$batch))$r.squared)
  expect_gt(max(r2_raw), 0.5)
})

test_that("cores runs the starts in parallel without changing the result", {
  skip_on_os("windows")
  data(example_expression)
  fitit <- function(cores) {
    set.seed(3)
    fit_expression_network(example_expression$expr, col_data = example_expression$col_data,
                           design = ~ batch, method = "pcor_shrink", density = 0.025,
                           nruns = 4L, cores = cores)
  }
  a <- fitit(1L)
  b <- fitit(2L)
  expect_identical(a$blocks, b$blocks)
  expect_equal(a$entropy, b$entropy)
})

test_that("weight_model = 'auto' compares weight models on the same data", {
  data(example_expression)
  set.seed(1L)
  net <- fit_expression_network(example_expression$expr, col_data = example_expression$col_data,
                                design = ~ batch + condition, method = "pcor_shrink",
                                density = 0.025)
  wmc <- net$weight_model_comparison
  expect_setequal(wmc$weight_model, c("signed", "magnitude", "sign", "topology"))
  expect_identical(net$weight_model, wmc$weight_model[1L])
  expect_equal(wmc$delta[1L], 0)
  # the signed normal fits a thresholded graph's bimodal z badly
  expect_false(identical(net$weight_model, "signed"))
  expect_gt(wmc$delta[wmc$weight_model == "signed"], 50)
  expect_gt(block_assortativity(net)$global$assortativity, 0.5)

  # the comparable totals add the codes that make every model encode the signs
  # (and, on the excess scale, the threshold t once)
  z <- rgraphtool::graph_edge_property(net$graph, "z_pcor")
  expect_equal(gensbm:::.weight_model_offset("magnitude", net$graph, TRUE, "distributed"),
               log(length(z) + 1) + lchoose(length(z), sum(z > 0)) + 0.5 * log(length(z)))
  expect_equal(gensbm:::.weight_model_offset("magnitude", net$graph, TRUE, "distributed", "raw"),
               log(length(z) + 1) + lchoose(length(z), sum(z > 0)))
  expect_equal(gensbm:::.weight_model_offset("signed", net$graph, TRUE, "distributed"), 0)
  # (continuous weights are coded as densities, so this code may be negative)
  expect_true(is.finite(gensbm:::.weight_model_offset("topology", net$graph, TRUE, "distributed")))

  # a single named weight model is still available, without the comparison table
  set.seed(1L)
  sg <- fit_expression_network(example_expression$expr, col_data = example_expression$col_data,
                               design = ~ batch + condition, method = "pcor_shrink",
                               density = 0.025, weight_model = "sign", nruns = 2L)
  expect_identical(sg$weight_attr, c("excess_z", "sign_pos"))
  expect_equal(nrow(sg$weight_model_comparison), 1L)
  expect_s3_class(compare_expression_models(sg, models = c("pp", "null"), nruns = 1L),
                  "gensbm_model_comparison")
  expect_s3_class(compare_expression_weights(sg, candidates = "real-normal"),
                  "rgraphtool_weight_model_comparison")
})


test_that("weight scales: excess and rank do not split pure noise; raw is kept", {
  set.seed(5)
  N <- 120L
  X <- matrix(rnorm(N * 61), N, 61, dimnames = list(paste0("G", seq_len(N)), NULL))
  for (sc in c("excess", "rank")) {
    net <- fit_expression_network(X, method = "pcor_shrink", density = 0.03, nruns = 2L,
                                  weight_scale = sc)
    expect_identical(net$weight_scale, sc)
    expect_false(net$is_modular)
  }
  z <- c(-2, -1.5, 0.8, 1.1, 3)
  sc <- gensbm:::.weight_scores(z)
  expect_equal(order(sc$z_score), order(z))
  # |z| ranked within each sign
  expect_equal(sc$abs_z_score[z > 0], qnorm(rank(abs(z[z > 0])) / 4))
  expect_equal(sc$abs_z_score[z < 0], qnorm(rank(abs(z[z < 0])) / 3))
})

test_that("pcor_shrink with no estimable signal returns an edgeless network", {
  # noise with more samples than genes: the estimated shrinkage intensity is 1
  set.seed(1000002)
  X <- matrix(rnorm(300 * 1001), 300, 1001, dimnames = list(paste0("G", 1:300), NULL))
  expect_warning(net <- fit_expression_network(X, method = "pcor_shrink", density = 0.02, nruns = 1L),
                 "shrinkage intensity 1")
  expect_equal(nrow(net$edges), 0L)
  expect_false(net$is_modular)
})

test_that("low-df guard: noise with many genes per df is not called modular", {
  set.seed(31)
  N <- 200L; df <- 10L
  X <- matrix(rnorm(N * (df + 1)), N, df + 1, dimnames = list(paste0("G", seq_len(N)), NULL))
  net <- suppressWarnings(fit_expression_network(X, method = "pcor_shrink", density = 0.03, nruns = 1L))
  expect_false(net$is_modular)
  if (length(unique(net$blocks)) > 1L) {
    # the guard ran and recorded what noise gains
    expect_s3_class(net$null_calibration, "data.frame")
    expect_true(is.finite(attr(net$null_calibration, "threshold")))
  }
  # the guard can be switched off, and is off with enough df per gene
  off <- suppressWarnings(fit_expression_network(X, method = "pcor_shrink", density = 0.03,
                                                 nruns = 1L, null_reps = 0L))
  expect_null(off$null_calibration)
  expect_output(print(off), "nats over one block")
})
