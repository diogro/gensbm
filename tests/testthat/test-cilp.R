.simulate_cilp_fixture <- function(seed = 303L) {
  set.seed(seed)
  # 3 blocks x 15 genes = 45 genes, M = 140 samples
  # - Block 1 (1..15): DECOHERENT (strong correlation in control r ~ 0.72 -> broken in treated r ~ 0.15)
  # - Block 2 (16..30): STABLE (strong correlation r ~ 0.68 in both control and treated)
  # - Block 3 (31..45): HYPER-COHERENT (weak in control r ~ 0.10 -> coordinated in treated r ~ 0.70)
  N <- 45L
  M <- 140L
  cond <- factor(rep(c("control", "treated"), each = M / 2L), levels = c("control", "treated"))
  dose <- c(runif(M / 2L, 0, 0.2), runif(M / 2L, 0.8, 1.0))
  batch <- factor(rep(c("B1", "B2"), length.out = M))
  meta <- data.frame(condition = cond, dose = dose, batch = batch, stringsAsFactors = FALSE)

  gen_blk <- function(m_sub, p, rho) {
    f <- rnorm(m_sub)
    eps <- matrix(rnorm(p * m_sub), p, m_sub)
    sqrt(rho) * outer(rep(1, p), f) + sqrt(1 - rho) * eps
  }

  M2 <- M / 2L
  expr <- matrix(0, nrow = N, ncol = M)
  # Block 1: decoherent
  expr[1:15, 1:M2] <- gen_blk(M2, 15L, 0.72)
  expr[1:15, (M2 + 1L):M] <- gen_blk(M2, 15L, 0.10)
  # Block 2: stable
  expr[16:30, 1:M2] <- gen_blk(M2, 15L, 0.68)
  expr[16:30, (M2 + 1L):M] <- gen_blk(M2, 15L, 0.68)
  # Block 3: hypercoherent
  expr[31:45, 1:M2] <- gen_blk(M2, 15L, 0.08)
  expr[31:45, (M2 + 1L):M] <- gen_blk(M2, 15L, 0.70)

  # Also add strong marginal mean + variance differences across conditions to test strata guardrail!
  expr[, (M2 + 1L):M] <- expr[, (M2 + 1L):M] * 1.4 + 2.5
  expr <- expr + outer(rnorm(N, sd = 0.4), as.numeric(batch == "B2"))

  rownames(expr) <- paste0("G", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))

  # Planted edges within each block
  el <- do.call(rbind, lapply(0:2, function(bi) {
    off <- bi * 15L
    cbind(off + 1:14, off + 2:15)
  }))
  g <- rgraphtool::graph_create(N, directed = FALSE)
  rgraphtool::graph_add_edges(g, el, properties = list(weight = rep(0.5, nrow(el))))
  b <- rep(1:3, each = 15L)
  net <- structure(
    list(method = "pcor_shrink", block_structure = "general", model = "sbm_flat",
         n_genes = N, genes = rownames(expr), blocks = b,
         graph = g, edges = data.frame(from = el[, 1L], to = el[, 2L], weight = rep(0.5, nrow(el))),
         state = rgraphtool::block_state(g, blocks = b)),
    class = "gensbm_network"
  )

  list(expr = expr, col_data = meta, network = net)
}

test_that("HC3 sandwich math matches exact full p x p White HC3 covariance", {
  set.seed(11)
  M <- 30L
  X <- cbind(1, x = rnorm(M), z = factor(rep(c("A", "B", "C"), each = 10L)))
  lm_info <- gensbm:::.resolve_contrast_vector(X, n_samples = M, contrast = 2L)
  Y <- matrix(rnorm(5L * M) * seq(0.5, 2.5, length.out = M), nrow = 5L, ncol = M, byrow = TRUE)

  got <- gensbm:::.ols_hc3_contrast(Y, lm_info, robust = TRUE)
  XtX_inv <- solve(crossprod(X))
  h <- diag(X %*% XtX_inv %*% t(X))
  c_v <- lm_info$c_vec

  for (i in seq_len(nrow(Y))) {
    fit_lm <- stats::lm(Y[i, ] ~ X - 1)
    r <- stats::residuals(fit_lm)
    V_hc3 <- XtX_inv %*% crossprod(X, diag((r / (1 - h))^2)) %*% X %*% XtX_inv
    se_ref <- as.numeric(sqrt(t(c_v) %*% V_hc3 %*% c_v))
    expect_equal(got$effect[i], sum(stats::coef(fit_lm) * c_v), tolerance = 1e-12)
    expect_equal(got$se[i], se_ref, tolerance = 1e-10)
  }
})

test_that("CILP detects decoherence and hyper-coherence while ignoring pure mean/var shifts", {
  fx <- .simulate_cilp_fixture()

  # Categorical contrast with strata = "condition"
  fit_blk <- fit_cilp(
    fx$expr, fx$network,
    formula = ~ condition + batch,
    col_data = fx$col_data,
    contrast = c("condition", "treated", "control"),
    strata = "condition",
    scope = "blocks"
  )
  expect_s3_class(fit_blk, "gensbm_cilp")
  r <- fit_blk$results
  st_map <- stats::setNames(r$direction, r$module)
  est_map <- stats::setNames(r$estimate, r$module)

  expect_equal(unname(st_map[["M1"]]), "decoherent")
  expect_equal(unname(st_map[["M2"]]), "stable")
  expect_equal(unname(st_map[["M3"]]), "hypercoherent")
  expect_lt(est_map[["M1"]], -0.25)
  expect_gt(est_map[["M3"]], 0.25)

  # Continuous gradient ('dose') without strata
  fit_dose <- fit_cilp(
    fx$expr, fx$network,
    formula = ~ dose + batch,
    col_data = fx$col_data,
    contrast = "dose",
    scope = "blocks"
  )
  st_d <- stats::setNames(fit_dose$results$direction, fit_dose$results$module)
  expect_equal(unname(st_d[["M1"]]), "decoherent")
  expect_equal(unname(st_d[["M2"]]), "stable")
  expect_equal(unname(st_d[["M3"]]), "hypercoherent")

  # Block pairs + edge + within_blocks + block_decoherence
  fit_bp <- fit_cilp(
    fx$expr, fx$network, ~ condition + batch, fx$col_data,
    strata = "condition", scope = "block_pairs"
  )
  expect_equal(nrow(fit_bp$results), 6L)
  expect_equal(dim(fit_bp$estimate_matrix), c(3L, 3L))

  fit_wb <- fit_cilp(
    fx$expr, fx$network, ~ condition + batch, fx$col_data,
    strata = "condition", scope = "within_blocks"
  )
  expect_true("hier_padj" %in% names(fit_wb$results))

  dec <- block_decoherence(
    fx$expr, fx$network, formula = ~ condition + batch,
    col_data = fx$col_data, strata = "condition"
  )
  expect_s3_class(dec, "gensbm_decoherence")
  d_st <- stats::setNames(dec$modules$decoherence_status, dec$modules$module)
  expect_equal(unname(d_st[["M1"]]), "decoherent")
  expect_equal(unname(d_st[["M2"]]), "stable")
  expect_equal(unname(d_st[["M3"]]), "hypercoherent")

  # Pure mean-shift + variance-shift null guardrail (identical correlation rho = 0.50)
  set.seed(55)
  M <- 100L
  M2 <- 50L
  cond_n <- factor(rep(c("A", "B"), each = M2))
  cd_n <- data.frame(condition = cond_n)
  latent <- rnorm(M)
  is_b <- seq_len(M) > M2
  e_null <- matrix(0, nrow = 20L, ncol = M)
  for (i in 1:20) {
    e_null[i, ] <- ifelse(is_b, 4.0 + i * 0.2, 0) +
      ifelse(is_b, 2.8, 1.0) * (sqrt(0.5) * latent + sqrt(0.5) * rnorm(M))
  }
  rownames(e_null) <- paste0("N", 1:20)
  cilp_null <- fit_cilp(
    e_null, blocks = rep(1:2, each = 10L),
    formula = ~ condition, col_data = cd_n,
    strata = "condition", scope = "blocks"
  )
  expect_true(all(cilp_null$results$padj > 0.05))
})

test_that("CILP works end-to-end on real tcga_brca_example and renders all plots", {
  skip_if_not_installed("ggplot2")
  data(tcga_brca_example)

  net <- fit_expression_network(
    tcga_brca_example$expr,
    col_data = tcga_brca_example$col_data,
    design = ~ sample_type + age + tissue_site,
    method = "pcor_shrink",
    density = 0.03
  )

  dec <- block_decoherence(
    tcga_brca_example$expr, net,
    formula = ~ sample_type + age + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = "sample_typetumor",
    strata = "sample_type"
  )
  fit_bp <- fit_cilp(
    tcga_brca_example$expr, net,
    formula = ~ sample_type + age + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = "sample_typetumor",
    strata = "sample_type",
    scope = "block_pairs"
  )
  fit_age <- fit_cilp(
    tcga_brca_example$expr, net,
    formula = ~ age + sample_type + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = "age",
    strata = "sample_type",
    scope = "blocks"
  )

  expect_s3_class(dec, "gensbm_decoherence")
  expect_match(paste(capture.output(print(dec)), collapse = "\n"), "gensbm_decoherence")
  expect_match(paste(capture.output(print(fit_bp)), collapse = "\n"), "gensbm_cilp")

  p_blk <- plot(dec, type = "blocks")
  p_mat <- plot(fit_bp, type = "matrix")
  p_ed <- plot(dec$cilp_edges, type = "edges")
  p_tr_cat <- plot(dec$cilp_blocks, type = "trajectory")
  p_tr_num <- plot(fit_age, type = "trajectory")
  for (p in list(p_blk, p_mat, p_ed, p_tr_cat, p_tr_num)) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(dec, type = "hierarchy", label_top = 8L, engine = "base"))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(dec, type = "hierarchy", label_top = 8L), "ggplot")
  }
})

test_that("block_decoherence keeps a blocks= override's labels and gene sets", {
  fx <- .simulate_cilp_fixture()
  # Character labels whose sorted order differs from the network's block IDs:
  # network block 1 (decoherent) = "zeta", block 3 (hypercoherent) = "alpha".
  lab <- c("zeta", "mid", "alpha")[fx$network$blocks]
  fit_blk <- fit_cilp(fx$expr, fx$network, ~ condition + batch, fx$col_data,
                      blocks = lab, strata = "condition", scope = "blocks")
  dec <- block_decoherence(fit_blk)
  st <- stats::setNames(dec$modules$decoherence_status, dec$modules$module)
  expect_setequal(names(st), c("zeta", "mid", "alpha"))
  expect_equal(unname(st[["zeta"]]), "decoherent")
  expect_equal(unname(st[["alpha"]]), "hypercoherent")
  expect_equal(dec$modules$size, rep(15L, 3L))
})

test_that("CILP labels weakening of negative correlations as decoherent", {
  set.seed(41L)
  M <- 160L
  cond <- factor(rep(c("ctrl", "trt"), each = M / 2L))
  gen_pair <- function(n, r) {
    z1 <- rnorm(n)
    cbind(z1, r * z1 + sqrt(1 - r^2) * rnorm(n))
  }
  a <- rbind(gen_pair(M / 2L, -0.7), gen_pair(M / 2L, -0.05))  # weakens
  expr <- rbind(t(a), matrix(rnorm(4 * M), 4, M))
  rownames(expr) <- paste0("G", 1:6)
  colnames(expr) <- paste0("S", seq_len(M))
  g <- rgraphtool::graph_create(6L, directed = FALSE)
  rgraphtool::graph_add_edges(g, cbind(1L, 2L), properties = list(weight = -0.5))
  net <- structure(
    list(genes = rownames(expr), n_genes = 6L, blocks = c(1L, 1L, 2L, 2L, 2L, 2L), graph = g,
         edges = data.frame(from = 1L, to = 2L, weight = -0.5),
         state = rgraphtool::block_state(g, blocks = c(1L, 1L, 2L, 2L, 2L, 2L))),
    class = "gensbm_network"
  )
  fit <- fit_cilp(expr, net, ~ cond, data.frame(cond = cond), scope = "edges",
                  strata = data.frame(cond = cond)$cond)
  r <- fit$results[fit$results$from == 1L & fit$results$to == 2L, ]
  expect_gt(r$estimate, 0)          # products move up towards zero
  expect_lt(r$coherence_shift, 0)   # ...which is a loss of coordination
  expect_equal(r$direction, "decoherent")
})

test_that("CILP rejects strata too small to standardize", {
  fx <- .simulate_cilp_fixture()
  st <- as.character(fx$col_data$condition)
  st[1:2] <- "tiny"
  expect_error(
    fit_cilp(fx$expr, fx$network, ~ condition + batch, fx$col_data,
             strata = st, scope = "blocks"),
    "tiny \\(n = 2\\)"
  )
})

test_that("chunked CILP pair fits equal the materialized fit", {
  fx <- .simulate_cilp_fixture()
  lm_info <- gensbm:::.resolve_contrast_vector(~ condition + batch, fx$col_data,
                                               ncol(fx$expr), contrast = NULL)
  cp <- cilp_products(fx$expr, fx$network, scope = "edges", sign_align = TRUE,
                      col_data = fx$col_data)
  ref <- gensbm:::.ols_hc3_contrast(cp$products, lm_info, robust = TRUE)
  lazy <- gensbm:::.cilp_products_impl(fx$expr, fx$network, scope = "edges",
                                       sign_align = TRUE, col_data = fx$col_data,
                                       materialize = FALSE)
  expect_null(lazy$products)
  got <- gensbm:::.cilp_fit_pairs_chunked(lazy$Z, lazy$pairs, lm_info, robust = TRUE,
                                          chunk_cells = 7 * ncol(fx$expr))
  expect_equal(got$effect, ref$effect)
  expect_equal(got$se, ref$se)
  expect_equal(got$mean_product, unname(rowMeans(cp$products)))
})

test_that("cluster-robust CR2 standard errors match the full-matrix formula", {
  set.seed(5)
  M <- 40
  cd <- data.frame(donor = rep(1:20, each = 2), age = rep(rnorm(20), each = 2),
                   trt = rep(0:1, 20))
  Y <- rbind(rnorm(M) + rep(rnorm(20), each = 2), rnorm(M))
  li <- .resolve_contrast_vector(~ age + trt, col_data = cd, n_samples = M, contrast = "age")
  li$cr2 <- .cilp_cr2_weights(li, cd$donor)
  fit <- .ols_hc3_contrast(Y, li)

  X <- model.matrix(~ age + trt, cd)
  XtXi <- solve(crossprod(X))
  H <- X %*% XtXi %*% t(X)
  for (k in 1:2) {
    r <- lm.fit(X, Y[k, ])$residuals
    meat <- matrix(0, 3, 3)
    for (g in unique(cd$donor)) {
      i <- which(cd$donor == g)
      e <- eigen(diag(length(i)) - H[i, i], symmetric = TRUE)
      A <- e$vectors %*% diag(1 / sqrt(e$values), length(i)) %*% t(e$vectors)
      u <- t(X[i, , drop = FALSE]) %*% A %*% r[i]
      meat <- meat + u %*% t(u)
    }
    V <- XtXi %*% meat %*% XtXi
    expect_equal(fit$se[k], sqrt(V[2, 2]), tolerance = 1e-10)
  }
  # unbiased under working independence, and Satterthwaite df below G - 1
  Wm <- li$cr2$indicator * li$cr2$w
  P <- Wm - li$Q_r %*% crossprod(li$Q_r, Wm)
  expect_equal(sum(P^2), sum(li$u_c^2), tolerance = 1e-10)
  expect_gt(li$cr2$df, 1)
  expect_lt(li$cr2$df, 19)
  expect_error(.cilp_cr2_weights(li, rep(1:2, 20)), "at least 3")
})

test_that("fit_cilp(cluster = ) reports cluster-robust tests", {
  set.seed(8)
  expr <- matrix(rnorm(12 * 24), 12, 24, dimnames = list(paste0("G", 1:12), paste0("S", 1:24)))
  cd <- data.frame(donor = rep(1:8, each = 3), age = rep(rnorm(8), each = 3),
                   row.names = colnames(expr))
  blocks <- rep(1:3, each = 4)
  a <- fit_cilp(expr, blocks = blocks, formula = ~ age, col_data = cd, contrast = "age",
                scope = "blocks", pair_source = "all")
  b <- fit_cilp(expr, blocks = blocks, formula = ~ age, col_data = cd, contrast = "age",
                scope = "blocks", pair_source = "all", cluster = "donor")
  expect_equal(b$results$estimate[order(b$results$block)],
               a$results$estimate[order(a$results$block)])
  expect_identical(b$cluster, "donor")
  expect_equal(b$n_clusters, 8L)
  expect_lt(b$df_test, 7)
  expect_output(print(b), "CR2 by donor \\(8 clusters\\)")
  expect_error(fit_cilp(expr, blocks = blocks, formula = ~ age, col_data = cd,
                        contrast = "age", scope = "blocks", cluster = 1:3), "cluster must be")
})
