test_that("project_fixed_effects removes fixed effects via exact QR projection and recovers GMRF", {
  set.seed(101)
  N <- 16L
  M <- 300L
  g_true <- rgraphtool::graph_create(N, directed = FALSE)
  edges <- rbind(
    cbind(1:7, 2:8), c(8L, 1L),
    cbind(9:15, 10:16), c(16L, 9L)
  )
  rgraphtool::graph_add_edges(g_true, edges)

  E <- rgraphtool::simulate_normal_dynamics(
    g_true, weights = 0.85, sigma = 0.6, mu = 0,
    n_samples = M, burnin = 200L, thin = 2L, mode = "equilibrium"
  )

  col_data <- data.frame(
    tissue = factor(rep(c("peel", "pericarp"), each = M / 2L)),
    bg = factor(rep(c("MT", "MM"), times = M / 2L))
  )
  X <- model.matrix(~ tissue + bg, data = col_data)
  B_true <- cbind(
    rnorm(N, 8, 1),
    c(rep(5, 8), rep(-5, 8)),
    c(rep(-4, 4), rep(4, 8), rep(-4, 4))
  )
  Y <- B_true %*% t(X) + E
  rownames(Y) <- paste0("Gene", seq_len(N))

  proj <- project_fixed_effects(Y, ~ tissue + bg, col_data = col_data, transform = "zscore")
  expect_s3_class(proj, "gensbm_projection")
  expect_equal(proj$df_resid, M - ncol(X))
  expect_equal(dim(proj$residuals), c(N, M - ncol(X)))
  expect_lt(max(abs(crossprod(proj$Q, X))), 1e-12)
  expect_lt(max(abs(crossprod(proj$Q) - diag(M - ncol(X)))), 1e-12)
  ols_ref <- unname(t(coef(lm(t(Y) ~ X - 1))))
  expect_lt(max(abs(unname(proj$beta) - ols_ref)), 1e-10)
  expect_lt(mean(abs(proj$beta - B_true)), 0.35)

  st <- rgraphtool::pseudo_normal_block_state(
    proj$residuals, fix_mean = FALSE, positive = TRUE, nested = TRUE,
    xdelta = 1e-3, tdelta = c(1e-3, 1e-3)
  )
  rec <- rgraphtool::reconstruct_dynamics(
    st, niter = 25L, sbm = TRUE, xdist = FALSE, tdist = FALSE, xl1 = 1.0, tl1 = 0.1
  )
  ap <- t(combn(N, 2L))
  ek <- function(u, v) paste0(pmin(u, v), ":", pmax(u, v))
  y_true <- as.integer(ek(ap[, 1L], ap[, 2L]) %in% ek(edges[, 1L], edges[, 2L]))
  idx_rec <- match(ek(ap[, 1L], ap[, 2L]), ek(rec$edges$from, rec$edges$to))
  sc <- ifelse(is.na(idx_rec), 0, abs(rec$edges$weight[idx_rec]))
  ev <- rgraphtool::evaluate_edge_prediction(sc, y_true)
  expect_gt(ev$roc_auc, 0.9)

  proj_npn <- project_fixed_effects(Y, ~ tissue + bg, col_data = col_data, transform = "nonparanormal")
  expect_true(all(is.finite(proj_npn$residuals)))
  expect_equal(dim(proj_npn$residuals), c(N, M - ncol(X)))
})

test_that("filter_expression_genes recovers signal genes beyond nuisance effects", {
  set.seed(7)
  M <- 30L
  N <- 40L
  col_data <- data.frame(
    bg = factor(rep(c("MT", "MM"), each = M / 2L)),
    cond = factor(rep(paste0("C", seq_len(5L)), times = M / 5L))
  )
  X_bg <- model.matrix(~ bg, data = col_data)
  X_cond <- model.matrix(~ cond, data = col_data)
  expr <- matrix(rnorm(N * M, sd = 0.2), nrow = N, ncol = M)
  expr <- expr + matrix(rnorm(N, 0, 2), N, 1) %*% t(X_bg[, 2, drop = FALSE])
  sig_beta <- matrix(rnorm(10 * 4, 0, 2.5), nrow = 10, ncol = 4)
  expr[seq_len(10L), ] <- expr[seq_len(10L), ] + sig_beta %*% t(X_cond[, -1, drop = FALSE])
  rownames(expr) <- paste0("G", seq_len(N))

  flt <- filter_expression_genes(
    expr, col_data = col_data,
    nuisance = ~ bg, signal = ~ cond,
    min_var = 0.01, max_padj = 0.01
  )
  expect_true(all(paste0("G", seq_len(10L)) %in% rownames(flt$expr)))
  expect_lt(nrow(flt$expr), 20L)

  flt_top <- filter_expression_genes(expr, col_data = col_data, nuisance = ~ bg, signal = ~ cond, top_n = 5L)
  expect_equal(nrow(flt_top$expr), 5L)
  expect_true(all(rownames(flt_top$expr) %in% paste0("G", seq_len(10L))))
})

test_that("SummarizedExperiment adapter works across preprocessing helpers", {
  skip_if_not_installed("SummarizedExperiment")

  set.seed(12)
  N <- 20L
  M <- 24L
  raw_counts <- matrix(rpois(N * M, lambda = 20), nrow = N, ncol = M)
  vst_mat <- matrix(rnorm(N * M), nrow = N, ncol = M)
  rownames(raw_counts) <- rownames(vst_mat) <- paste0("Gene", seq_len(N))
  colnames(raw_counts) <- colnames(vst_mat) <- paste0("S", seq_len(M))

  cd <- data.frame(
    batch = factor(rep(c("B1", "B2"), each = M / 2L)),
    row.names = colnames(vst_mat)
  )
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = raw_counts, vst = vst_mat),
    colData = cd
  )

  proj <- project_fixed_effects(se, ~ batch)
  expect_s3_class(proj, "gensbm_projection")
  expect_equal(proj$df_resid, M - 2L)

  flt <- filter_expression_genes(se, nuisance = ~ batch, top_n = 8L)
  expect_equal(nrow(flt$expr), 8L)
})

test_that("design variables with missing values stop with a clear message", {
  set.seed(1L)
  expr <- matrix(rnorm(5 * 12), 5, 12, dimnames = list(paste0("G", 1:5), paste0("S", 1:12)))
  cd <- data.frame(batch = rep(c("a", "b"), 6L), age = c(NA, 30:40),
                   row.names = colnames(expr))
  expect_error(project_fixed_effects(expr, ~ batch + age, col_data = cd),
               "missing values in col_data: age")
})

test_that("col_data rows are aligned to sample names", {
  set.seed(2L)
  expr <- matrix(rnorm(6 * 16), 6, 16, dimnames = list(paste0("G", 1:6), paste0("S", 1:16)))
  expr[, 1:8] <- expr[, 1:8] + 3
  cd <- data.frame(batch = rep(c("a", "b"), each = 8L), row.names = colnames(expr))
  cd_rev <- cd[rev(rownames(cd)), , drop = FALSE]
  p1 <- project_fixed_effects(expr, ~ batch, col_data = cd)
  p2 <- project_fixed_effects(expr, ~ batch, col_data = cd_rev)
  expect_equal(p2$raw_residuals, p1$raw_residuals)

  cd_bad <- cd
  rownames(cd_bad) <- paste0("X", 1:16)
  expect_error(project_fixed_effects(expr, ~ batch, col_data = cd_bad), "do not match")
})

test_that("Gaussian entry points warn on count-like input and reject constant genes", {
  set.seed(3L)
  cnt <- matrix(rpois(10 * 30, 200), 10, 30, dimnames = list(paste0("G", 1:10), NULL))
  expect_warning(fit_expression_network(cnt, method = "pcor_shrink", blocks = "modular"),
                 "looks like raw counts")

  expr <- matrix(rnorm(10 * 30), 10, 30, dimnames = list(paste0("G", 1:10), NULL))
  expr[4L, ] <- 2
  expect_error(fit_expression_network(expr, method = "shrink_cov"), "zero variance.*G4")

  flt <- filter_expression_genes(expr)
  expect_false("G4" %in% rownames(flt$expr))
})

test_that("missing named assays are an error, not a silent fallback", {
  skip_if_not_installed("SummarizedExperiment")
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = matrix(rnorm(40), 4, 10))
  )
  expect_error(project_fixed_effects(se, ~ 1, assay = "vts"), "assay 'vts' not found")
  expect_error(aggregate_pseudobulk(se, sample_id = rep(1:2, 5)), "assay 'counts' not found")
})

test_that("pseudobulk uses full library sizes and aligns donors across cell types", {
  set.seed(4L)
  n_cells <- 120L
  cnt <- matrix(rpois(30 * n_cells, 5), 30, n_cells,
                dimnames = list(paste0("G", 1:30), paste0("c", seq_len(n_cells))))
  cnt[1L, ] <- cnt[1L, ] + 200L  # one dominant gene
  donor <- sample(c("D3", "D1", "D2"), n_cells, replace = TRUE)
  ctype <- sample(c("T", "B"), n_cells, replace = TRUE)
  pb <- aggregate_pseudobulk(cnt, sample_id = donor, cell_type = ctype, min_cells = 1L)
  expect_equal(colnames(pb$by_cell_type$T), c("D1", "D2", "D3"))
  expect_equal(colnames(pb$by_cell_type$B), c("D1", "D2", "D3"))

  # log1p_cpm in prepare_expression: library size includes filtered genes
  m <- matrix(c(rep(1000, 4), rep(10, 4), rep(0, 4)), 3, 4, byrow = TRUE,
              dimnames = list(c("hi", "mid", "off"), paste0("S", 1:4)))
  m["mid", ] <- c(10, 12, 8, 11)
  m["hi", ] <- c(1000, 900, 1100, 1050)
  pe <- prepare_expression(m, min_samples = 1L, min_expr = 0, normalize = "log1p_cpm")
  lib <- colSums(m)
  expect_equal(unname(pe$expr["mid", ]), unname(log2(1 + m["mid", ] / lib * 1e6)))
})

test_that("projected residuals do not depend on the orthonormal basis", {
  set.seed(5L)
  M <- 40L
  cd <- data.frame(b = factor(rep(c("x", "y", "z", "w"), each = 10L)))
  X <- model.matrix(~ b, cd)
  expr <- matrix(rnorm(8 * M), 8, M) + matrix(rnorm(8 * 4, sd = 2), 8, 4) %*% t(X)
  for (tr in c("zscore", "nonparanormal", "none")) {
    p <- project_fixed_effects(expr, X, transform = tr)
    # an alternative basis of the same residual space
    Rot <- qr.Q(qr(matrix(rnorm(p$df_resid^2), p$df_resid)))
    Z2 <- if (tr == "nonparanormal") {
      gensbm:::.transform_rows(expr, "nonparanormal") %*% (p$Q %*% Rot)
    } else {
      expr %*% (p$Q %*% Rot)
    }
    if (tr != "none") Z2 <- gensbm:::.scale_rows_known_mean(Z2, p$df_resid)
    expect_equal(tcrossprod(p$residuals), tcrossprod(Z2), ignore_attr = TRUE,
                 tolerance = 1e-10)
  }
  # zscore residual correlations equal exact lm residual correlations
  p <- project_fixed_effects(expr, X, transform = "zscore")
  E_lm <- t(stats::lm.fit(X, t(expr))$residuals)
  expect_equal(cov2cor(tcrossprod(p$residuals)), cor(t(E_lm)),
               ignore_attr = TRUE, tolerance = 1e-10)
})
