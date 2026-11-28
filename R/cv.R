# Leakage-free K-fold cross-validation and stability metrics.

.partition_metrics <- function(b1, b2) {
  b1 <- as.integer(b1)
  b2 <- as.integer(b2)
  N <- length(b1)
  if (N == 0L || length(b2) != N) {
    return(list(nmi = NA_real_, ari = NA_real_, vi = NA_real_))
  }
  tab <- table(b1, b2)
  n_tot <- sum(tab)
  rs <- rowSums(tab)
  cs <- colSums(tab)

  p_ij <- tab / n_tot
  p_i <- rs / n_tot
  p_j <- cs / n_tot

  h1 <- -sum(p_i[p_i > 0] * log(p_i[p_i > 0]))
  h2 <- -sum(p_j[p_j > 0] * log(p_j[p_j > 0]))

  nz <- tab > 0
  outer_p <- outer(p_i, p_j)[nz]
  mi <- sum(p_ij[nz] * log(p_ij[nz] / outer_p))
  mi <- max(0, mi)

  if (h1 <= 0 && h2 <= 0) {
    return(list(nmi = 0, ari = 0, vi = 0))
  }
  nmi <- (2 * mi) / (h1 + h2)
  vi <- max(0, h1 + h2 - 2 * mi)

  # Adjusted Rand Index
  comb2 <- function(x) sum(x * (x - 1) / 2)
  sum_ij <- comb2(tab)
  sum_i <- comb2(rs)
  sum_j <- comb2(cs)
  tot_pairs <- n_tot * (n_tot - 1) / 2
  expected <- (sum_i * sum_j) / max(1, tot_pairs)
  max_idx <- 0.5 * (sum_i + sum_j)
  denom <- max_idx - expected
  ari <- if (abs(denom) > 1e-12) (sum_ij - expected) / denom else 1

  list(nmi = nmi, ari = ari, vi = vi)
}

.gene_fold_stability <- function(blocks_list) {
  k <- length(blocks_list)
  N <- length(blocks_list[[1L]])
  if (k < 2L || N == 0L) {
    return(rep(1, N))
  }
  # Precompute peer sets per fold & block for fast Jaccard
  peer_sets <- vector("list", k)
  for (f in seq_len(k)) {
    bf <- blocks_list[[f]]
    by_b <- split(seq_len(N), bf)
    ps <- vector("list", N)
    for (idx in by_b) {
      for (g in idx) {
        ps[[g]] <- idx[idx != g]
      }
    }
    peer_sets[[f]] <- ps
  }

  stab <- numeric(N)
  n_pairs <- k * (k - 1L) / 2
  for (g in seq_len(N)) {
    acc <- 0
    for (a in seq_len(k - 1L)) {
      pa <- peer_sets[[a]][[g]]
      for (b in (a + 1L):k) {
        pb <- peer_sets[[b]][[g]]
        uni <- length(unique(c(pa, pb)))
        if (uni == 0L) {
          acc <- acc + 1
        } else {
          acc <- acc + length(intersect(pa, pb)) / uni
        }
      }
    }
    stab[g] <- acc / n_pairs
  }
  stab
}

.eval_heldout_graph <- function(Z_tr, Z_te, edges, ridge_lambda = 1e-2) {
  N <- nrow(Z_tr)
  M_tr <- ncol(Z_tr)
  nbrs <- vector("list", N)
  if (!is.null(edges) && nrow(edges) > 0L) {
    u <- as.integer(edges$from)
    v <- as.integer(edges$to)
    for (e in seq_along(u)) {
      nbrs[[u[e]]] <- c(nbrs[[u[e]]], v[e])
      nbrs[[v[e]]] <- c(nbrs[[v[e]]], u[e])
    }
  }

  r2_vec <- numeric(N)
  ll_vec <- numeric(N)
  degs <- vapply(nbrs, function(nb) length(unique(nb)), integer(1))

  for (i in seq_len(N)) {
    nb <- unique(nbrs[[i]])
    nb <- nb[nb != i]
    y_tr <- Z_tr[i, ]
    y_te <- Z_te[i, ]
    var_te <- mean((y_te - mean(y_te))^2)
    if (!is.finite(var_te) || var_te <= 1e-12) {
      r2_vec[i] <- 0
      ll_vec[i] <- NA_real_
      next
    }
    if (length(nb) == 0L) {
      mu_tr <- mean(y_tr)
      sig2_tr <- max(mean((y_tr - mu_tr)^2), 1e-6)
      mse_te <- mean((y_te - mu_tr)^2)
      r2_vec[i] <- 1 - mse_te / var_te
      ll_vec[i] <- -0.5 * (log(2 * pi * sig2_tr) + mse_te / sig2_tr)
      next
    }

    X_tr <- t(Z_tr[nb, , drop = FALSE])
    X_te <- t(Z_te[nb, , drop = FALSE])
    XtX <- crossprod(X_tr)
    diag(XtX) <- diag(XtX) + ridge_lambda * M_tr
    beta <- solve(XtX, crossprod(X_tr, y_tr))

    yhat_tr <- as.numeric(X_tr %*% beta)
    yhat_te <- as.numeric(X_te %*% beta)
    sig2_tr <- max(mean((y_tr - yhat_tr)^2), 1e-6)
    mse_te <- mean((y_te - yhat_te)^2)

    r2_vec[i] <- 1 - mse_te / var_te
    ll_vec[i] <- -0.5 * (log(2 * pi * sig2_tr) + mse_te / sig2_tr)
  }

  ll_ok <- ll_vec[is.finite(ll_vec)]
  list(
    mean_r2 = mean(r2_vec),
    median_r2 = stats::median(r2_vec),
    mean_loglik = if (length(ll_ok) > 0L) mean(ll_ok) else NA_real_,
    mean_degree = mean(degs),
    gene_r2 = r2_vec
  )
}

# Count-like input is already reported once by cv_expression_network().
.muffle_count_warning <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("looks like raw counts", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

# Sample strata for fold assignment: the interaction of the categorical
# (factor / character / logical) design variables, or NULL.
.design_strata <- function(design, col_data, M) {
  if (!inherits(design, "formula") || !is.data.frame(col_data)) return(NULL)
  vars <- intersect(all.vars(design), names(col_data))
  cat_vars <- vars[vapply(vars, function(v) {
    x <- col_data[[v]]
    is.factor(x) || is.character(x) || is.logical(x)
  }, logical(1))]
  if (length(cat_vars) == 0L) return(NULL)
  interaction(col_data[cat_vars], drop = TRUE)
}

# Assign samples to k folds, spreading each stratum evenly across folds so
# that every design level appears in every training set when possible.
.stratified_folds <- function(M, k, strata = NULL) {
  folds <- integer(M)
  if (is.null(strata)) {
    folds[sample.int(M)] <- rep(seq_len(k), length.out = M)
    return(folds)
  }
  offset <- 0L
  for (idx in split(seq_len(M), strata)) {
    if (length(idx) == 0L) next
    idx <- idx[sample.int(length(idx))]
    folds[idx] <- ((seq_along(idx) - 1L + offset) %% k) + 1L
    offset <- offset + length(idx)
  }
  folds
}

# Map test values through each gene's training marginal: the training values
# get the usual rank-Gaussian scores, and test values are placed by their
# (mid-)rank among the training values, so test folds are never ranked on
# their own.
.nonparanormal_train_test <- function(E_tr, E_te) {
  n_tr <- ncol(E_tr)
  Z_tr <- matrix(0, nrow(E_tr), n_tr, dimnames = dimnames(E_tr))
  Z_te <- matrix(0, nrow(E_te), ncol(E_te), dimnames = dimnames(E_te))
  for (i in seq_len(nrow(E_tr))) {
    x_tr <- E_tr[i, ]
    z_tr <- stats::qnorm(rank(x_tr, ties.method = "average") / (n_tr + 1))
    srt <- sort(x_tr)
    below <- findInterval(E_te[i, ], srt, left.open = TRUE)
    at_or_below <- findInterval(E_te[i, ], srt)
    r_te <- (below + at_or_below) / 2 + 0.5
    z_te <- stats::qnorm(pmin(pmax(r_te, 0.5), n_tr + 0.5) / (n_tr + 1))
    mu <- mean(z_tr)
    s <- stats::sd(z_tr)
    if (!is.finite(s) || s <= 1e-12) s <- 1
    Z_tr[i, ] <- (z_tr - mu) / s
    Z_te[i, ] <- (z_te - mu) / s
  }
  list(Z_tr = Z_tr, Z_te = Z_te)
}

# Build one CV fold. The network is fitted on the raw training samples with
# the training design (`fit_mat`, `fit_design`), so the projection uses the
# exact training df. Held-out evaluation uses sample-space residuals scaled
# with training statistics only.
.prepare_cv_fold <- function(mat, col_data, design, tr_idx, te_idx, transform) {
  if (is.null(design)) {
    M_tr_raw <- mat[, tr_idx, drop = FALSE]
    M_te_raw <- mat[, te_idx, drop = FALSE]
    if (transform == "zscore") {
      mu <- rowMeans(M_tr_raw)
      M_tr_c <- M_tr_raw - mu
      sd_tr <- sqrt(pmax(rowSums(M_tr_c^2) / max(1L, ncol(M_tr_raw) - 1L), 1e-12))
      Z_tr <- M_tr_c / sd_tr
      Z_te <- (M_te_raw - mu) / sd_tr
    } else if (transform == "nonparanormal") {
      np <- .nonparanormal_train_test(M_tr_raw, M_te_raw)
      Z_tr <- np$Z_tr
      Z_te <- np$Z_te
    } else {
      Z_tr <- M_tr_raw
      Z_te <- M_te_raw
    }
    return(list(fit_mat = M_tr_raw, fit_design = NULL,
                Z_tr_eval = Z_tr, Z_te_eval = Z_te))
  }

  X <- .build_design_matrix(design, col_data, ncol(mat))
  X_tr <- X[tr_idx, , drop = FALSE]
  col_sd <- apply(X_tr, 2L, stats::sd)
  is_int <- apply(X_tr, 2L, function(col) all(abs(col - 1) < 1e-12))
  keep_cols <- is_int | (col_sd > 1e-12)
  if (any(is_int) && sum(is_int) > 1L) {
    first_int <- which(is_int)[1L]
    keep_cols[is_int] <- FALSE
    keep_cols[first_int] <- TRUE
  }
  X_tr_clean <- X_tr[, keep_cols, drop = FALSE]
  X_te_clean <- X[te_idx, keep_cols, drop = FALSE]

  proj_tr <- project_fixed_effects(
    mat[, tr_idx, drop = FALSE], design = X_tr_clean, transform = transform
  )
  E_tr <- mat[, tr_idx, drop = FALSE] - proj_tr$beta %*% t(X_tr_clean)
  E_te <- mat[, te_idx, drop = FALSE] - proj_tr$beta %*% t(X_te_clean)

  if (transform == "zscore") {
    mu_e <- rowMeans(E_tr)
    E_tr_c <- E_tr - mu_e
    sd_e <- sqrt(pmax(rowSums(E_tr_c^2) / max(1L, ncol(E_tr) - 1L), 1e-12))
    Z_tr_eval <- E_tr_c / sd_e
    Z_te_eval <- (E_te - mu_e) / sd_e
  } else if (transform == "nonparanormal") {
    np <- .nonparanormal_train_test(E_tr, E_te)
    Z_tr_eval <- np$Z_tr
    Z_te_eval <- np$Z_te
  } else {
    Z_tr_eval <- E_tr
    Z_te_eval <- E_te
  }

  list(fit_mat = mat[, tr_idx, drop = FALSE], fit_design = X_tr_clean,
       Z_tr_eval = Z_tr_eval, Z_te_eval = Z_te_eval)
}

#' Cross-validate co-expression network prediction and module stability
#'
#' Performs leakage-free K-fold sample cross-validation of
#' [fit_expression_network()], evaluating held-out node-wise ridge \eqn{R^2},
#' held-out Gaussian pseudo-log-likelihood, cross-fold partition stability
#' (NMI, ARI, variation of information), and per-gene co-clustering stability.
#' Supports tuning `density` (for `"pcor_shrink"`) or `xl1` (for `"shrink_cov"`
#' / `"mdl_cov"`).
#'
#' @param expr Numeric `N x M` expression matrix, `SummarizedExperiment`, or
#'   `DGEList`.
#' @param col_data Optional sample metadata `data.frame`.
#' @param design Optional nuisance formula or `M x p` design matrix projected
#'   out inside each training fold without test leakage.
#' @param assay Optional assay name or index for `SummarizedExperiment`.
#' @param method Inference backend (`"auto"`, `"mdl_cov"`, `"shrink_cov"`, or
#'   `"pcor_shrink"`).
#' @param blocks Community block structure (`"auto"`, `"general"`, or
#'   `"modular"`).
#' @param nested Logical; whether `"general"` SBMs are hierarchical.
#' @param k Number of cross-validation folds (default `5L`). When `design` is a
#'   formula, folds are stratified by its categorical variables so every level
#'   appears in every training fold when possible.
#' @param density Optional numeric vector of edge densities to tune when
#'   `method = "pcor_shrink"` (defaults to `c(0.01, 0.02, 0.05)`).
#' @param xl1 Optional numeric vector of L1 penalties to tune when `method` is
#'   `"shrink_cov"` (defaults to `c(0.1, 0.25, 0.5)`) or `"mdl_cov"` (`1.0`).
#' @param transform Row scaling/transformation (`"zscore"`, `"nonparanormal"`,
#'   or `"none"`). Test folds are scaled with training statistics only; with
#'   `"nonparanormal"`, test values are mapped through each gene's training
#'   marginal distribution.
#' @param ridge_lambda Ridge penalty factor for held-out node-wise prediction
#'   (default `1e-2`).
#' @param seed Optional integer seed for reproducible fold assignment.
#' @param nthreads Optional number of OpenMP/C++ threads.
#' @param ... Additional arguments forwarded to [fit_expression_network()].
#' @return An S3 object of class `"gensbm_cv"` containing `summary`,
#'   `fold_results`, `best_params`, `gene_stability`, `folds`, `k`, `method`,
#'   `blocks`, and `param_name`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 45L
#' Om <- diag(1.0, N)
#' for (i in seq(1L, N - 1L, by = 2L)) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
#' rownames(expr) <- paste0("G", seq_len(N))
#' cv <- cv_expression_network(expr, method = "pcor_shrink", k = 3L,
#'                             density = c(0.10, 0.25), seed = 1L)
#' cv
cv_expression_network <- function(expr, col_data = NULL, design = NULL,
                                  assay = NULL,
                                  method = c("auto", "mdl_cov", "shrink_cov", "pcor_shrink"),
                                  blocks = c("auto", "general", "modular"),
                                  nested = TRUE,
                                  k = 5L,
                                  density = NULL,
                                  xl1 = NULL,
                                  transform = c("zscore", "nonparanormal", "none"),
                                  ridge_lambda = 1e-2,
                                  seed = NULL,
                                  nthreads = NULL,
                                  ...) {
  method <- match.arg(method)
  blocks <- match.arg(blocks)
  transform <- match.arg(transform)
  k <- as.integer(k)
  if (is.na(k) || k < 2L) {
    stop("k must be an integer >= 2", call. = FALSE)
  }

  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  .warn_if_count_like(mat, "cv_expression_network")
  N <- nrow(mat)
  M <- ncol(mat)
  genes <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(N))
  rownames(mat) <- genes

  if (M < 2L * k) {
    stop(sprintf("Need at least %d samples for %d-fold CV (got %d)", 2L * k, k, M),
         call. = FALSE)
  }

  if (method == "auto") {
    df_est <- as.integer(floor(((k - 1) / k) * M))
    method <- select_network_method(N, df_est)$method
  }

  if (method == "pcor_shrink") {
    param_name <- "density"
    param_grid <- if (is.null(density)) c(0.01, 0.02, 0.05) else as.numeric(density)
  } else if (method == "shrink_cov") {
    param_name <- "xl1"
    param_grid <- if (is.null(xl1)) c(0.1, 0.25, 0.5) else as.numeric(xl1)
  } else {
    param_name <- "xl1"
    param_grid <- if (is.null(xl1)) 1.0 else as.numeric(xl1)
  }

  if (!is.null(seed)) {
    set.seed(as.integer(seed))
  }
  folds <- .stratified_folds(M, k, .design_strata(design, col_data, M))

  # Precompute leakage-free fold matrices once
  fold_data <- vector("list", k)
  for (f in seq_len(k)) {
    te_idx <- which(folds == f)
    tr_idx <- which(folds != f)
    fold_data[[f]] <- .prepare_cv_fold(mat, col_data, design, tr_idx, te_idx, transform)
  }

  sum_rows <- vector("list", length(param_grid))
  all_fold_rows <- list()
  stab_by_param <- vector("list", length(param_grid))

  for (p_idx in seq_along(param_grid)) {
    pval <- param_grid[p_idx]
    fold_blocks <- vector("list", k)
    f_r2_mean <- numeric(k)
    f_r2_med <- numeric(k)
    f_ll <- numeric(k)
    f_edges <- integer(k)
    f_deg <- numeric(k)
    f_b0 <- integer(k)

    for (f in seq_len(k)) {
      fd <- fold_data[[f]]
      if (method == "pcor_shrink") {
        net <- .muffle_count_warning(fit_expression_network(
          fd$fit_mat, design = fd$fit_design, method = "pcor_shrink",
          blocks = blocks, nested = nested,
          density = pval, transform = transform, fallback = FALSE,
          nthreads = nthreads, ...
        ))
      } else {
        net <- .muffle_count_warning(fit_expression_network(
          fd$fit_mat, design = fd$fit_design, method = method,
          blocks = blocks, nested = nested,
          xl1 = pval, transform = transform, fallback = FALSE,
          nthreads = nthreads, ...
        ))
      }
      ev <- .eval_heldout_graph(
        fd$Z_tr_eval, fd$Z_te_eval, net$edges, ridge_lambda = ridge_lambda
      )
      fold_blocks[[f]] <- net$blocks
      f_r2_mean[f] <- ev$mean_r2
      f_r2_med[f] <- ev$median_r2
      f_ll[f] <- ev$mean_loglik
      f_edges[f] <- nrow(net$edges)
      f_deg[f] <- ev$mean_degree
      f_b0[f] <- length(unique(net$blocks))

      row_f <- data.frame(
        param = pval,
        fold = f,
        mean_r2 = f_r2_mean[f],
        median_r2 = f_r2_med[f],
        mean_loglik = f_ll[f],
        n_edges = f_edges[f],
        mean_degree = f_deg[f],
        B0 = f_b0[f],
        stringsAsFactors = FALSE
      )
      names(row_f)[1L] <- param_name
      all_fold_rows[[length(all_fold_rows) + 1L]] <- row_f
    }

    nmis <- numeric(0)
    aris <- numeric(0)
    vis <- numeric(0)
    for (a in seq_len(k - 1L)) {
      for (b in (a + 1L):k) {
        pm <- .partition_metrics(fold_blocks[[a]], fold_blocks[[b]])
        nmis <- c(nmis, pm$nmi)
        aris <- c(aris, pm$ari)
        vis <- c(vis, pm$vi)
      }
    }
    stab_by_param[[p_idx]] <- stats::setNames(.gene_fold_stability(fold_blocks), genes)

    srow <- data.frame(
      param = pval,
      mean_r2 = mean(f_r2_mean),
      sd_r2 = stats::sd(f_r2_mean),
      median_r2 = mean(f_r2_med),
      mean_loglik = mean(f_ll),
      mean_edges = mean(f_edges),
      mean_B0 = mean(f_b0),
      mean_nmi = mean(nmis),
      mean_ari = mean(aris),
      mean_vi = mean(vis),
      stringsAsFactors = FALSE
    )
    names(srow)[1L] <- param_name
    sum_rows[[p_idx]] <- srow
  }

  sum_df <- do.call(rbind, sum_rows)
  ord <- order(-sum_df$mean_r2, -sum_df$mean_loglik)
  best_idx <- ord[1L]
  sum_df <- sum_df[ord, , drop = FALSE]
  rownames(sum_df) <- NULL

  fold_df <- do.call(rbind, all_fold_rows)
  rownames(fold_df) <- NULL

  best_params <- list(method = method, blocks = blocks)
  best_params[[param_name]] <- sum_df[[param_name]][1L]

  structure(
    list(
      summary = sum_df,
      fold_results = fold_df,
      best_params = best_params,
      gene_stability = stab_by_param[[best_idx]],
      folds = folds,
      k = k,
      method = method,
      blocks = blocks,
      param_name = param_name
    ),
    class = "gensbm_cv"
  )
}

#' @noRd
#' @export
print.gensbm_cv <- function(x, ...) {
  cat(sprintf(
    "<gensbm_cv (%d-fold, method = %s, blocks = %s, best %s = %s)>\n",
    x$k, x$method, x$blocks, x$param_name,
    format(x$best_params[[x$param_name]], digits = 4)
  ))
  out <- x$summary
  for (col in setdiff(names(out), x$param_name)) {
    out[[col]] <- round(out[[col]], 4)
  }
  print(out, row.names = FALSE)
  invisible(x)
}
