# Network- and block-informed differential expression (Milestone 7).

.align_expr_network <- function(expr, network, col_data = NULL, assay = NULL) {
  is_fm <- inherits(network, "gensbm_functional_modules")
  if (!is_fm) .assert_gensbm_network_obj(network)
  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  cd <- inp$col_data
  caller <- sys.call(-1L)
  .warn_if_count_like(
    mat, if (is.null(caller)) "gensbm" else deparse(caller[[1L]])[1L]
  )
  genes <- if (is_fm) network$genes$gene else network$genes

  if (!is.null(rownames(mat)) && all(genes %in% rownames(mat))) {
    mat <- mat[genes, , drop = FALSE]
  } else if (nrow(mat) == length(genes)) {
    rownames(mat) <- genes
  } else {
    stop(sprintf(
      "expr rows (%d) could not be matched to network$genes (%d)",
      nrow(mat), length(genes)
    ), call. = FALSE)
  }
  list(expr = mat, col_data = cd, genes = genes)
}

# Contrast estimate of every gene given its neighbours' expression: OLS of the
# gene on the design columns plus the neighbours. A gene without neighbours is
# regressed on the design alone, which is its marginal test.
.direct_effects_given_neighbours <- function(mat, X, c_vec, rank_x, nbr_list, nbr_wt,
                                             max_neighbors = NULL) {
  N <- nrow(mat)
  M <- ncol(mat)
  p <- ncol(X)
  df_x <- M - rank_x
  if (df_x < 2L) stop("Need at least 2 residual degrees of freedom", call. = FALSE)
  if (is.null(max_neighbors)) max_neighbors <- max(1L, floor(df_x / 3L))
  effect <- se <- df <- numeric(N)
  n_used <- integer(N)
  qr_x <- qr(X)

  for (i in seq_len(N)) {
    nb <- nbr_list[[i]]
    used <- integer(0)
    if (length(nb) > 0L) {
      nw <- nbr_wt[[i]]
      dedup <- !duplicated(nb)
      nb <- nb[dedup]
      nw <- nw[dedup]
      k_use <- min(length(nb), max_neighbors, df_x - 2L)
      if (k_use >= 1L) used <- nb[order(nw, decreasing = TRUE)[seq_len(k_use)]]
    }
    qr_aug <- qr_x
    if (length(used) > 0L) {
      qr_aug <- qr(cbind(X, t(mat[used, , drop = FALSE])))
      if (qr_aug$rank < rank_x + length(used)) {
        # Collinear neighbours: keep the ones QR retains (it moves dependent
        # columns to the end) and refit, so the contrast SE includes the
        # variance inflation from the kept neighbours.
        kept_cols <- qr_aug$pivot[seq_len(qr_aug$rank)]
        used <- used[sort(kept_cols[kept_cols > p]) - p]
        qr_aug <- if (length(used) > 0L) qr(cbind(X, t(mat[used, , drop = FALSE]))) else qr_x
      }
      if (M - qr_aug$rank < 2L || qr_aug$rank != rank_x + length(used)) {
        used <- integer(0)  # could not condition; keep the marginal test
        qr_aug <- qr_x
      }
    }
    r_aug <- qr_aug$rank
    y_i <- mat[i, ]
    coef_i <- qr.coef(qr_aug, y_i)
    coef_i[is.na(coef_i)] <- 0
    piv_i <- qr_aug$pivot[seq_len(r_aug)]
    c_aug <- c(c_vec, rep(0, length(used)))
    R_aug <- qr.R(qr_aug)[seq_len(r_aug), seq_len(r_aug), drop = FALSE]
    zc_i <- backsolve(t(R_aug), c_aug[piv_i], upper.tri = FALSE)
    df[i] <- M - r_aug
    effect[i] <- sum(coef_i[seq_len(p)] * c_vec)
    se[i] <- sqrt(pmax(sum(qr.resid(qr_aug, y_i)^2) / df[i] * sum(zc_i^2), 0))
    n_used[i] <- length(used)
  }
  list(effect = effect, se = se, df = df, n_used = n_used)
}

# Random folds of the samples in which the design keeps its rank both in each
# fold and in its complement.
.cross_fit_folds <- function(X, rank_x, n_folds, seed = NULL) {
  M <- nrow(X)
  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }
  for (try in seq_len(50L)) {
    fold_id <- sample(rep_len(seq_len(n_folds), M))
    ok <- all(vapply(seq_len(n_folds), function(k) {
      in_k <- fold_id == k
      qr(X[in_k, , drop = FALSE])$rank == rank_x && sum(in_k) - rank_x >= 3L &&
        qr(X[!in_k, , drop = FALSE])$rank == rank_x && sum(!in_k) - rank_x >= 3L
    }, logical(1)))
    if (ok) return(fold_id)
  }
  stop("cross_fit: could not split the samples into ", n_folds, " folds that each ",
       "keep the design estimable; use fewer folds, a simpler design, or ",
       "cross_fit = FALSE with a network fitted on other samples", call. = FALSE)
}

# With functional modules as the blocks, a gene in no reported module has a
# placeholder label of its own. Report it as unassigned (NA), not as a block.
.mark_unassigned_blocks <- function(df, network, level) {
  if (!inherits(network, "gensbm_functional_modules")) return(df)
  keep <- df$block %in% .functional_reported_blocks(network, level)
  if ("gene" %in% names(df)) {
    df$block[!keep] <- NA_integer_
    df$module[!keep] <- NA_character_
    return(df)
  }
  df <- df[keep, , drop = FALSE]
  rownames(df) <- NULL
  df
}

.resolve_contrast_vector <- function(design, col_data = NULL, n_samples, contrast = NULL) {
  is_formula <- inherits(design, "formula")
  X <- .build_design_matrix(design, col_data, n_samples)
  p <- ncol(X)
  qr_x <- qr(X)
  r <- qr_x$rank
  if (r >= n_samples) {
    stop(sprintf("Design rank (%d) must be strictly less than n_samples (%d)", r, n_samples),
         call. = FALSE)
  }

  X_nms <- colnames(X)
  if (is.null(X_nms)) {
    X_nms <- paste0("V", seq_len(p))
    colnames(X) <- X_nms
  }

  c_vec <- numeric(p)
  c_name <- NULL

  if (is.null(contrast)) {
    idx <- if (p >= 2L && X_nms[1L] == "(Intercept)") 2L else 1L
    c_vec[idx] <- 1
    c_name <- X_nms[idx]
  } else if (is.character(contrast) && length(contrast) == 1L) {
    if (contrast %in% X_nms) {
      c_vec[match(contrast, X_nms)] <- 1
      c_name <- contrast
    } else if (is_formula && !is.null(col_data) &&
               contrast %in% names(col_data) &&
               contrast %in% all.vars(design)) {
      # Map a variable name to its main-effect design columns through the
      # model.matrix `assign` attribute, never by column-name prefix (a prefix
      # match lets e.g. "sample" capture "sample_typetumor").
      term_lab <- attr(stats::terms(design), "term.labels")
      hits <- which(attr(X, "assign") == match(contrast, term_lab))
      if (length(hits) == 1L) {
        c_vec[hits] <- 1
        c_name <- X_nms[hits]
      } else {
        stop(sprintf(
          "Contrast '%s' maps to %d design columns; supply explicit contrast c(var, num, den) or column name",
          contrast, length(hits)
        ), call. = FALSE)
      }
    } else if (!is.null(col_data) && contrast %in% names(col_data)) {
      stop(sprintf(
        "Contrast '%s' is a col_data column but not a variable in the design; design columns are: %s",
        contrast, paste(X_nms, collapse = ", ")
      ), call. = FALSE)
    } else {
      stop(sprintf("Contrast column '%s' not found in design matrix", contrast),
           call. = FALSE)
    }
  } else if (is.character(contrast) && length(contrast) == 3L) {
    var <- contrast[1L]
    num <- contrast[2L]
    den <- contrast[3L]
    if (is.null(col_data) || !(var %in% names(col_data))) {
      stop(sprintf("Contrast variable '%s' not found in col_data", var), call. = FALSE)
    }
    fac_col <- factor(col_data[[var]])
    lvls <- levels(fac_col)
    if (!(num %in% lvls) || !(den %in% lvls)) {
      stop(sprintf("Levels '%s' and '%s' must both be present in col_data$%s", num, den, var),
           call. = FALSE)
    }
    if (is_formula) {
      # Average contrast over the observed samples: set `var` to `num`, then to
      # `den`, for every sample and difference the design matrices. This keeps
      # other covariates at their observed values (interactions are averaged,
      # not evaluated at one sample) and keeps factor levels and data-dependent
      # bases (scale(), poly()) intact.
      cd_num <- col_data
      cd_den <- col_data
      cd_num[[var]] <- factor(rep(num, nrow(col_data)), levels = lvls)
      cd_den[[var]] <- factor(rep(den, nrow(col_data)), levels = lvls)
      X_num <- .build_design_matrix(design, cd_num, n_samples)
      X_den <- .build_design_matrix(design, cd_den, n_samples)
      if (!identical(colnames(X_num), X_nms) || !identical(colnames(X_den), X_nms)) {
        stop(sprintf("Could not resolve contrast (%s: %s vs %s): design columns changed",
                     var, num, den), call. = FALSE)
      }
      c_vec <- as.numeric(colMeans(X_num - X_den))
    } else {
      cn_num <- paste0(var, num)
      cn_den <- paste0(var, den)
      if (cn_num %in% X_nms) c_vec[match(cn_num, X_nms)] <- 1
      if (cn_den %in% X_nms) c_vec[match(cn_den, X_nms)] <- -1
      if (all(c_vec == 0)) {
        stop(sprintf("Could not resolve contrast (%s: %s vs %s) on numeric design",
                     var, num, den), call. = FALSE)
      }
    }
    c_name <- sprintf("%s_%s_vs_%s", var, num, den)
  } else if (is.numeric(contrast) && length(contrast) == 1L) {
    idx <- as.integer(contrast)
    if (is.na(idx) || idx < 1L || idx > p) {
      stop(sprintf("Numeric contrast index must be between 1 and %d", p), call. = FALSE)
    }
    c_vec[idx] <- 1
    c_name <- X_nms[idx]
  } else if (is.numeric(contrast) && length(contrast) == p) {
    if (any(!is.finite(contrast)) || all(contrast == 0)) {
      stop("Contrast vector must be finite and non-zero", call. = FALSE)
    }
    c_vec <- as.numeric(contrast)
    c_name <- "custom_contrast"
  } else {
    stop("Invalid contrast specification", call. = FALSE)
  }

  piv <- qr_x$pivot[seq_len(r)]
  if (r < p && any(abs(c_vec[-piv]) > 1e-10)) {
    stop(sprintf("Contrast '%s' is not estimable under collinear design columns", c_name),
         call. = FALSE)
  }

  Q_full <- qr.Q(qr_x, complete = TRUE)
  Q_r <- Q_full[, seq_len(r), drop = FALSE]
  Q_resid <- Q_full[, (r + 1L):n_samples, drop = FALSE]
  R_sub <- qr.R(qr_x)[seq_len(r), seq_len(r), drop = FALSE]
  z_c <- as.numeric(backsolve(t(R_sub), c_vec[piv], upper.tri = FALSE))
  v_c <- sum(z_c^2)
  if (!is.finite(v_c) || v_c <= 0) {
    stop(sprintf("Contrast '%s' has zero variance multiplier (unidentifiable)", c_name),
         call. = FALSE)
  }
  w_c <- as.numeric(Q_r %*% (z_c / sqrt(v_c)))
  u_c <- as.numeric(Q_r %*% z_c)
  df_resid <- n_samples - r

  list(
    X = X,
    qr_x = qr_x,
    rank = r,
    piv = piv,
    Q_r = Q_r,
    Q_resid = Q_resid,
    R_sub = R_sub,
    c_vec = c_vec,
    z_c = z_c,
    v_c = v_c,
    w_c = w_c,
    u_c = u_c,
    df_resid = as.integer(df_resid),
    name = c_name
  )
}

.ols_contrast_all <- function(mat, lm_info) {
  beta <- t(qr.coef(lm_info$qr_x, t(mat)))
  if (!is.matrix(beta)) {
    beta <- matrix(beta, nrow = nrow(mat), ncol = ncol(lm_info$X))
  }
  beta[is.na(beta)] <- 0
  effect <- as.numeric(beta %*% lm_info$c_vec)
  Z_resid <- mat %*% lm_info$Q_resid
  resid_var <- rowSums(Z_resid^2) / lm_info$df_resid
  se <- sqrt(pmax(resid_var * lm_info$v_c, 0))
  t_stat <- ifelse(se > 1e-12, effect / se, 0)
  pvalue <- 2 * stats::pt(-abs(t_stat), df = lm_info$df_resid)
  list(
    effect = effect,
    resid_var = resid_var,
    se = se,
    t_stat = t_stat,
    pvalue = pvalue
  )
}

.eb_moderate_variance <- function(s2, df, blocks = NULL) {
  n_g <- length(s2)
  eps <- max(1e-10, stats::median(s2[s2 > 0], na.rm = TRUE) * 1e-6)
  s2_c <- pmax(s2, eps)
  z_g <- log(s2_c) - (digamma(df / 2) - log(df / 2))
  e_z <- mean(z_g)
  var_z <- stats::var(z_g)
  excess <- if (is.finite(var_z)) var_z - trigamma(df / 2) else 0

  if (!is.finite(excess) || excess <= 1e-8) {
    d0 <- 1e4
  } else {
    f_obj <- function(d0_val) trigamma(d0_val / 2) - excess
    lo <- f_obj(0.25)
    hi <- f_obj(1e4)
    if (is.finite(lo) && is.finite(hi) && lo * hi <= 0) {
      d0 <- stats::uniroot(f_obj, interval = c(0.25, 1e4))$root
    } else if (lo < 0) {
      d0 <- 0.25
    } else {
      d0 <- 1e4
    }
  }
  s0_global <- exp(e_z + (digamma(d0 / 2) - log(d0 / 2)))
  s0_gene <- rep(s0_global, n_g)

  if (!is.null(blocks)) {
    u_blk <- sort(unique(blocks))
    for (b in u_blk) {
      idx <- which(blocks == b)
      if (length(idx) >= 5L) {
        zb <- mean(z_g[idx])
        s0_b <- exp(zb + (digamma(d0 / 2) - log(d0 / 2)))
        w_shrink <- length(idx) / (length(idx) + 5)
        s0_gene[idx] <- exp(w_shrink * log(s0_b) + (1 - w_shrink) * log(s0_global))
      }
    }
  }

  s2_post <- (d0 * s0_gene + df * s2_c) / (d0 + df)
  df_post <- d0 + df
  list(
    s2_post = s2_post,
    s0_sq = s0_global,
    s0_gene = s0_gene,
    d0 = d0,
    df_post = df_post
  )
}

#' Separate direct changes from changes that arrive through the network
#'
#' Tests each gene's differential expression again after conditioning on its
#' neighbours in `network`. A gene that still differs is changed directly (a
#' driver). A gene that no longer differs follows its neighbours (propagated).
#' A gene that differs only after conditioning had a direct change hidden by an
#' opposite change arriving through its neighbours (masked).
#'
#' @param expr Numeric `N x M` expression matrix, `SummarizedExperiment`, or
#'   `DGEList` matching `network$genes`.
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#'   [differential_expression()] (methods `"block_eb"` and `"marginal"`) and
#'   [block_differential_expression()] also take a
#'   `"gensbm_functional_modules"` fit ([fit_functional_modules()]): its
#'   reported modules are the blocks (`level = 1L` for programs), and genes in
#'   no reported module are each left alone. [direct_vs_propagated_de()]
#'   needs a network, because it conditions on network neighbours.
#' @param design Model formula (evaluated against `col_data`) or `M x p` design
#'   matrix containing the target condition/predictor and covariates.
#' @param col_data Sample metadata `data.frame` when `design` is a formula.
#' @param contrast Contrast specification: `NULL` (default: first non-intercept
#'   term), column name in the design matrix, length-3 vector
#'   `c(variable, numerator, denominator)`, column index, or numeric vector.
#' @param level Hierarchy level (`0L` = finest) for module attribution.
#' @param assay Optional assay name or index for `SummarizedExperiment` inputs.
#' @param max_neighbors Maximum number of network neighbours conditioned on per gene
#'   (defaults to `max(1L, floor(df_resid / 3L))`, prioritized by `|weight|`).
#' @param ridge Ignored (kept for backward compatibility). Collinear
#'   neighbours are now dropped and the direct effect refitted exactly, so its
#'   standard error accounts for the remaining neighbours.
#' @param padj_threshold Cutoff on the adjusted p-value used to classify genes
#'   into `"driver"`, `"propagated"`, `"masked"`, `"unchanged"`, or
#'   `"unconditioned"` (significant marginally, but no neighbours to condition
#'   on) (default `0.05`).
#' @param padj_method Multiple-testing adjustment passed to [stats::p.adjust()]
#'   (default `"BH"`).
#' @param cross_fit If `TRUE` (default), the conditioning neighbours of each
#'   fold of samples are re-selected on the other samples: the strongest
#'   shrinkage partial correlations of the `design` residuals, `edge_factor`
#'   times as many as `network` has edges. `direct_effect` is the
#'   inverse-variance mean of the fold estimates, and the test combines the
#'   fold t statistics by Stouffer's z (reported as `direct_t`). Use `FALSE` only when the edges of `network` were not selected
#'   on `expr` (a network fitted on other samples, or a known network); the
#'   test then conditions on those edges directly. See Details.
#' @param folds Number of folds for `cross_fit` (default `2L`). More folds
#'   were worse calibrated in simulation.
#' @param edge_factor Edges re-selected per fold, as a multiple of the
#'   network's edge count (default `2`, at least `1`). A network selected on
#'   part of the samples misses true links; extra edges recover some of them
#'   at a cost in residual degrees of freedom.
#' @param seed Integer seed for the folds (default `17L`), so that the same
#'   call gives the same classes. The random state of the session is left as
#'   it was. `NULL` uses the current random state.
#' @details
#' An edge chosen for its large partial correlation in the tested samples has
#' an inflated regression coefficient. The direct effect subtracts that
#' coefficient times the neighbour's mean change, so a gene with no direct
#' effect and a strongly changed neighbour was called a driver or masked far
#' too often (p < 0.05 for about 20% of such genes in simulation). With
#' cross-fitting the rate is about 6%.
#'
#' Cross-fitting does not help with links the selection misses. A change that
#' arrives through a missed link is read as direct, and a network selected on
#' part of the samples misses more links. `edge_factor = 2` reduces this: in
#' simulation, genes with no direct effect in a group where other genes
#' change reached p < 0.05 at 6-7%, against 9-12% with `edge_factor = 1`,
#' for up to 8 points of power. Read `"driver"` as "not explained by the
#' neighbours found".
#' @return An object of class `c("gensbm_direct_de", "gensbm_de")` containing
#'   `genes` (gene-level marginal, direct, and propagated statistics),
#'   `block_summary` (counts by block), `contrast`, `df_resid`,
#'   `padj_threshold`, `network`, and `level`.
#' @export
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' dde <- direct_vs_propagated_de(
#'   tcga_brca_example$expr, net,
#'   design = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor"
#' )
#' dde
direct_vs_propagated_de <- function(expr,
                                    network,
                                    design,
                                    col_data = NULL,
                                    contrast = NULL,
                                    level = 0L,
                                    assay = NULL,
                                    max_neighbors = NULL,
                                    ridge = 1e-4,
                                    padj_threshold = 0.05,
                                    padj_method = "BH",
                                    cross_fit = TRUE,
                                    folds = 2L,
                                    edge_factor = 2,
                                    seed = 17L) {
  if (inherits(network, "gensbm_functional_modules")) {
    stop("direct_vs_propagated_de() conditions on network neighbours, and ",
         "functional modules have no edges; pass a gensbm_network", call. = FALSE)
  }
  al <- .align_expr_network(expr, network, col_data = col_data, assay = assay)
  mat <- al$expr
  cd <- al$col_data
  genes <- al$genes
  N <- nrow(mat)
  M <- ncol(mat)

  b_vec <- .resolve_block_vector(network, level = level)
  lm_info <- .resolve_contrast_vector(design, col_data = cd, n_samples = M, contrast = contrast)
  marg <- .ols_contrast_all(mat, lm_info)
  marg_padj <- stats::p.adjust(marg$pvalue, method = padj_method)

  if (lm_info$df_resid < 2L) {
    stop("Need at least 2 residual degrees of freedom", call. = FALSE)
  }
  if (!is.null(max_neighbors)) max_neighbors <- max(1L, as.integer(max_neighbors))

  ed <- .network_edges_summary(network)
  X <- lm_info$X
  c_vec <- lm_info$c_vec

  if (!isTRUE(cross_fit) || nrow(ed) == 0L) {
    # Condition on the network's own edges. Calibrated only when those edges
    # were not selected on these samples.
    nl <- if (nrow(ed) > 0L) {
      .neighbor_lists(as.integer(ed$from), as.integer(ed$to), N, w = abs(ed$weight))
    } else {
      list(nbrs = vector("list", N), weights = vector("list", N))
    }
    fit <- .direct_effects_given_neighbours(mat, X, c_vec, lm_info$rank, nl$nbrs, nl$weights,
                                            max_neighbors)
    direct_eff <- fit$effect
    direct_se <- fit$se
    direct_df <- fit$df
    n_nbrs_used <- fit$n_used
    n_folds <- 1L
  } else {
    # Cross-fitting: an edge selected for a large partial correlation in the
    # tested samples has an inflated regression coefficient, and the direct
    # effect subtracts that coefficient times the neighbour's mean shift. So
    # each fold is tested with edges re-selected on the other samples.
    n_folds <- as.integer(folds)
    if (is.na(n_folds) || n_folds < 2L) stop("folds must be at least 2", call. = FALSE)
    if (!is.numeric(edge_factor) || length(edge_factor) != 1L || !is.finite(edge_factor) ||
        edge_factor < 1) {
      stop("edge_factor must be a number of at least 1", call. = FALSE)
    }
    fold_id <- .cross_fit_folds(X, lm_info$rank, n_folds, seed)
    # A network selected on part of the samples misses true links, and a
    # change arriving through a missed link is read as direct. Extra edges
    # selected on other samples cost degrees of freedom but add no bias.
    n_edges <- min(N * (N - 1) / 2, ceiling(edge_factor * nrow(ed)))
    z_sum <- numeric(N)
    w_sum <- numeric(N)
    wx_sum <- numeric(N)
    direct_df <- numeric(N)
    n_nbrs_used <- integer(N)
    for (k in seq_len(n_folds)) {
      test <- which(fold_id == k)
      train <- which(fold_id != k)
      R_train <- .residualize(mat[, train, drop = FALSE], design = X[train, , drop = FALSE])$R
      top <- rgraphtool::shrink_pcor(R_train, top_k = n_edges)$top
      top <- top[abs(top$pcor) > 1e-12, , drop = FALSE]
      nl <- if (nrow(top) > 0L) {
        .neighbor_lists(as.integer(top$from), as.integer(top$to), N, w = abs(top$pcor))
      } else {
        list(nbrs = vector("list", N), weights = vector("list", N))
      }
      fit <- .direct_effects_given_neighbours(
        mat[, test, drop = FALSE], X[test, , drop = FALSE], c_vec, lm_info$rank,
        nl$nbrs, nl$weights, max_neighbors
      )
      w_k <- 1 / pmax(fit$se^2, 1e-300)
      w_sum <- w_sum + w_k
      wx_sum <- wx_sum + w_k * fit$effect
      direct_df <- direct_df + fit$df
      # each fold's t statistic as a normal score, on the log scale so that
      # very small p-values keep their precision
      t_k <- ifelse(fit$se > 1e-12, fit$effect / fit$se, 0)
      z_sum <- z_sum + sign(t_k) *
        -stats::qnorm(stats::pt(-abs(t_k), df = fit$df, log.p = TRUE), log.p = TRUE)
      n_nbrs_used <- pmax(n_nbrs_used, fit$n_used)
    }
    direct_eff <- wx_sum / w_sum
    direct_se <- sqrt(1 / w_sum)
  }
  if (n_folds > 1L) {
    # Stouffer's z over the folds. Weighting the folds by their estimated
    # variances instead was slightly anti-conservative.
    direct_t <- z_sum / sqrt(n_folds)
    direct_p <- 2 * stats::pnorm(-abs(direct_t))
  } else {
    direct_t <- ifelse(direct_se > 1e-12, direct_eff / direct_se, 0)
    direct_p <- 2 * stats::pt(-abs(direct_t), df = direct_df)
  }

  direct_padj <- stats::p.adjust(direct_p, method = padj_method)
  prop_eff <- marg$effect - direct_eff
  dir_frac <- abs(direct_eff) / pmax(abs(direct_eff) + abs(prop_eff), 1e-12)

  sig_m <- !is.na(marg_padj) & (marg_padj <= padj_threshold)
  sig_d <- !is.na(direct_padj) & (direct_padj <= padj_threshold)
  de_class <- ifelse(
    sig_m & sig_d, "driver",
    ifelse(sig_m & !sig_d, "propagated",
           ifelse(!sig_m & sig_d, "masked", "unchanged"))
  )
  # Genes with no neighbours to condition on have direct == marginal; calling
  # them "driver" would claim evidence the model never tested.
  de_class[n_nbrs_used == 0L & sig_m] <- "unconditioned"

  gene_df <- data.frame(
    gene = genes,
    block = as.integer(b_vec),
    module = paste0("M", b_vec),
    n_neighbors = n_nbrs_used,
    marginal_effect = marg$effect,
    marginal_se = marg$se,
    marginal_t = marg$t_stat,
    marginal_pvalue = marg$pvalue,
    marginal_padj = marg_padj,
    direct_effect = direct_eff,
    direct_se = direct_se,
    direct_t = direct_t,
    direct_pvalue = direct_p,
    direct_padj = direct_padj,
    propagated_effect = prop_eff,
    direct_fraction = dir_frac,
    de_class = de_class,
    effect = direct_eff,
    t_stat = direct_t,
    pvalue = direct_p,
    padj = direct_padj,
    stringsAsFactors = FALSE
  )

  u_blk <- sort(unique(b_vec))
  blk_rows <- lapply(u_blk, function(b) {
    sub <- gene_df[gene_df$block == b, , drop = FALSE]
    data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size = nrow(sub),
      n_drivers = sum(sub$de_class == "driver"),
      n_propagated = sum(sub$de_class == "propagated"),
      n_masked = sum(sub$de_class == "masked"),
      n_unconditioned = sum(sub$de_class == "unconditioned"),
      mean_marginal_effect = mean(sub$marginal_effect),
      mean_direct_effect = mean(sub$direct_effect),
      mean_direct_fraction = mean(sub$direct_fraction),
      stringsAsFactors = FALSE
    )
  })
  blk_df <- do.call(rbind, blk_rows)
  rownames(blk_df) <- NULL

  structure(
    list(
      genes = gene_df,
      block_summary = blk_df,
      method = "gmrf_direct",
      contrast = lm_info$name,
      df_resid = lm_info$df_resid,
      cross_fit = n_folds > 1L,
      folds = n_folds,
      edge_factor = if (n_folds > 1L) edge_factor else NA_real_,
      padj_threshold = padj_threshold,
      padj_method = padj_method,
      network = network,
      level = as.integer(level)
    ),
    class = c("gensbm_direct_de", "gensbm_de")
  )
}

#' Gene-level differential expression using the network and its blocks
#'
#' Tests each gene for differential expression under `design`, using `network`
#' and its blocks in one of three ways:
#' - `"block_eb"` (default): shrinks each gene's effect towards the mean of its
#'   block (empirical Bayes), with moderated variances (Smyth);
#' - `"gmrf_direct"`: calls [direct_vs_propagated_de()] to separate direct from
#'   propagated changes;
#' - `"marginal"`: the usual gene-by-gene linear model, annotated with each
#'   gene's block.
#'
#' @inheritParams direct_vs_propagated_de
#' @param method Inference mode: `"block_eb"` (default), `"gmrf_direct"`, or
#'   `"marginal"`.
#' @return An object of class `"gensbm_de"` (or `c("gensbm_direct_de",
#'   "gensbm_de")` when `method = "gmrf_direct"`).
#' @export
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' de_eb <- differential_expression(
#'   tcga_brca_example$expr, net,
#'   design = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor",
#'   method = "block_eb"
#' )
#' de_eb
differential_expression <- function(expr,
                                    network,
                                    design,
                                    col_data = NULL,
                                    contrast = NULL,
                                    method = c("block_eb", "gmrf_direct", "marginal"),
                                    level = 0L,
                                    assay = NULL,
                                    max_neighbors = NULL,
                                    ridge = 1e-4,
                                    padj_method = "BH") {
  method <- match.arg(method)
  if (method == "gmrf_direct") {
    return(direct_vs_propagated_de(
      expr = expr, network = network, design = design, col_data = col_data,
      contrast = contrast, level = level, assay = assay,
      max_neighbors = max_neighbors, ridge = ridge, padj_method = padj_method
    ))
  }

  al <- .align_expr_network(expr, network, col_data = col_data, assay = assay)
  mat <- al$expr
  cd <- al$col_data
  genes <- al$genes
  M <- ncol(mat)

  b_vec <- .network_block_vector(network, level = level)
  lm_info <- .resolve_contrast_vector(design, col_data = cd, n_samples = M, contrast = contrast)
  marg <- .ols_contrast_all(mat, lm_info)

  if (method == "marginal") {
    padj <- stats::p.adjust(marg$pvalue, method = padj_method)
    gene_df <- data.frame(
      gene = genes,
      block = as.integer(b_vec),
      module = paste0("M", b_vec),
      effect = marg$effect,
      se = marg$se,
      t_stat = marg$t_stat,
      pvalue = marg$pvalue,
      padj = padj,
      resid_var = marg$resid_var,
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        genes = .mark_unassigned_blocks(gene_df, network, level),
        blocks = NULL,
        method = "marginal",
        contrast = lm_info$name,
        df_resid = lm_info$df_resid,
        df_post = lm_info$df_resid,
        d0 = 0,
        padj_method = padj_method,
        network = network,
        level = as.integer(level)
      ),
      class = "gensbm_de"
    ))
  }

  # method == "block_eb"
  eb_v <- .eb_moderate_variance(marg$resid_var, lm_info$df_resid, blocks = b_vec)
  se_mod <- sqrt(pmax(eb_v$s2_post * lm_info$v_c, 0))
  t_mod <- ifelse(se_mod > 1e-12, marg$effect / se_mod, 0)
  p_mod <- 2 * stats::pt(-abs(t_mod), df = eb_v$df_post)
  padj_mod <- stats::p.adjust(p_mod, method = padj_method)

  # Global tau^2 fallback via DerSimonian-Laird
  v_i <- pmax(se_mod^2, 1e-10)
  w_g <- 1 / v_i
  mu_g <- sum(w_g * marg$effect) / sum(w_g)
  q_g <- sum(w_g * (marg$effect - mu_g)^2)
  c_g <- sum(w_g) - sum(w_g^2) / sum(w_g)
  tau2_g <- if (c_g > 0) max(0, (q_g - (length(genes) - 1L)) / c_g) else 0

  u_blk <- sort(unique(b_vec))
  n_blk <- length(u_blk)
  prior_mu <- numeric(length(genes))
  prior_sd <- numeric(length(genes))
  shrink_w <- numeric(length(genes))
  var_mu_gene <- numeric(length(genes))

  # Stage 1: within-block heterogeneity tau2_b and random-effects block means
  # (weights 1 / (v_i + tau2_b)) with their sampling variances.
  tau2_vec <- numeric(n_blk)
  mu_raw <- numeric(n_blk)
  var_mu_raw <- numeric(n_blk)
  for (k in seq_len(n_blk)) {
    idx <- which(b_vec == u_blk[k])
    wb <- w_g[idx]
    yb <- marg$effect[idx]
    mu_fe <- sum(wb * yb) / sum(wb)
    if (length(idx) >= 3L) {
      qb <- sum(wb * (yb - mu_fe)^2)
      cb <- sum(wb) - sum(wb^2) / sum(wb)
      tau2_b <- if (cb > 0) max(0, (qb - (length(idx) - 1L)) / cb) else tau2_g
      # Mild stabilization toward global tau2 for small blocks
      tau2_b <- (length(idx) * tau2_b + 3 * tau2_g) / (length(idx) + 3)
    } else {
      tau2_b <- tau2_g
    }
    w_re <- 1 / (v_i[idx] + tau2_b)
    tau2_vec[k] <- tau2_b
    mu_raw[k] <- sum(w_re * yb) / sum(w_re)
    var_mu_raw[k] <- 1 / sum(w_re)
  }

  # Stage 2: shrink block means towards the global mean with a between-block
  # variance (DerSimonian-Laird across blocks), propagating the uncertainty
  # of the block means into each gene's posterior.
  w_b <- 1 / var_mu_raw
  mu_glob <- sum(w_b * mu_raw) / sum(w_b)
  if (n_blk >= 3L) {
    q_b <- sum(w_b * (mu_raw - mu_glob)^2)
    c_b <- sum(w_b) - sum(w_b^2) / sum(w_b)
    tau2_between <- if (c_b > 0) max(0, (q_b - (n_blk - 1L)) / c_b) else 0
  } else {
    tau2_between <- 0
  }
  w_b_re <- 1 / (var_mu_raw + tau2_between)
  mu_glob <- sum(w_b_re * mu_raw) / sum(w_b_re)
  var_mu_glob <- 1 / sum(w_b_re)
  B_blk <- var_mu_raw / (var_mu_raw + tau2_between)
  mu_post <- (1 - B_blk) * mu_raw + B_blk * mu_glob
  var_mu_post <- (1 - B_blk) * var_mu_raw + B_blk^2 * var_mu_glob

  blk_rows <- vector("list", n_blk)
  for (k in seq_len(n_blk)) {
    b <- u_blk[k]
    idx <- which(b_vec == b)
    tau2_b <- tau2_vec[k]
    prior_mu[idx] <- mu_post[k]
    prior_sd[idx] <- sqrt(tau2_b)
    B_i <- v_i[idx] / pmax(v_i[idx] + tau2_b, 1e-12)
    shrink_w[idx] <- B_i
    var_mu_gene[idx] <- var_mu_post[k]

    blk_rows[[k]] <- data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size = length(idx),
      block_prior_mean = mu_post[k],
      block_prior_mean_se = sqrt(var_mu_post[k]),
      block_prior_sd = sqrt(tau2_b),
      mean_shrinkage = mean(B_i),
      n_sig = sum(padj_mod[idx] <= 0.05),
      stringsAsFactors = FALSE
    )
  }

  eff_eb <- (1 - shrink_w) * marg$effect + shrink_w * prior_mu
  # Posterior variance: within-gene part plus the uncertainty of the block
  # mean it is shrunk towards (without the second term the posterior SD
  # collapses to ~0 whenever tau2 = 0, giving lfsr ~ 0 for pure noise).
  se_eb <- sqrt((1 - shrink_w) * v_i + shrink_w^2 * var_mu_gene)
  lfsr <- stats::pnorm(-abs(eff_eb) / se_eb)

  gene_df <- data.frame(
    gene = genes,
    block = as.integer(b_vec),
    module = paste0("M", b_vec),
    effect_marginal = marg$effect,
    effect_eb = eff_eb,
    effect = eff_eb,
    se_marginal = marg$se,
    se_mod = se_mod,
    se_eb = se_eb,
    t_stat = t_mod,
    pvalue = p_mod,
    padj = padj_mod,
    eb_lfsr = lfsr,
    block_prior_mean = prior_mu,
    block_prior_sd = prior_sd,
    shrinkage_weight = shrink_w,
    stringsAsFactors = FALSE
  )

  blk_df <- do.call(rbind, blk_rows)
  rownames(blk_df) <- NULL

  structure(
    list(
      genes = .mark_unassigned_blocks(gene_df, network, level),
      blocks = .mark_unassigned_blocks(blk_df, network, level),
      method = "block_eb",
      contrast = lm_info$name,
      df_resid = lm_info$df_resid,
      df_post = eb_v$df_post,
      d0 = eb_v$d0,
      padj_method = padj_method,
      network = network,
      level = as.integer(level)
    ),
    class = "gensbm_de"
  )
}

#' Differential expression of whole blocks
#'
#' Tests each block at hierarchy `level` for differential expression in two
#' ways. (1) A linear model on the block's sign-aligned eigengene detects genes
#' that shift in one direction. (2) A multivariate Hotelling \eqn{T^2} test
#' with a shrinkage covariance, calibrated by rotations, also detects genes
#' that shift in different directions. Gene-level p-values are then adjusted
#' within the significant blocks (Benjamini-Bogomolov).
#'
#' @inheritParams direct_vs_propagated_de
#' @param min_module_size Minimum block size tested (default `2L`).
#' @param n_rot Number of random rotations used for the p-values of the
#'   multivariate test (default `999L`).
#' @param seed Integer seed for the rotations (default `17L`), so that the
#'   same call gives the same p-values. The random state of the session is
#'   left as it was. `NULL` uses the current random state.
#' @return An object of class `"gensbm_block_de"` containing `modules`
#'   (block-level test table), `genes` (gene-level effects with hierarchical
#'   `hier_padj`), `contrast`, `df_resid`, `n_rot`, `network`, and `level`.
#' @export
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' bde <- block_differential_expression(
#'   tcga_brca_example$expr, net,
#'   design = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor",
#'   n_rot = 499L
#' )
#' bde
block_differential_expression <- function(expr,
                                          network,
                                          design,
                                          col_data = NULL,
                                          contrast = NULL,
                                          level = 0L,
                                          assay = NULL,
                                          min_module_size = 2L,
                                          n_rot = 999L,
                                          seed = 17L,
                                          padj_method = "BH") {
  min_module_size <- max(2L, as.integer(min_module_size))
  n_rot <- max(19L, as.integer(n_rot))

  al <- .align_expr_network(expr, network, col_data = col_data, assay = assay)
  mat <- al$expr
  cd <- al$col_data
  genes <- al$genes
  M <- ncol(mat)

  b_vec <- .network_block_vector(network, level = level)
  lm_info <- .resolve_contrast_vector(design, col_data = cd, n_samples = M, contrast = contrast)
  marg <- .ols_contrast_all(mat, lm_info)
  marg_padj <- stats::p.adjust(marg$pvalue, method = padj_method)

  # Null subspace Q_H0 = [w_c, Q_resid] of dimension M x (df_resid + 1)
  Q_H0 <- cbind(lm_info$w_c, lm_info$Q_resid)
  df_h0 <- ncol(Q_H0)

  me_res <- module_eigengenes(mat, b_vec, min_module_size = min_module_size)
  me_mat <- me_res$eigengenes

  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }

  Z_rot <- matrix(stats::rnorm(df_h0 * n_rot), nrow = df_h0, ncol = n_rot)
  Z_norm <- sqrt(colSums(Z_rot^2))
  Z_rot <- sweep(Z_rot, 2L, Z_norm, "/")

  tab <- table(b_vec)
  kept <- as.integer(names(tab)[tab >= min_module_size])
  if (length(kept) == 0L) {
    stop("No modules meet min_module_size", call. = FALSE)
  }

  mod_rows <- vector("list", length(kept))
  for (k in seq_along(kept)) {
    b <- kept[k]
    idx <- which(b_vec == b)
    eff_b <- marg$effect[idx]
    padj_b <- marg_padj[idx]

    me_nm <- paste0("ME", b)
    if (me_nm %in% colnames(me_mat)) {
      me_lm <- .ols_contrast_all(matrix(me_mat[, me_nm], nrow = 1L), lm_info)
      me_eff <- me_lm$effect[1L]
      me_t <- me_lm$t_stat[1L]
      me_p <- me_lm$pvalue[1L]
    } else {
      me_eff <- NA_real_
      me_t <- NA_real_
      me_p <- NA_real_
    }

    U_b <- mat[idx, , drop = FALSE] %*% Q_H0
    Sigma0 <- rgraphtool::shrinkage_covariance(U_b, target = "diagonal")$cov
    Sigma0 <- 0.5 * (Sigma0 + t(Sigma0))
    ev <- min(eigen(Sigma0, symmetric = TRUE, only.values = TRUE)$values)
    if (!is.finite(ev) || ev <= 1e-8) {
      Sigma0 <- Sigma0 + diag(max(1e-6, abs(ev) + 1e-6), nrow(Sigma0))
    }
    L_b <- chol(Sigma0)
    A_b <- backsolve(L_b, U_b, transpose = TRUE)
    mv_stat <- sum(A_b[, 1L]^2)
    T_null <- colSums((A_b %*% Z_rot)^2)
    mv_p <- (1 + sum(T_null >= mv_stat - 1e-12)) / (n_rot + 1)

    mod_rows[[k]] <- data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size = length(idx),
      me_effect = me_eff,
      me_t = me_t,
      me_pvalue = me_p,
      mean_effect = mean(eff_b),
      median_effect = stats::median(eff_b),
      concordance = abs(mean(sign(eff_b))),
      frac_positive = mean(eff_b > 0),
      frac_sig = mean(padj_b <= 0.05),
      mv_stat = mv_stat,
      mv_pvalue = mv_p,
      stringsAsFactors = FALSE
    )
  }

  mod_df <- do.call(rbind, mod_rows)
  mod_df$me_padj <- stats::p.adjust(mod_df$me_pvalue, method = padj_method)
  mod_df$mv_padj <- stats::p.adjust(mod_df$mv_pvalue, method = padj_method)
  is_coh <- mod_df$mv_padj <= 0.05 & !is.na(mod_df$me_padj) &
    (mod_df$me_padj <= 0.05) & (mod_df$concordance >= 0.5)
  mod_df$pattern <- ifelse(
    is_coh, "coherent",
    ifelse(mod_df$mv_padj <= 0.05, "discordant",
           ifelse(!is.na(mod_df$me_padj) & mod_df$me_padj <= 0.05,
                  "weak_directional", "unchanged"))
  )

  # Benjamini-Bogomolov stage-wise hierarchical FDR
  hier_padj <- rep(1, length(genes))
  sel_blocks <- mod_df$block[mod_df$mv_padj <= 0.05]
  n_sel <- length(sel_blocks)
  B_tot <- nrow(mod_df)
  if (n_sel > 0L) {
    scale_bb <- B_tot / n_sel
    for (b in sel_blocks) {
      idx <- which(b_vec == b)
      hier_padj[idx] <- pmin(1, stats::p.adjust(marg$pvalue[idx], method = padj_method) * scale_bb)
    }
  }

  mod_df <- mod_df[order(mod_df$mv_padj, mod_df$me_pvalue), , drop = FALSE]
  rownames(mod_df) <- NULL

  gene_df <- data.frame(
    gene = genes,
    block = as.integer(b_vec),
    module = paste0("M", b_vec),
    effect = marg$effect,
    se = marg$se,
    t_stat = marg$t_stat,
    pvalue = marg$pvalue,
    padj = marg_padj,
    hier_padj = hier_padj,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      modules = mod_df,
      genes = gene_df,
      contrast = lm_info$name,
      df_resid = lm_info$df_resid,
      n_rot = n_rot,
      padj_method = padj_method,
      network = network,
      level = as.integer(level)
    ),
    class = "gensbm_block_de"
  )
}

#' Summarize a differential expression table by block
#'
#' Takes a gene-level table from `DESeq2`, `edgeR`, `limma` or `gensbm`. For
#' each block of a network, or module of a functional-modules fit, it counts
#' the DE genes, measures how far they agree in direction, and tests the block
#' for an excess of DE genes (hypergeometric test).
#'
#' @param de_table Data frame (or `DESeqResults`-coercible table) containing
#'   gene-level differential expression statistics.
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object,
#'   or a `"gensbm_functional_modules"` fit ([fit_functional_modules()]),
#'   whose reported modules (`level = 1L` for programs) are then summarized.
#' @param level Hierarchy level (`0L` = finest).
#' @param gene_col,lfc_col,stat_col,padj_col Optional column names; when `NULL`,
#'   auto-detects rownames plus standard `DESeq2`, `edgeR`, `limma`, or `gensbm`
#'   column names.
#' @param padj_threshold Adjusted p-value cutoff defining DE genes (default
#'   `0.05`).
#' @return A `data.frame` with one row per SBM block containing `block`,
#'   `module`, `size`, `n_matched`, `n_sig`, `frac_sig`, `mean_lfc`,
#'   `median_lfc`, `concordance`, `top_gene`, `enrichment_pvalue`, and
#'   `enrichment_padj`.
#' @export
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' de_eb <- differential_expression(
#'   tcga_brca_example$expr, net,
#'   design = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor"
#' )
#' summarize_de_by_block(de_eb$genes, net)
summarize_de_by_block <- function(de_table,
                                  network,
                                  level = 0L,
                                  gene_col = NULL,
                                  lfc_col = NULL,
                                  stat_col = NULL,
                                  padj_col = NULL,
                                  padj_threshold = 0.05) {
  is_fm <- inherits(network, "gensbm_functional_modules")
  if (!is_fm) .assert_gensbm_network_obj(network)
  net_genes <- if (is_fm) network$genes$gene else network$genes
  if (inherits(de_table, c("gensbm_de", "gensbm_block_de"))) {
    de_table <- de_table$genes
  }
  df <- as.data.frame(de_table)
  nms <- names(df)

  pick_col <- function(given, cands, required = TRUE) {
    if (!is.null(given)) {
      if (!(given %in% nms)) {
        stop(sprintf("Column '%s' not found in de_table", given), call. = FALSE)
      }
      return(given)
    }
    hit <- intersect(cands, nms)
    if (length(hit) > 0L) return(hit[1L])
    if (required) {
      stop(sprintf("Could not auto-detect column among: %s",
                   paste(cands, collapse = ", ")), call. = FALSE)
    }
    NULL
  }

  if (is.null(gene_col)) {
    if ("gene" %in% nms) {
      genes_in <- as.character(df$gene)
    } else if (!is.null(rownames(df))) {
      genes_in <- as.character(rownames(df))
    } else {
      stop("Provide gene_col or rownames on de_table", call. = FALSE)
    }
  } else {
    genes_in <- as.character(df[[pick_col(gene_col, nms)]])
  }

  lc <- pick_col(lfc_col, c("effect", "effect_eb", "log2FoldChange", "logFC"))
  pc <- pick_col(padj_col, c("padj", "FDR", "adj.P.Val", "direct_padj", "marginal_padj"))
  sc <- pick_col(stat_col, c("t_stat", "stat", "t", "F", "LR", "direct_t"), required = FALSE)

  lfc <- as.numeric(df[[lc]])
  padj_vec <- as.numeric(df[[pc]])
  stat_vec <- if (!is.null(sc)) as.numeric(df[[sc]]) else abs(lfc)

  idx_match <- match(net_genes, genes_in)
  if (!any(!is.na(idx_match))) {
    stop("No de_table genes match network$genes; supply `gene_col` or set ",
         "rownames(de_table) to gene identifiers", call. = FALSE)
  }
  b_vec <- .network_block_vector(network, level = level)
  # for functional modules, summarize the reported groups only
  u_blk <- if (is_fm) .functional_reported_blocks(network, level) else sort(unique(b_vec))

  matched_mask <- !is.na(idx_match) & !is.na(padj_vec[idx_match])
  tot_matched <- sum(matched_mask)
  tot_sig <- sum(matched_mask & (padj_vec[idx_match] <= padj_threshold))

  rows <- vector("list", length(u_blk))
  for (k in seq_along(u_blk)) {
    b <- u_blk[k]
    idx_g <- which(b_vec == b)
    m_b <- matched_mask[idx_g]
    n_m <- sum(m_b)
    if (n_m > 0L) {
      im <- idx_match[idx_g[m_b]]
      lfc_b <- lfc[im]
      pv_b <- padj_vec[im]
      st_b <- stat_vec[im]
      n_sig_b <- sum(pv_b <= padj_threshold)
      top_i <- which.min(ifelse(is.na(pv_b), 1, pv_b) - 1e-12 * abs(st_b))
      top_g <- net_genes[idx_g[m_b][top_i]]
      enr_p <- if (tot_sig > 0L && tot_matched > 0L) {
        stats::phyper(
          q = n_sig_b - 1L,  # P(X >= n_sig_b); equals 1 when n_sig_b = 0
          m = tot_sig,
          n = tot_matched - tot_sig,
          k = n_m,
          lower.tail = FALSE
        )
      } else {
        1
      }
      mean_l <- mean(lfc_b, na.rm = TRUE)
      med_l <- stats::median(lfc_b, na.rm = TRUE)
      conc <- abs(mean(sign(lfc_b[!is.na(lfc_b)])))
    } else {
      n_sig_b <- 0L
      top_g <- NA_character_
      enr_p <- 1
      mean_l <- NA_real_
      med_l <- NA_real_
      conc <- NA_real_
    }

    rows[[k]] <- data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size = length(idx_g),
      n_matched = as.integer(n_m),
      n_sig = as.integer(n_sig_b),
      frac_sig = if (n_m > 0L) n_sig_b / n_m else NA_real_,
      mean_lfc = mean_l,
      median_lfc = med_l,
      concordance = conc,
      top_gene = top_g,
      enrichment_pvalue = enr_p,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  out$enrichment_padj <- stats::p.adjust(out$enrichment_pvalue, method = "BH")
  out <- out[order(out$enrichment_pvalue, -out$frac_sig), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
print.gensbm_direct_de <- function(x, n = 10L, ...) {
  g <- x$genes
  cls_cnt <- vapply(
    c("driver", "propagated", "masked", "unchanged", "unconditioned"),
    function(cl) sum(g$de_class == cl),
    integer(1)
  )
  cat(sprintf(
    "<gensbm_direct_de: %d genes (%d blocks, contrast = %s, df = %d)>\n",
    nrow(g), length(unique(g$block)), x$contrast, x$df_resid
  ))
  cat(sprintf(
    "  Classes (padj <= %.3g): %d driver, %d propagated, %d masked, %d unchanged, %d unconditioned\n",
    x$padj_threshold, cls_cnt[["driver"]], cls_cnt[["propagated"]],
    cls_cnt[["masked"]], cls_cnt[["unchanged"]], cls_cnt[["unconditioned"]]
  ))
  ord <- order(g$direct_padj, g$direct_pvalue)
  show <- utils::head(g[ord, , drop = FALSE], max(1L, as.integer(n)))
  out <- data.frame(
    gene = show$gene,
    module = show$module,
    nbrs = show$n_neighbors,
    marg_eff = round(show$marginal_effect, 3),
    dir_eff = round(show$direct_effect, 3),
    marg_padj = signif(show$marginal_padj, 3),
    dir_padj = signif(show$direct_padj, 3),
    de_class = show$de_class,
    stringsAsFactors = FALSE
  )
  print(out, row.names = FALSE)
  invisible(x)
}

#' @noRd
#' @export
print.gensbm_de <- function(x, n = 10L, ...) {
  g <- x$genes
  cat(sprintf(
    "<gensbm_de (method = %s): %d genes (%d blocks, contrast = %s, df_resid = %d, df_post = %.1f)>\n",
    x$method, nrow(g), length(unique(stats::na.omit(g$block))), x$contrast, x$df_resid, x$df_post
  ))
  cat(sprintf("  Significant (padj <= 0.05): %d / %d genes\n",
              sum(g$padj <= 0.05, na.rm = TRUE), nrow(g)))
  ord <- order(g$padj, g$pvalue)
  show <- utils::head(g[ord, , drop = FALSE], max(1L, as.integer(n)))
  cols <- intersect(
    c("gene", "module", "effect_marginal", "effect_eb", "effect", "t_stat", "padj", "eb_lfsr"),
    names(show)
  )
  out <- show[, cols, drop = FALSE]
  for (cn in intersect(c("effect_marginal", "effect_eb", "effect", "t_stat"), names(out))) {
    out[[cn]] <- round(out[[cn]], 3)
  }
  for (cn in intersect(c("padj", "eb_lfsr"), names(out))) {
    out[[cn]] <- signif(out[[cn]], 3)
  }
  print(out, row.names = FALSE)
  invisible(x)
}

#' @noRd
#' @export
print.gensbm_block_de <- function(x, ...) {
  m <- x$modules
  cat(sprintf(
    "<gensbm_block_de: %d blocks (contrast = %s, df = %d, n_rot = %d)>\n",
    nrow(m), x$contrast, x$df_resid, x$n_rot
  ))
  cat(sprintf(
    "  Patterns (padj <= 0.05): %d coherent, %d discordant, %d weak_directional, %d unchanged\n",
    sum(m$pattern == "coherent"), sum(m$pattern == "discordant"),
    sum(m$pattern == "weak_directional"), sum(m$pattern == "unchanged")
  ))
  out <- data.frame(
    module = m$module,
    size = m$size,
    me_eff = round(m$me_effect, 3),
    me_padj = signif(m$me_padj, 3),
    mv_stat = round(m$mv_stat, 2),
    mv_padj = signif(m$mv_padj, 3),
    frac_sig = round(m$frac_sig, 2),
    pattern = m$pattern,
    stringsAsFactors = FALSE
  )
  print(out, row.names = FALSE)
  invisible(x)
}

#' Plot network-informed differential expression
#'
#' Plots `"gensbm_direct_de"`, `"gensbm_de"` or `"gensbm_block_de"` objects.
#' There are four views:
#' - `"direct_vs_marginal"`: each gene's marginal effect against its direct
#'   effect given its neighbours.
#' - `"volcano"`: a volcano plot coloured by class (driver, propagated, ...) or
#'   by block.
#' - `"blocks"`: the eigengene and multivariate tests of each block.
#' - `"hierarchy"`: the SBM hierarchy coloured by direct or moderated effects,
#'   via [plot_expression_hierarchy()].
#'
#' @param x A `"gensbm_direct_de"`, `"gensbm_de"`, or `"gensbm_block_de"`
#'   object.
#' @param type Plot type: `"direct_vs_marginal"`, `"volcano"`,
#'   `"blocks"`, or `"hierarchy"` (by default chosen from the class of `x`).
#' @param top_n Number of top genes to label in scatter/volcano plots (default
#'   `12L`).
#' @param padj_threshold Cutoff on the adjusted p-value line (default `0.05`).
#' @param title Optional plot title.
#' @param ... Further arguments passed to [plot_expression_hierarchy()]
#'   when `type = "hierarchy"`.
#' @param engine Plotting engine. `"auto"` (default) uses `ggplot2` when it is
#'   installed and base graphics otherwise; `"ggplot"` and `"base"` force one.
#'   Both draw the same figure.
#' @return A `ggplot2` object, or, with base graphics, the plotted data
#'   invisibly. For `type = "hierarchy"`, the hierarchy layout invisibly.
#' @export
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' dde <- direct_vs_propagated_de(
#'   tcga_brca_example$expr, net,
#'   design = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor"
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_network_de(dde, type = "direct_vs_marginal")
#' }
plot_network_de <- function(x,
                            type = NULL,
                            top_n = 12L,
                            padj_threshold = 0.05,
                            title = NULL,
                            engine = c("auto", "ggplot", "base"),
                            ...) {
  if (!inherits(x, "gensbm_de") && !inherits(x, "gensbm_block_de")) {
    stop("x must be a gensbm_de, gensbm_direct_de, or gensbm_block_de object",
         call. = FALSE)
  }

  if (is.null(type)) {
    type <- if (inherits(x, "gensbm_direct_de")) {
      "direct_vs_marginal"
    } else if (inherits(x, "gensbm_block_de")) {
      "blocks"
    } else {
      "volcano"
    }
  }
  type <- match.arg(type, c("direct_vs_marginal", "volcano", "blocks", "hierarchy"))

  if (type == "hierarchy") {
    g <- x$genes
    attr_vec <- if (inherits(x, "gensbm_direct_de")) g$direct_effect else g$effect
    names(attr_vec) <- g$gene
    ttl <- if (is.null(title)) {
      sprintf("Effects on the network (%s)", x$contrast)
    } else {
      title
    }
    return(plot_expression_hierarchy(x$network, vertex_attr = attr_vec, main = ttl,
                                     engine = engine, ...))
  }

  engine <- .plot_engine(engine, "plot_network_de")
  class_pal <- c(driver = "#DC2626", propagated = "#D97706", masked = "#7C3AED",
                 unconditioned = "#0EA5E9", unchanged = "#CBD5E1")

  if (type == "direct_vs_marginal") {
    if (!inherits(x, "gensbm_direct_de")) {
      stop("type = 'direct_vs_marginal' requires a gensbm_direct_de object from direct_vs_propagated_de()",
           call. = FALSE)
    }
    df <- x$genes
    pal <- class_pal
    df$de_class <- factor(df$de_class, levels = names(pal))
    ord <- order(df$direct_padj, -abs(df$direct_effect))
    df$label <- ""
    if (top_n > 0L && nrow(df) > 0L) {
      sig_idx <- ord[df$de_class[ord] != "unchanged"]
      if (length(sig_idx) == 0L) sig_idx <- ord
      pick <- utils::head(sig_idx, min(top_n, length(sig_idx)))
      df$label[pick] <- df$gene[pick]
    }
    ttl <- if (is.null(title)) "Direct effect of each gene against its marginal effect" else title
    sub_txt <- sprintf(
      "Contrast: %s | drivers: %d | propagated: %d | masked: %d",
      x$contrast,
      sum(df$de_class == "driver"),
      sum(df$de_class == "propagated"),
      sum(df$de_class == "masked")
    )
    xl <- "Marginal effect"
    yl <- "Direct effect, given the network neighbours"
    if (engine == "base") {
      lg <- .present_levels(df$de_class, pal)
      lg$title <- "Class"
      .base_scatter(df$marginal_effect, df$direct_effect,
                    col = grDevices::adjustcolor(pal[as.character(df$de_class)], 0.88), cex = 1.1,
                    labels = df$label, xlab = xl, ylab = yl, title = ttl, subtitle = sub_txt,
                    diagonal = TRUE, hline = 0, vline = 0, legends = list(lg))
      return(invisible(df))
    }

    marginal_effect <- direct_effect <- de_class <- label <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = marginal_effect, y = direct_effect, colour = de_class)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "#64748B") +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "#64748B") +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#475569") +
      ggplot2::geom_point(size = 2.3, alpha = 0.88) +
      ggplot2::scale_colour_manual(values = pal, drop = TRUE, name = "Class") +
      ggplot2::labs(
        title = ttl,
        subtitle = sub_txt,
        x = xl,
        y = yl
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title.position = "plot",
        plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
      )
    if (any(nzchar(df$label))) {
      p <- p + ggplot2::geom_text(
        data = df[nzchar(df$label), , drop = FALSE],
        mapping = ggplot2::aes(label = label),
        size = 3.0, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE,
        colour = "#0F172A"
      )
    }
    return(p)
  }

  if (type == "blocks") {
    if (inherits(x, "gensbm_block_de")) {
      m <- x$modules
      m$disp <- m$me_effect
      m$mod_label <- sprintf("%s (n=%d)", m$module, m$size)
      m <- m[order(m$disp, decreasing = TRUE), , drop = FALSE]
      m$mod_label <- factor(m$mod_label, levels = rev(m$mod_label))
      stars <- .sig_stars(m$mv_padj)
      span <- diff(range(c(0, m$disp), na.rm = TRUE))
      dx <- if (is.finite(span) && span > 0) 0.04 * span else 0.05
      m$lbl_x <- m$disp + ifelse(m$disp >= 0, dx, -dx)
      m$lbl_hj <- ifelse(m$disp >= 0, 0, 1)
      m$val_lbl <- sprintf("%+.2f%s (%.0f%%)", m$disp, stars, 100 * m$frac_sig)

      pat_pal <- c(
        coherent = "#2E7D6F",
        discordant = "#D97706",
        weak_directional = "#2563EB",
        unchanged = "#94A3B8"
      )
      m$pattern <- factor(m$pattern, levels = names(pat_pal))
      ttl <- if (is.null(title)) "Differential expression of each block" else title
      sub_txt <- sprintf(
        "Contrast: %s | coherent: %d | discordant: %d",
        x$contrast, sum(m$pattern == "coherent"), sum(m$pattern == "discordant")
      )
      xl <- "Eigengene effect (stars: adjusted p of the multivariate test; %: share of genes with adjusted p <= 0.05)"
      if (engine == "base") {
        lg <- .present_levels(m$pattern, pat_pal)
        lg$title <- "Pattern"
        .base_lollipop(m$disp, sprintf("%s (n=%d)", m$module, m$size),
                       col = pat_pal[as.character(m$pattern)], cex = .size_cex(m$size),
                       text = m$val_lbl,
                       xlab = "Eigengene effect (stars: multivariate test; %: share of genes changed)",
                       title = ttl, subtitle = sub_txt, legends = list(lg), size = m$size,
                       size_title = "Block size", pad = c(0.36, 0.36))
        return(invisible(m))
      }

      mod_label <- disp <- pattern <- size <- lbl_x <- val_lbl <- NULL
      return(
        ggplot2::ggplot(m, ggplot2::aes(y = mod_label)) +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#475569") +
          ggplot2::geom_segment(
            ggplot2::aes(x = 0, xend = disp, yend = mod_label, colour = pattern),
            linewidth = 1.15
          ) +
          ggplot2::geom_point(
            ggplot2::aes(x = disp, size = size, fill = pattern),
            shape = 21, colour = "#0F172A", stroke = 0.6
          ) +
          ggplot2::geom_text(
            ggplot2::aes(x = lbl_x, label = val_lbl),
            hjust = m$lbl_hj, size = 3.0, colour = "#0F172A", show.legend = FALSE
          ) +
          ggplot2::scale_colour_manual(values = pat_pal, drop = TRUE, name = "Pattern") +
          ggplot2::scale_fill_manual(values = pat_pal, drop = TRUE, name = "Pattern") +
          ggplot2::scale_size_continuous(range = c(3, 7), name = "Block size") +
          ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.36, 0.36))) +
          ggplot2::labs(
            title = ttl,
            subtitle = sub_txt,
            x = xl,
            y = NULL
          ) +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::theme(
            panel.grid.major.y = ggplot2::element_blank(),
            plot.title.position = "plot",
            plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
          )
      )
    }

    # For gensbm_de / gensbm_direct_de, summarize block_prior_mean or mean_direct_effect
    if (inherits(x, "gensbm_direct_de")) {
      bs <- x$block_summary
      bs$disp <- bs$mean_direct_effect
      xlab <- "Mean direct effect, given the network neighbours"
    } else if (!is.null(x$blocks)) {
      bs <- x$blocks
      bs$disp <- bs$block_prior_mean
      xlab <- "Mean effect of the block (prior mean)"
    } else {
      g <- x$genes
      sp <- split(g$effect, g$block)
      bs <- data.frame(
        block = as.integer(names(sp)),
        module = paste0("M", names(sp)),
        size = lengths(sp),
        disp = vapply(sp, mean, numeric(1)),
        stringsAsFactors = FALSE
      )
      xlab <- "Mean effect of the block"
    }
    bs <- bs[order(bs$disp, decreasing = TRUE), , drop = FALSE]
    bs$mod_label <- factor(sprintf("%s (n=%d)", bs$module, bs$size),
                           levels = rev(sprintf("%s (n=%d)", bs$module, bs$size)))
    ttl <- if (is.null(title)) "Mean effect of each block" else title
    if (engine == "base") {
      .base_lollipop(bs$disp, sprintf("%s (n=%d)", bs$module, bs$size), col = "#2E7D6F",
                     cex = .size_cex(bs$size), xlab = xlab, title = ttl,
                     subtitle = paste("Contrast:", x$contrast), size = bs$size,
                     size_title = "Block size")
      return(invisible(bs))
    }
    mod_label <- disp <- size <- NULL
    return(
      ggplot2::ggplot(bs, ggplot2::aes(x = disp, y = mod_label)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#475569") +
        ggplot2::geom_segment(
          ggplot2::aes(x = 0, xend = disp, yend = mod_label),
          linewidth = 1.1, colour = "#2E7D6F", show.legend = FALSE
        ) +
        ggplot2::geom_point(ggplot2::aes(size = size), shape = 21, fill = "#2E7D6F",
                            colour = "#0F172A", stroke = 0.6) +
        ggplot2::scale_size_continuous(range = c(3, 7), name = "Block size") +
        ggplot2::labs(title = ttl, subtitle = paste("Contrast:", x$contrast), x = xlab, y = NULL) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
          panel.grid.major.y = ggplot2::element_blank(),
          plot.title.position = "plot",
          plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
        )
    )
  }

  # type == "volcano"
  df <- x$genes
  df$neg_log10_padj <- -log10(pmax(df$padj, 1e-300))
  df$col_grp <- if ("de_class" %in% names(df)) df$de_class else df$module
  ord <- order(df$padj, -abs(df$effect))
  df$label <- ""
  if (top_n > 0L && nrow(df) > 0L) {
    pick <- utils::head(ord, min(top_n, nrow(df)))
    df$label[pick] <- df$gene[pick]
  }
  ttl <- if (is.null(title)) "Effect and significance of each gene" else title
  sub_txt <- sprintf(
    "Contrast: %s | adjusted p <= %.2g: %d of %d genes",
    x$contrast, padj_threshold, sum(df$padj <= padj_threshold, na.rm = TRUE), nrow(df)
  )
  has_class <- "de_class" %in% names(df)
  volc_pal <- class_pal
  volc_pal[["unchanged"]] <- "#94A3B8"
  if (engine == "base") {
    grp <- as.character(df$col_grp)
    if (has_class) {
      pal <- volc_pal
    } else {
      lv <- unique(grp[order(suppressWarnings(as.numeric(sub("^M", "", grp))), grp)])
      pal <- stats::setNames(grDevices::hcl.colors(max(length(lv), 2L), "Dark 3")[seq_along(lv)], lv)
    }
    lg <- .present_levels(grp, pal)
    lg$title <- if (has_class) "Class" else "Module"
    .base_scatter(df$effect, df$neg_log10_padj, col = grDevices::adjustcolor(pal[grp], 0.85),
                  cex = 1.05, labels = df$label, xlab = "Effect",
                  ylab = "-log10 of the adjusted p-value", title = ttl, subtitle = sub_txt,
                  hline = -log10(padj_threshold), hline_col = "#DC2626", vline = 0,
                  legends = list(lg))
    return(invisible(df))
  }

  effect <- neg_log10_padj <- col_grp <- label <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = effect, y = neg_log10_padj, colour = col_grp)) +
    ggplot2::geom_hline(
      yintercept = -log10(padj_threshold), linetype = "dashed", colour = "#DC2626"
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "#64748B") +
    ggplot2::geom_point(size = 2.2, alpha = 0.85) +
    ggplot2::labs(
      title = ttl,
      subtitle = sub_txt,
      x = "Effect",
      y = "-log10 of the adjusted p-value",
      colour = if (has_class) "Class" else "Module"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
    )

  if ("de_class" %in% names(df)) {
    p <- p + ggplot2::scale_colour_manual(values = volc_pal, drop = TRUE)
  }
  if (any(nzchar(df$label))) {
    p <- p + ggplot2::geom_text(
      data = df[nzchar(df$label), , drop = FALSE],
      mapping = ggplot2::aes(label = label),
      size = 3.0, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE,
      colour = "#0F172A"
    )
  }
  p
}

#' @rdname plot_network_de
#' @method plot gensbm_de
#' @export
plot.gensbm_de <- function(x, ...) {
  plot_network_de(x, ...)
}

#' @rdname plot_network_de
#' @method plot gensbm_direct_de
#' @export
plot.gensbm_direct_de <- function(x, ...) {
  plot_network_de(x, ...)
}

#' @rdname plot_network_de
#' @method plot gensbm_block_de
#' @export
plot.gensbm_block_de <- function(x, ...) {
  plot_network_de(x, ...)
}
