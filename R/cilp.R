# Block-structured CILP (Correlation by Individual Level Product; Lea et al. 2019, eLife 8:e40538).

.rank_int_vec <- function(v) {
  n <- length(v)
  if (n < 2L) return(rep(0, n))
  s <- stats::sd(v)
  if (is.na(s) || s <= 1e-12) return(rep(0, n))
  rk <- rank(v, na.last = "keep", ties.method = "average")
  z <- stats::qnorm((rk - 0.375) / (sum(!is.na(v)) + 0.25))
  sz <- stats::sd(z)
  if (is.na(sz) || sz <= 1e-12) rep(0, n) else (z - mean(z)) / sz
}

.standardize_for_cilp <- function(mat,
                                  transform = c("rank_int", "zscore", "nonparanormal"),
                                  nuisance_X = NULL,
                                  strata = NULL) {
  transform <- match.arg(transform)
  N <- nrow(mat)
  M <- ncol(mat)

  work <- mat
  if (!is.null(nuisance_X)) {
    qr_n <- qr(nuisance_X)
    if (qr_n$rank < M) {
      beta_n <- t(qr.coef(qr_n, t(work)))
      if (!is.matrix(beta_n)) beta_n <- matrix(beta_n, nrow = N, ncol = ncol(nuisance_X))
      beta_n[is.na(beta_n)] <- 0
      work <- work - beta_n %*% t(nuisance_X)
    }
  }

  transform_sub <- function(sub_mat) {
    ns <- nrow(sub_mat)
    ms <- ncol(sub_mat)
    if (transform == "zscore") {
      rm <- rowMeans(sub_mat)
      mc <- sub_mat - rm
      rs <- sqrt(rowSums(mc^2) / max(1L, ms - 1L))
      rs[rs <= 1e-12] <- 1
      res <- mc / rs
      res[rowSums(abs(mc)) <= 1e-12, ] <- 0
      return(res)
    }
    res <- matrix(0, nrow = ns, ncol = ms, dimnames = dimnames(sub_mat))
    for (i in seq_len(ns)) {
      if (transform == "rank_int") {
        res[i, ] <- .rank_int_vec(sub_mat[i, ])
      } else {
        rk <- rank(sub_mat[i, ], ties.method = "average")
        z <- stats::qnorm(rk / (ms + 1))
        s <- stats::sd(z)
        res[i, ] <- if (is.na(s) || s <= 1e-12) rep(0, ms) else (z - mean(z)) / s
      }
    }
    res
  }

  out <- matrix(0, nrow = N, ncol = M, dimnames = dimnames(work))
  if (!is.null(strata)) {
    st_fac <- droplevels(factor(strata))
    n_st <- table(st_fac)
    small <- names(n_st)[n_st < 3L]
    if (length(small) > 0L) {
      # Zero-filling would give those samples all-zero products that still
      # enter the regression and manufacture spurious coherence shifts.
      stop(sprintf(
        "CILP strata need at least 3 samples each for within-stratum standardization; too small: %s. Remove those samples or merge strata.",
        paste(sprintf("%s (n = %d)", small, n_st[small]), collapse = ", ")
      ), call. = FALSE)
    }
    for (lv in levels(st_fac)) {
      idx <- which(st_fac == lv)
      out[, idx] <- transform_sub(work[, idx, drop = FALSE])
    }
  } else {
    out <- transform_sub(work)
  }
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  out
}

# Signed products Z[u, ] * Z[v, ] (pairs x samples).
.pair_products <- function(Z, u, v, sign = NULL) {
  p <- Z[u, , drop = FALSE] * Z[v, , drop = FALSE]
  if (!is.null(sign) && any(sign != 1)) p <- p * sign
  p
}

# OLS/HC3 contrast fits for pair products built and regressed in row chunks,
# so the pairs x samples product matrix is never held in memory at once.
.cilp_fit_pairs_chunked <- function(Z, pairs, lm_info, robust = TRUE,
                                    chunk_cells = 4e6) {
  P <- length(pairs$u)
  chunk <- max(1L, as.integer(chunk_cells %/% max(1L, ncol(Z))))
  out <- list(effect = numeric(P), se = numeric(P), stat = numeric(P),
              pvalue = numeric(P), mean_product = numeric(P))
  for (lo in seq(1L, P, by = chunk)) {
    idx <- lo:min(P, lo + chunk - 1L)
    prod <- .pair_products(Z, pairs$u[idx], pairs$v[idx], pairs$sign[idx])
    fit <- .ols_hc3_contrast(prod, lm_info, robust = robust)
    out$effect[idx] <- fit$effect
    out$se[idx] <- fit$se
    out$stat[idx] <- fit$stat
    out$pvalue[idx] <- fit$pvalue
    out$mean_product[idx] <- rowMeans(prod)
  }
  out
}

# CR2 (Bell-McCaffrey) cluster-robust weights for the contrast: the effect is
# u_c' y, and its variance sum_g (w_g' r_g)^2 with w_g = (I - H_gg)^(-1/2) u_g
# for each cluster g (H the hat matrix). Directions in which I - H_gg is
# singular (a cluster fully determines a coefficient) get weight zero.
.cilp_cr2_weights <- function(lm_info, cluster) {
  cl <- factor(cluster)
  G <- nlevels(cl)
  if (G < 3L) {
    stop("cluster needs at least 3 distinct clusters for cluster-robust SEs", call. = FALSE)
  }
  w <- numeric(length(cl))
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Qg <- lm_info$Q_r[idx, , drop = FALSE]
    ev <- eigen(diag(length(idx)) - tcrossprod(Qg), symmetric = TRUE)
    inv_sqrt <- ifelse(ev$values > 1e-10, 1 / sqrt(pmax(ev$values, 1e-10)), 0)
    A <- ev$vectors %*% (inv_sqrt * t(ev$vectors))
    w[idx] <- as.numeric(A %*% lm_info$u_c[idx])
  }
  ind <- stats::model.matrix(~ cl - 1)
  # Satterthwaite degrees of freedom (Bell and McCaffrey 2002) under working
  # independence: the variance estimate is e' P P' e with P = (I - H) W, so
  # df = tr(P'P)^2 / tr((P'P)^2).
  Wm <- ind * w
  P <- Wm - lm_info$Q_r %*% crossprod(lm_info$Q_r, Wm)
  Om <- crossprod(P)
  df <- sum(diag(Om))^2 / sum(Om * Om)
  list(w = w, indicator = ind, G = G, df = df)
}

.ols_hc3_contrast <- function(Y_prod, lm_info, robust = TRUE) {
  X <- lm_info$X
  qr_x <- lm_info$qr_x
  beta <- t(qr.coef(qr_x, t(Y_prod)))
  if (!is.matrix(beta)) {
    beta <- matrix(beta, nrow = nrow(Y_prod), ncol = ncol(X))
  }
  beta[is.na(beta)] <- 0
  effect <- as.numeric(beta %*% lm_info$c_vec)
  resid <- Y_prod - beta %*% t(X)

  df_test <- lm_info$df_resid
  if (!is.null(lm_info$cr2)) {
    # cluster-robust: sum within clusters, then square; Satterthwaite df
    S <- (resid * rep(lm_info$cr2$w, each = nrow(resid))) %*% lm_info$cr2$indicator
    se <- sqrt(pmax(rowSums(S^2), 0))
    df_test <- lm_info$cr2$df
  } else if (isTRUE(robust)) {
    h <- rowSums(lm_info$Q_r^2)
    denom <- pmax(1 - h, 1e-4)
    w_hc3 <- (lm_info$u_c / denom)^2
    var_hc3 <- as.numeric((resid^2) %*% w_hc3)
    se <- sqrt(pmax(var_hc3, 0))
  } else {
    resid_var <- rowSums(resid^2) / lm_info$df_resid
    se <- sqrt(pmax(resid_var * lm_info$v_c, 0))
  }

  stat <- ifelse(se > 1e-12, effect / se, 0)
  pvalue <- 2 * stats::pt(-abs(stat), df = df_test)
  list(
    effect = effect,
    se = se,
    stat = stat,
    pvalue = pvalue
  )
}

#' Per-sample co-expression products (CILP)
#'
#' Computes the products of *Correlation by Individual Level Product* (CILP;
#' Lea et al., 2019, *eLife* 8:e40538). For two standardized genes, the product
#' of their values in one sample is that sample's contribution to their
#' correlation. `scope` chooses which products are returned:
#' - `"blocks"`: per sample, the mean product within each block
#'   \eqn{\bar{p}_{rr,k}}
#' - `"block_pairs"`: per sample, the mean product within and between blocks
#'   \eqn{\bar{p}_{rs,k}}
#' - `"edges"`: the products \eqn{z_{ik} z_{jk}} for every edge in `network`
#' - `"within_blocks"`: the products of every pair of genes in the same block
#'
#' @param expr Numeric `N x M` matrix, `SummarizedExperiment`, or `DGEList`.
#' @param network Optional `"gensbm_network"` or `"gensbm_layered_network"`
#'   object providing SBM blocks and/or edges.
#' @param blocks Optional integer/factor/character block vector (length `N`) when
#'   `network = NULL` or overriding `network` modules. A
#'   `"gensbm_functional_modules"` fit ([fit_functional_modules()]) is also
#'   accepted: its reported modules are the blocks (`level = 1L` for
#'   programs), matched to `expr` by gene name. Genes in no reported module
#'   are each left alone, so they are not tested as blocks.
#' @param scope Which products: `"blocks"` (default), `"block_pairs"`,
#'   `"edges"`, or `"within_blocks"`.
#' @param pair_source For `"blocks"` and `"block_pairs"`, average over `"edges"`
#'   from `network` (falling back to all pairs when a block pair has no edges)
#'   or `"all"` gene pairs via the fast \eqn{O(NM)} block sum identity.
#' @param level Hierarchy level (`0L` = finest).
#' @param col_data Optional sample metadata `data.frame` used when `nuisance` is
#'   a formula or `strata` is a column name.
#' @param nuisance Optional nuisance formula or design matrix, regressed out
#'   of each gene before the genes are standardized.
#' @param strata Optional grouping of the samples: a factor, or the name of a
#'   column of `col_data`. When given, each gene is standardized within each
#'   group, so that a difference in mean or variance between conditions is
#'   not read as a change in correlation. A group of fewer than 3 samples is
#'   an error.
#' @param transform Marginal transformation: `"rank_int"` (Blom inverse-normal,
#'   default), `"zscore"`, or `"nonparanormal"`.
#' @param sign_align If `TRUE`, flips gene signs toward each block's
#'   first singular vector (or edge sign when `pair_source = "edges"`) before
#'   averaging block products (default `FALSE`).
#' @param min_module_size Minimum number of genes per block (default `2L`).
#' @param assay Optional assay name or index for `SummarizedExperiment` inputs.
#' @return An object of class `"gensbm_cilp_products"` containing `products`
#'   (`P x M` matrix), `meta` (`data.frame` describing each row), `Z`
#'   (`N x M` standardized matrix), `scope`, `pair_source`, `transform`,
#'   `blocks`, and `strata_used`.
#' @export
#' @references
#' Lea, A., Subramaniam, M., Ko, A., Lehtimäki, T., Raitoharju, E.,
#' Kähönen, M., Seppälä, I., Mononen, N., Raitakari, O. T., Ala-Korpela, M.,
#' Pajukanta, P., & Ayroles, J. F. (2019). Genetic and environmental
#' perturbations lead to regulatory decoherence. *eLife*, 8:e40538.
#' \doi{10.7554/eLife.40538}
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' prod_blk <- cilp_products(
#'   tcga_brca_example$expr, net,
#'   col_data = tcga_brca_example$col_data,
#'   strata = "sample_type",
#'   scope = "blocks"
#' )
#' prod_blk
cilp_products <- function(expr,
                          network = NULL,
                          blocks = NULL,
                          scope = c("blocks", "block_pairs", "edges", "within_blocks"),
                          pair_source = c("edges", "all"),
                          level = 0L,
                          col_data = NULL,
                          nuisance = NULL,
                          strata = NULL,
                          transform = c("rank_int", "zscore", "nonparanormal"),
                          sign_align = FALSE,
                          min_module_size = 2L,
                          assay = NULL) {
  .cilp_products_impl(
    expr = expr, network = network, blocks = blocks, scope = scope,
    pair_source = pair_source, level = level, col_data = col_data,
    nuisance = nuisance, strata = strata, transform = transform,
    sign_align = sign_align, min_module_size = min_module_size, assay = assay,
    materialize = TRUE
  )
}

# `materialize = FALSE` (pair scopes only) returns the pair indices and signs
# in `$pairs` instead of the pairs x samples product matrix, so callers can
# process products in chunks.
.cilp_products_impl <- function(expr,
                                network = NULL,
                                blocks = NULL,
                                scope = c("blocks", "block_pairs", "edges", "within_blocks"),
                                pair_source = c("edges", "all"),
                                level = 0L,
                                col_data = NULL,
                                nuisance = NULL,
                                strata = NULL,
                                transform = c("rank_int", "zscore", "nonparanormal"),
                                sign_align = FALSE,
                                min_module_size = 2L,
                                assay = NULL,
                                materialize = TRUE) {
  scope <- match.arg(scope)
  pair_source <- match.arg(pair_source)
  transform <- match.arg(transform)
  min_module_size <- max(2L, as.integer(min_module_size))

  if (!is.null(network)) {
    al <- .align_expr_network(expr, network, col_data = col_data, assay = assay)
    mat <- al$expr
    cd <- al$col_data
    genes <- al$genes
  } else {
    inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
    mat <- inp$expr
    cd <- inp$col_data
    genes <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(nrow(mat)))
    rownames(mat) <- genes
  }
  N <- nrow(mat)
  M <- ncol(mat)

  if (inherits(blocks, "gensbm_functional_modules")) {
    blocks <- .functional_block_vector(blocks, level = level, genes = genes)
  }
  if (!is.null(blocks)) {
    part <- .resolve_partition_labels(blocks, N, level = level)
  } else if (!is.null(network)) {
    part <- .resolve_partition_labels(network, N, level = level)
  } else if (scope == "edges") {
    stop("Either network or blocks must be supplied", call. = FALSE)
  } else {
    stop("Either network or blocks must be supplied for block-structured CILP", call. = FALSE)
  }
  idx_b <- part$index
  mod_names <- part$module
  B <- length(mod_names)

  nuis_X <- if (!is.null(nuisance)) .build_design_matrix(nuisance, cd, M) else NULL
  strata_vec <- NULL
  if (!is.null(strata)) {
    if (is.character(strata) && length(strata) == 1L && !is.null(cd) && strata %in% names(cd)) {
      strata_vec <- factor(cd[[strata]])
    } else if (length(strata) == M) {
      strata_vec <- factor(strata)
    } else {
      stop("strata must be a column name in col_data or a vector of length ncol(expr)",
           call. = FALSE)
    }
  }

  Z <- .standardize_for_cilp(mat, transform = transform, nuisance_X = nuis_X, strata = strata_vec)
  if (is.null(colnames(Z))) colnames(Z) <- paste0("S", seq_len(M))

  Z_work <- Z
  if (isTRUE(sign_align)) {
    for (r in seq_len(B)) {
      idx_r <- which(idx_b == r)
      if (length(idx_r) >= 2L) {
        sv <- svd(t(Z[idx_r, , drop = FALSE]), nu = 0L, nv = 1L)
        sgn <- ifelse(sv$v[, 1L] >= 0, 1, -1)
        Z_work[idx_r, ] <- sweep(Z[idx_r, , drop = FALSE], 1L, sgn, "*")
      }
    }
  }

  ed <- if (!is.null(network)) .network_edges_summary(network) else NULL

  if (scope == "edges") {
    if (is.null(ed) || nrow(ed) == 0L) {
      stop("network has 0 edges for scope = 'edges'", call. = FALSE)
    }
    u <- ed$from
    v <- ed$to
    P <- nrow(ed)
    esgn <- if (isTRUE(sign_align) && "weight" %in% names(ed)) {
      ifelse(ed$weight >= 0, 1, -1)
    } else {
      rep(1, P)
    }
    pair_info <- list(u = u, v = v, sign = esgn)
    prod_mat <- if (materialize) .pair_products(Z, u, v, esgn) else NULL
    meta_df <- data.frame(
      id = paste(genes[u], genes[v], sep = " -- "),
      from = u,
      to = v,
      from_gene = genes[u],
      to_gene = genes[v],
      from_block = part$block[idx_b[u]],
      to_block = part$block[idx_b[v]],
      from_module = mod_names[idx_b[u]],
      to_module = mod_names[idx_b[v]],
      edge_weight = ed$weight,
      n_pairs = 1L,
      stringsAsFactors = FALSE
    )
    if (!is.null(prod_mat)) rownames(prod_mat) <- meta_df$id
  } else if (scope == "within_blocks") {
    blk_pairs <- lapply(seq_len(B), function(r) {
      idx_r <- which(idx_b == r)
      if (length(idx_r) < max(2L, min_module_size)) return(NULL)
      cmb <- utils::combn(idx_r, 2L)
      cbind(cmb[1L, ], cmb[2L, ], r)
    })
    pm <- do.call(rbind, blk_pairs)
    P <- if (is.null(pm)) 0L else nrow(pm)
    if (P == 0L) {
      stop("No within-block pairs meet min_module_size", call. = FALSE)
    }
    pair_u <- as.integer(pm[, 1L])
    pair_v <- as.integer(pm[, 2L])
    pair_b <- as.integer(pm[, 3L])
    if (P > 50000L && materialize) {
      warning(sprintf("scope = 'within_blocks' evaluates %d pairs; consider scope = 'edges' or 'blocks'", P),
              call. = FALSE)
    }
    pair_info <- list(u = pair_u, v = pair_v, sign = rep(1, P))
    prod_mat <- if (materialize) .pair_products(Z, pair_u, pair_v, NULL) else NULL
    meta_df <- data.frame(
      id = paste(genes[pair_u], genes[pair_v], sep = " -- "),
      from = pair_u,
      to = pair_v,
      from_gene = genes[pair_u],
      to_gene = genes[pair_v],
      block = part$block[pair_b],
      module = mod_names[pair_b],
      n_pairs = 1L,
      stringsAsFactors = FALSE
    )
    if (!is.null(prod_mat)) rownames(prod_mat) <- meta_df$id
  } else if (scope == "blocks") {
    sz <- as.integer(tabulate(idx_b, nbins = B))
    kept <- which(sz >= min_module_size)
    if (length(kept) == 0L) {
      stop("No blocks meet min_module_size", call. = FALSE)
    }
    prod_mat <- matrix(0, nrow = length(kept), ncol = M,
                       dimnames = list(mod_names[kept], colnames(Z)))
    n_pairs_vec <- integer(length(kept))
    used_edges <- logical(length(kept))

    for (k in seq_along(kept)) {
      r <- kept[k]
      idx_r <- which(idx_b == r)
      nr <- length(idx_r)

      e_mask <- if (pair_source == "edges" && !is.null(ed) && nrow(ed) > 0L) {
        (idx_b[ed$from] == r) & (idx_b[ed$to] == r)
      } else {
        FALSE
      }

      if (any(e_mask)) {
        u <- ed$from[e_mask]
        v <- ed$to[e_mask]
        ep <- Z[u, , drop = FALSE] * Z[v, , drop = FALSE]
        if (isTRUE(sign_align) && "weight" %in% names(ed)) {
          esgn <- ifelse(ed$weight[e_mask] >= 0, 1, -1)
          ep <- sweep(ep, 1L, esgn, "*")
        }
        prod_mat[k, ] <- colMeans(ep)
        n_pairs_vec[k] <- length(u)
        used_edges[k] <- TRUE
      } else {
        Zr <- Z_work[idx_r, , drop = FALSE]
        prod_mat[k, ] <- (colSums(Zr)^2 - colSums(Zr^2)) / (nr * (nr - 1))
        n_pairs_vec[k] <- as.integer(nr * (nr - 1L) / 2L)
        used_edges[k] <- FALSE
      }
    }

    meta_df <- data.frame(
      id = mod_names[kept],
      block = part$block[kept],
      module = mod_names[kept],
      size = sz[kept],
      n_pairs = n_pairs_vec,
      from_edges = used_edges,
      stringsAsFactors = FALSE
    )
  } else {
    # scope == "block_pairs"
    sz <- as.integer(tabulate(idx_b, nbins = B))
    kept <- which(sz >= min_module_size)
    Bk <- length(kept)
    if (Bk == 0L) {
      stop("No blocks meet min_module_size", call. = FALSE)
    }

    rows <- list()
    meta_rows <- list()
    # Split nodes by block and edges by (unordered) block pair once, instead
    # of rescanning every edge for each of the B^2 block pairs.
    nodes_by_blk <- split(seq_len(N), factor(idx_b, levels = seq_len(B)))
    edges_by_pair <- if (pair_source == "edges" && !is.null(ed) && nrow(ed) > 0L) {
      ba <- idx_b[ed$from]
      bb <- idx_b[ed$to]
      split(seq_len(nrow(ed)), paste(pmin(ba, bb), pmax(ba, bb)))
    } else {
      list()
    }
    for (a in seq_len(Bk)) {
      ra <- kept[a]
      idx_a <- nodes_by_blk[[ra]]
      na <- length(idx_a)
      for (b in seq.int(a, Bk)) {
        rb <- kept[b]
        idx_b_nodes <- nodes_by_blk[[rb]]
        nb <- length(idx_b_nodes)

        e_idx <- edges_by_pair[[paste(min(ra, rb), max(ra, rb))]]

        if (length(e_idx) > 0L) {
          u <- ed$from[e_idx]
          v <- ed$to[e_idx]
          ep <- Z[u, , drop = FALSE] * Z[v, , drop = FALSE]
          if (isTRUE(sign_align) && "weight" %in% names(ed)) {
            esgn <- ifelse(ed$weight[e_idx] >= 0, 1, -1)
            ep <- sweep(ep, 1L, esgn, "*")
          }
          pvec <- colMeans(ep)
          np <- length(u)
          fe <- TRUE
        } else if (ra == rb) {
          Za <- Z_work[idx_a, , drop = FALSE]
          pvec <- (colSums(Za)^2 - colSums(Za^2)) / (na * (na - 1))
          np <- as.integer(na * (na - 1L) / 2L)
          fe <- FALSE
        } else {
          pvec <- colMeans(Z_work[idx_a, , drop = FALSE]) *
            colMeans(Z_work[idx_b_nodes, , drop = FALSE])
          np <- as.integer(na * nb)
          fe <- FALSE
        }

        nm <- if (ra == rb) mod_names[ra] else paste0(mod_names[ra], " -- ", mod_names[rb])
        rows[[length(rows) + 1L]] <- pvec
        meta_rows[[length(meta_rows) + 1L]] <- data.frame(
          id = nm,
          block_a = part$block[ra],
          block_b = part$block[rb],
          module_a = mod_names[ra],
          module_b = mod_names[rb],
          is_within = (ra == rb),
          n_pairs = np,
          from_edges = fe,
          stringsAsFactors = FALSE
        )
      }
    }
    prod_mat <- do.call(rbind, rows)
    meta_df <- do.call(rbind, meta_rows)
    rownames(prod_mat) <- meta_df$id
    rownames(meta_df) <- NULL
  }

  structure(
    list(
      products = prod_mat,
      pairs = if (scope %in% c("edges", "within_blocks")) pair_info else NULL,
      meta = meta_df,
      Z = Z,
      scope = scope,
      pair_source = pair_source,
      transform = transform,
      sign_align = isTRUE(sign_align),
      blocks = part,
      strata_used = !is.null(strata_vec)
    ),
    class = "gensbm_cilp_products"
  )
}

#' @noRd
#' @export
print.gensbm_cilp_products <- function(x, ...) {
  cat(sprintf(
    "<gensbm_cilp_products (scope = %s, pair_source = %s, transform = %s%s): %d features x %d samples>\n",
    x$scope, x$pair_source, x$transform,
    if (x$strata_used) ", stratified" else "",
    nrow(x$products), ncol(x$products)
  ))
  invisible(x)
}

#' Test for shifted co-expression with CILP
#'
#' Tests whether the correlation between genes changes with a condition, a
#' continuous variable or a genotype. It regresses the per-sample products of
#' *Correlation by Individual Level Product* (CILP; Lea et al. 2019, *eLife*
#' 8:e40538) on the predictor, with heteroscedasticity-robust (`HC3`) standard
#' errors. Tests of single pairs are corrected in two stages: blocks first,
#' then pairs within the significant blocks.
#'
#' @inheritParams cilp_products
#' @param formula Sample-level model formula (evaluated against `col_data`) or
#'   `M x p` design matrix modeling individual-level products.
#' @param contrast Contrast tested from `formula`: `NULL` (default: first
#'   non-intercept column), column name, length-3 `c(var, num, den)`, index, or
#'   numeric vector.
#' @param adjust_marginal When `strata = NULL`, whether to regress `formula`
#'   out of each gene before computing the products, so that a change in mean
#'   is not read as a change in correlation (default `TRUE`).
#' @param robust Whether to use heteroscedasticity-robust (`HC3`) standard
#'   errors (default `TRUE`) or the classical ones (`FALSE`).
#' @param cluster Optional grouping of samples that are not independent, such
#'   as donors with several samples (paired or repeated designs): a column name
#'   in `col_data` or a vector of length `ncol(expr)`. When given, standard
#'   errors are cluster-robust (CR2, Bell and McCaffrey 2002) with
#'   Satterthwaite degrees of freedom (stored as `df_test`), whatever `robust`
#'   says. HC3 treats every sample as independent and is anti-conservative
#'   when products are correlated within donors: with 10 donors x 4 samples,
#'   10.2% of null tests had p < 0.05, against 2.8% for CR2
#'   (`tools/calibration/calib-cilp-paired.R`). With few clusters or
#'   high-leverage clusters the Satterthwaite degrees of freedom are small and
#'   the test is somewhat conservative (2.4% with 20 donors x 2 samples).
#'   Needs at least 3 clusters.
#' @param padj_method Multiple-testing adjustment passed to [stats::p.adjust()]
#'   (default `"BH"`).
#' @return An object of class `"gensbm_cilp"` containing `results` (sorted by
#'   `pvalue`), `scope`, `contrast`, `df_resid`, `robust`, `transform`, `strata`,
#'   `products` (retained for block-level trajectory plots), `predictor_values`,
#'   `estimate_matrix` and `padj_matrix` (when `scope = "block_pairs"`),
#'   `network`, and `level`.
#' @export
#' @references
#' Lea, A., Subramaniam, M., Ko, A., Lehtimäki, T., Raitoharju, E.,
#' Kähönen, M., Seppälä, I., Mononen, N., Raitakari, O. T., Ala-Korpela, M.,
#' Pajukanta, P., & Ayroles, J. F. (2019). Genetic and environmental
#' perturbations lead to regulatory decoherence. *eLife*, 8:e40538.
#' \doi{10.7554/eLife.40538}
#' @examples
#' data(tcga_brca_example)
#' net <- fit_expression_network(
#'   tcga_brca_example$expr,
#'   col_data = tcga_brca_example$col_data,
#'   design = ~ sample_type + age + tissue_site,
#'   method = "pcor_shrink",
#'   density = 0.03
#' )
#' cilp_blk <- fit_cilp(
#'   tcga_brca_example$expr, net,
#'   formula = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor",
#'   strata = "sample_type",
#'   scope = "blocks"
#' )
#' cilp_blk
fit_cilp <- function(expr,
                     network = NULL,
                     formula,
                     col_data = NULL,
                     contrast = NULL,
                     blocks = NULL,
                     scope = c("blocks", "block_pairs", "edges", "within_blocks"),
                     pair_source = c("edges", "all"),
                     level = 0L,
                     strata = NULL,
                     adjust_marginal = TRUE,
                     transform = c("rank_int", "zscore", "nonparanormal"),
                     sign_align = FALSE,
                     robust = TRUE,
                     cluster = NULL,
                     min_module_size = 2L,
                     padj_method = "BH",
                     assay = NULL) {
  scope <- match.arg(scope)
  pair_source <- match.arg(pair_source)
  transform <- match.arg(transform)

  if (!is.null(network)) {
    al <- .align_expr_network(expr, network, col_data = col_data, assay = assay)
    mat <- al$expr
    cd <- al$col_data
  } else {
    inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
    mat <- inp$expr
    cd <- inp$col_data
  }
  M <- ncol(mat)

  lm_info <- .resolve_contrast_vector(formula, col_data = cd, n_samples = M, contrast = contrast)
  cluster_name <- NULL
  if (!is.null(cluster)) {
    if (is.character(cluster) && length(cluster) == 1L && !is.null(cd) && cluster %in% names(cd)) {
      cluster_name <- cluster
      cl_vec <- cd[[cluster]]
    } else if (length(cluster) == M) {
      cluster_name <- "custom_cluster"
      cl_vec <- cluster
    } else {
      stop("cluster must be a column name in col_data or a vector of length ncol(expr)",
           call. = FALSE)
    }
    if (anyNA(cl_vec)) stop("cluster must not contain missing values", call. = FALSE)
    lm_info$cr2 <- .cilp_cr2_weights(lm_info, cl_vec)
  }

  # Residualize nuisance/marginal mean trends before scaling
  nuis_for_std <- if (isTRUE(adjust_marginal)) lm_info$X else NULL
  strata_name <- NULL
  strata_vec <- NULL
  if (!is.null(strata)) {
    if (is.character(strata) && length(strata) == 1L && !is.null(cd) && strata %in% names(cd)) {
      strata_name <- strata
      strata_vec <- factor(cd[[strata]])
    } else if (length(strata) == M) {
      strata_name <- "custom_strata"
      strata_vec <- factor(strata)
    } else {
      stop("strata must be a column name in col_data or a vector of length ncol(expr)",
           call. = FALSE)
    }
  }

  cp <- .cilp_products_impl(
    expr = mat,
    network = network,
    blocks = blocks,
    scope = scope,
    pair_source = pair_source,
    level = level,
    col_data = cd,
    nuisance = nuis_for_std,
    strata = strata_vec,
    transform = transform,
    sign_align = sign_align,
    min_module_size = min_module_size,
    assay = assay,
    materialize = !(scope %in% c("edges", "within_blocks"))
  )

  if (is.null(cp$products)) {
    fit <- .cilp_fit_pairs_chunked(cp$Z, cp$pairs, lm_info, robust = robust)
    mean_prod <- fit$mean_product
  } else {
    fit <- .ols_hc3_contrast(cp$products, lm_info, robust = robust)
    mean_prod <- rowMeans(cp$products)
  }
  padj <- stats::p.adjust(fit$pvalue, method = padj_method)

  # Coherence shift: the slope of the products, signed so that positive
  # means stronger coordination. For a negatively correlated pair (mean
  # product < 0), a positive slope moves the correlation towards zero, i.e.
  # weakens it.
  coh_shift <- fit$effect * ifelse(mean_prod < 0, -1, 1)
  res_df <- cbind(
    cp$meta,
    data.frame(
      mean_product = mean_prod,
      estimate = fit$effect,
      coherence_shift = coh_shift,
      se = fit$se,
      stat = fit$stat,
      pvalue = fit$pvalue,
      padj = padj,
      direction = ifelse(
        padj <= 0.05 & coh_shift < 0, "decoherent",
        ifelse(padj <= 0.05 & coh_shift > 0, "hypercoherent", "stable")
      ),
      stringsAsFactors = FALSE
    )
  )

  # Two-stage hierarchical FDR across blocks for edge / within_blocks scopes
  if (scope %in% c("edges", "within_blocks") && !is.null(cp$blocks)) {
    cp_blk <- cilp_products(
      expr = mat, network = network, blocks = blocks, scope = "blocks",
      pair_source = pair_source, level = level, col_data = cd,
      nuisance = nuis_for_std, strata = strata_vec, transform = transform,
      sign_align = sign_align, min_module_size = min_module_size, assay = assay
    )
    fit_blk <- .ols_hc3_contrast(cp_blk$products, lm_info, robust = robust)
    padj_blk <- stats::p.adjust(fit_blk$pvalue, method = padj_method)
    sel_b <- cp_blk$meta$block[padj_blk <= 0.05]

    hier_padj <- rep(1, nrow(res_df))
    if (length(sel_b) > 0L) {
      scale_bb <- nrow(cp_blk$meta) / length(sel_b)
      for (b in sel_b) {
        if (scope == "within_blocks") {
          idx_p <- which(res_df$block == b)
        } else {
          idx_p <- which(res_df$from_block == b & res_df$to_block == b)
        }
        if (length(idx_p) > 0L) {
          hier_padj[idx_p] <- pmin(1, stats::p.adjust(res_df$pvalue[idx_p], method = padj_method) * scale_bb)
        }
      }
    }
    res_df$hier_padj <- hier_padj
  }

  est_mat <- NULL
  padj_mat <- NULL
  if (scope == "block_pairs") {
    mods <- unique(c(res_df$module_a, res_df$module_b))
    est_mat <- matrix(0, nrow = length(mods), ncol = length(mods), dimnames = list(mods, mods))
    padj_mat <- matrix(1, nrow = length(mods), ncol = length(mods), dimnames = list(mods, mods))
    for (i in seq_len(nrow(res_df))) {
      ma <- res_df$module_a[i]
      mb <- res_df$module_b[i]
      est_mat[ma, mb] <- est_mat[mb, ma] <- res_df$estimate[i]
      padj_mat[ma, mb] <- padj_mat[mb, ma] <- res_df$padj[i]
    }
  }

  # Predictor vector for trajectory plotting
  pred_vals <- NULL
  pred_label <- lm_info$name
  pred_is_cat <- FALSE
  c_nz <- which(abs(lm_info$c_vec) > 1e-12)
  if (!is.null(cd) && inherits(formula, "formula")) {
    # Match against variables actually referenced by formula (longest name first)
    cands <- intersect(all.vars(formula), names(cd))
    if (length(cands) == 0L) cands <- names(cd)
    cands <- cands[order(nchar(cands), decreasing = TRUE)]
    for (cn in cands) {
      if (identical(lm_info$name, cn) || startsWith(lm_info$name, cn)) {
        pred_vals <- cd[[cn]]
        pred_label <- cn
        pred_is_cat <- is.factor(pred_vals) || is.character(pred_vals)
        break
      }
    }
  }
  if (is.null(pred_vals)) {
    pred_vals <- as.numeric(lm_info$X %*% lm_info$c_vec)
    if (length(c_nz) == 1L && all(pred_vals %in% c(0, 1))) {
      pred_is_cat <- TRUE
      pred_vals <- factor(pred_vals)
    }
  }

  res_df <- res_df[order(res_df$pvalue, -abs(res_df$estimate)), , drop = FALSE]
  rownames(res_df) <- NULL

  structure(
    list(
      results = res_df,
      scope = scope,
      pair_source = pair_source,
      contrast = lm_info$name,
      df_resid = lm_info$df_resid,
      robust = isTRUE(robust),
      cluster = cluster_name,
      n_clusters = if (is.null(lm_info$cr2)) NULL else lm_info$cr2$G,
      df_test = if (is.null(lm_info$cr2)) lm_info$df_resid else lm_info$cr2$df,
      transform = transform,
      strata = strata_name,
      products = if (scope %in% c("blocks", "block_pairs")) cp$products else NULL,
      predictor_values = pred_vals,
      predictor_label = pred_label,
      predictor_categorical = pred_is_cat,
      estimate_matrix = est_mat,
      padj_matrix = padj_mat,
      padj_method = padj_method,
      network = network,
      partition = cp$blocks,
      level = as.integer(level)
    ),
    class = "gensbm_cilp"
  )
}

#' @noRd
#' @export
print.gensbm_cilp <- function(x, n = 12L, ...) {
  r <- x$results
  cat(sprintf(
    "<gensbm_cilp (scope = %s, contrast = %s, SE = %s%s): %d tested features>\n",
    x$scope, x$contrast,
    if (!is.null(x$cluster)) sprintf("CR2 by %s (%d clusters)", x$cluster, x$n_clusters) else
      if (x$robust) "HC3" else "OLS",
    if (!is.null(x$strata)) paste0(", strata=", x$strata) else "",
    nrow(r)
  ))
  cat(sprintf(
    "  Shifts (padj <= 0.05): %d decoherent (-), %d hypercoherent (+), %d stable\n",
    sum(r$direction == "decoherent"),
    sum(r$direction == "hypercoherent"),
    sum(r$direction == "stable")
  ))
  show <- utils::head(r, max(1L, as.integer(n)))
  cols <- intersect(
    c("id", "size", "n_pairs", "mean_product", "estimate", "se", "stat", "padj", "hier_padj", "direction"),
    names(show)
  )
  out <- show[, cols, drop = FALSE]
  for (cn in intersect(c("mean_product", "estimate", "se", "stat"), names(out))) {
    out[[cn]] <- round(out[[cn]], 3)
  }
  for (cn in intersect(c("padj", "hier_padj"), names(out))) {
    out[[cn]] <- signif(out[[cn]], 3)
  }
  print(out, row.names = FALSE)
  invisible(x)
}

#' Classify each block as decoherent, hypercoherent, mixed or stable
#'
#' Combines the block-level and edge-level CILP tests (Lea et al. 2019, *eLife*
#' 8:e40538) with [block_assortativity()], and labels each block `"decoherent"`
#' (its genes become less coordinated), `"hypercoherent"` (more coordinated),
#' `"mixed"` or `"stable"`.
#'
#' @param x Either expression data (`matrix`/`SummarizedExperiment`/`DGEList`) or
#'   a pre-fitted `"gensbm_cilp"` object (with `scope = "blocks"` or `"edges"`).
#' @param network `"gensbm_network"` or `"gensbm_layered_network"` (optional when
#'   `x` already carries `network`).
#' @param formula Sample-level formula passed to [fit_cilp()] when computing
#'   block and edge CILP from raw expression.
#' @param col_data Sample metadata `data.frame`.
#' @param contrast Contrast passed to [fit_cilp()].
#' @param padj_threshold Cutoff on the adjusted p-value (default `0.05`).
#' @param ... Further arguments passed to [fit_cilp()].
#' @return An object of class `"gensbm_decoherence"` containing `modules`
#'   (per-block decoherence + assortativity summary), `cilp_blocks`, `cilp_edges`,
#'   and `global`.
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
#' dec <- block_decoherence(
#'   tcga_brca_example$expr, net,
#'   formula = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor",
#'   strata = "sample_type"
#' )
#' dec
block_decoherence <- function(x,
                              network = NULL,
                              formula = NULL,
                              col_data = NULL,
                              contrast = NULL,
                              padj_threshold = 0.05,
                              ...) {
  cilp_blk <- NULL
  cilp_ed <- NULL

  if (inherits(x, "gensbm_cilp")) {
    if (is.null(network)) network <- x$network
    if (x$scope == "blocks") {
      cilp_blk <- x
    } else if (x$scope == "edges") {
      cilp_ed <- x
    } else {
      stop("When passing a gensbm_cilp object, scope must be 'blocks' or 'edges'",
           call. = FALSE)
    }
  } else {
    if (is.null(network) || is.null(formula)) {
      stop("network and formula must be provided when x is an expression object",
           call. = FALSE)
    }
    cilp_blk <- fit_cilp(
      expr = x, network = network, formula = formula, col_data = col_data,
      contrast = contrast, scope = "blocks", ...
    )
    if (length(.network_edges_summary(network)$from) > 0L) {
      cilp_ed <- fit_cilp(
        expr = x, network = network, formula = formula, col_data = col_data,
        contrast = contrast, scope = "edges", ...
      )
    }
  }

  if (is.null(network)) {
    stop("network must be available to attribute decoherence by block", call. = FALSE)
  }

  lvl <- if (!is.null(cilp_blk)) cilp_blk$level else cilp_ed$level
  # Use the same partition the CILP fit used (it may be a `blocks =` override
  # rather than the network's own partition), so block IDs, module names and
  # assortativity all refer to the same gene sets.
  part <- if (!is.null(cilp_blk)) cilp_blk$partition else cilp_ed$partition
  if (!is.null(part)) {
    ba <- block_assortativity(network, blocks = part$block[part$index], level = lvl)
    mod_name_of <- function(b) part$module[match(b, part$block)]
  } else {
    ba <- block_assortativity(network, level = lvl)
    mod_name_of <- function(b) paste0("M", b)
  }
  ba_m <- ba$modules

  if (!is.null(cilp_blk)) {
    rb <- cilp_blk$results
    mods <- rb$block
  } else {
    re <- cilp_ed$results
    mods <- sort(unique(c(re$from_block[re$from_block == re$to_block])))
    if (length(mods) == 0L) mods <- ba_m$block
  }

  rows <- vector("list", length(mods))
  for (k in seq_along(mods)) {
    b <- mods[k]
    m_nm <- mod_name_of(b)

    if (!is.null(cilp_blk)) {
      ib <- match(b, cilp_blk$results$block)
      b_est <- cilp_blk$results$estimate[ib]
      b_se <- cilp_blk$results$se[ib]
      b_p <- cilp_blk$results$pvalue[ib]
      b_padj <- cilp_blk$results$padj[ib]
      b_shift <- if (!is.null(cilp_blk$results$coherence_shift)) {
        cilp_blk$results$coherence_shift[ib]
      } else {
        b_est
      }
      sz <- cilp_blk$results$size[ib]
    } else {
      b_est <- b_se <- b_p <- b_padj <- b_shift <- NA_real_
      sz <- ba_m$size[match(b, ba_m$block)]
    }

    if (!is.null(cilp_ed)) {
      re <- cilp_ed$results
      sub <- re[re$from_block == b & re$to_block == b, , drop = FALSE]
      n_ed <- nrow(sub)
      if (n_ed > 0L) {
        sh <- if (!is.null(sub$coherence_shift)) sub$coherence_shift else sub$estimate
        m_sh <- mean(sh)
        f_wk <- mean(sh < 0)
        f_st <- mean(sh > 0)
        n_sw <- sum(!is.na(sub$padj) & sub$padj <= padj_threshold &
                    !is.na(sh) & sh < 0)
        n_ss <- sum(!is.na(sub$padj) & sub$padj <= padj_threshold &
                    !is.na(sh) & sh > 0)
      } else {
        m_sh <- f_wk <- f_st <- NA_real_
        n_sw <- n_ss <- 0L
      }
    } else {
      n_ed <- 0L
      m_sh <- f_wk <- f_st <- NA_real_
      n_sw <- n_ss <- 0L
    }

    status <- "stable"
    if (!is.na(b_padj) && b_padj <= padj_threshold) {
      status <- if (b_shift < 0) "decoherent" else "hypercoherent"
    } else if (n_sw > 0L && n_ss > 0L) {
      status <- "mixed"
    } else if (n_sw > n_ss && n_sw > 0L) {
      status <- "decoherent"
    } else if (n_ss > n_sw && n_ss > 0L) {
      status <- "hypercoherent"
    }

    iba <- match(b, ba_m$block)
    asrt <- if (!is.na(iba)) ba_m$assortativity[iba] else NA_real_

    rows[[k]] <- data.frame(
      block = as.integer(b),
      module = m_nm,
      size = as.integer(sz),
      assortativity = asrt,
      block_estimate = b_est,
      block_se = b_se,
      block_pvalue = b_p,
      block_padj = b_padj,
      n_internal_edges = as.integer(n_ed),
      mean_edge_shift = m_sh,
      frac_weakened = f_wk,
      frac_strengthened = f_st,
      n_sig_weakened = as.integer(n_sw),
      n_sig_strengthened = as.integer(n_ss),
      decoherence_status = status,
      stringsAsFactors = FALSE
    )
  }

  mod_df <- do.call(rbind, rows)
  mod_df <- mod_df[order(mod_df$block_padj, mod_df$block_estimate), , drop = FALSE]
  rownames(mod_df) <- NULL

  glob <- list(
    n_blocks = nrow(mod_df),
    n_decoherent = sum(mod_df$decoherence_status == "decoherent"),
    n_hypercoherent = sum(mod_df$decoherence_status == "hypercoherent"),
    n_mixed = sum(mod_df$decoherence_status == "mixed"),
    n_stable = sum(mod_df$decoherence_status == "stable"),
    mean_block_shift = mean(mod_df$block_estimate, na.rm = TRUE),
    contrast = if (!is.null(cilp_blk)) cilp_blk$contrast else cilp_ed$contrast
  )

  structure(
    list(
      modules = mod_df,
      cilp_blocks = cilp_blk,
      cilp_edges = cilp_ed,
      global = glob,
      network = network,
      level = as.integer(lvl)
    ),
    class = "gensbm_decoherence"
  )
}

#' @noRd
#' @export
print.gensbm_decoherence <- function(x, ...) {
  g <- x$global
  cat(sprintf(
    "<gensbm_decoherence: %d blocks (contrast = %s, mean shift = %+.3f)>\n",
    g$n_blocks, g$contrast, g$mean_block_shift
  ))
  cat(sprintf(
    "  Status: %d decoherent, %d hypercoherent, %d mixed, %d stable\n",
    g$n_decoherent, g$n_hypercoherent, g$n_mixed, g$n_stable
  ))
  m <- x$modules
  out <- data.frame(
    module = m$module,
    size = m$size,
    assort = round(m$assortativity, 2),
    blk_est = round(m$block_estimate, 3),
    blk_padj = signif(m$block_padj, 3),
    wk_ed = m$n_sig_weakened,
    st_ed = m$n_sig_strengthened,
    status = m$decoherence_status,
    stringsAsFactors = FALSE
  )
  print(out, row.names = FALSE)
  invisible(x)
}

#' Plot CILP results
#'
#' Plots the results of [fit_cilp()] or [block_decoherence()]. There are five
#' views:
#' - `"blocks"`: the shift in each block's coherence, with 95% `HC3` confidence
#'   intervals and stars for BH-adjusted significance.
#' - `"matrix"`: a \eqn{B \times B} heatmap of the shifts within and between
#'   blocks (`scope = "block_pairs"`).
#' - `"edges"`: for single pairs (`scope = "edges"` or `"within_blocks"`), the
#'   mean product (`mean_product`) against its shift (`estimate`).
#' - `"trajectory"`: each sample's block coherence against the predictor,
#'   categorical or continuous.
#' - `"hierarchy"`: the SBM hierarchy with edges coloured as decoherent or
#'   hypercoherent. The SBM tree is hidden by default so the edges stay
#'   visible; pass `show_tree = TRUE` to draw it (in light grey unless
#'   `tree_col` is given).
#'
#' @param x A `"gensbm_cilp"` or `"gensbm_decoherence"` object.
#' @param type Plot type: `"blocks"`, `"matrix"`, `"edges"`, `"trajectory"`, or
#'   `"hierarchy"` (auto-selected from `x` when `NULL`).
#' @param block Optional module/block filter (for `"trajectory"` or `"edges"`).
#' @param top_n Number of top shifted edges to label in `type = "edges"`
#'   (default `12L`).
#' @param padj_threshold Cutoff on the adjusted p-value (default `0.05`).
#' @param title Optional plot title.
#' @param ... Further arguments passed to [plot_expression_hierarchy()]
#'   when `type = "hierarchy"` (e.g. `label_top`, `arc_level`, or
#'   `show_tree = TRUE`, which defaults to `FALSE` here).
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
#' cilp_blk <- fit_cilp(
#'   tcga_brca_example$expr, net,
#'   formula = ~ sample_type + age + tissue_site,
#'   col_data = tcga_brca_example$col_data,
#'   contrast = "sample_typetumor",
#'   strata = "sample_type",
#'   scope = "blocks"
#' )
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_cilp(cilp_blk, type = "blocks")
#' }
plot_cilp <- function(x,
                      type = NULL,
                      block = NULL,
                      top_n = 12L,
                      padj_threshold = 0.05,
                      title = NULL,
                      engine = c("auto", "ggplot", "base"),
                      ...) {
  if (!inherits(x, "gensbm_cilp") && !inherits(x, "gensbm_decoherence")) {
    stop("x must be a gensbm_cilp or gensbm_decoherence object", call. = FALSE)
  }

  dec_obj <- NULL
  cilp_obj <- NULL
  if (inherits(x, "gensbm_decoherence")) {
    dec_obj <- x
    cilp_obj <- if (!is.null(x$cilp_blocks)) x$cilp_blocks else x$cilp_edges
  } else {
    cilp_obj <- x
  }

  if (is.null(type)) {
    if (!is.null(dec_obj)) {
      type <- "blocks"
    } else {
      type <- switch(
        cilp_obj$scope,
        blocks = "blocks",
        block_pairs = "matrix",
        edges = "edges",
        within_blocks = "edges"
      )
    }
  }
  type <- match.arg(type, c("blocks", "matrix", "edges", "trajectory", "hierarchy"))

  if (type == "hierarchy") {
    ed_obj <- if (!is.null(dec_obj) && !is.null(dec_obj$cilp_edges)) dec_obj$cilp_edges else cilp_obj
    if (is.null(ed_obj) || ed_obj$scope != "edges") {
      stop("type = 'hierarchy' requires edge-level CILP results (scope = 'edges')",
           call. = FALSE)
    }
    net <- ed_obj$network
    if (is.null(net)) stop("network object unavailable on CILP object", call. = FALSE)
    r <- ed_obj$results
    el <- rgraphtool::graph_edges(net$graph)
    key_el <- paste(pmin(el[, 1L], el[, 2L]), pmax(el[, 1L], el[, 2L]), sep = ":")
    key_r <- paste(pmin(r$from, r$to), pmax(r$from, r$to), sep = ":")
    dir_map <- stats::setNames(r$direction, key_r)
    st_vec <- unname(dir_map[key_el])
    st_vec[is.na(st_vec)] <- "stable"
    col_map <- c(decoherent = "#DC2626", hypercoherent = "#2E7D6F",
                 stable = grDevices::adjustcolor("#CBD5E1", 0.6))
    e_col <- unname(col_map[st_vec])
    ttl <- if (is.null(title)) sprintf("Edges whose correlation shifts (%s)", ed_obj$contrast) else title
    # the tree is drawn over the edges and hides the CILP colours, so it is off
    # by default; when requested it is light grey (Tango Aluminium)
    dots <- list(...)
    if (is.null(dots$show_tree)) dots$show_tree <- FALSE
    if (is.null(dots$tree_col)) dots$tree_col <- "#d3d7cf"
    leg <- function(lay) {
      graphics::legend(
        "bottomleft", legend = c("decoherent (-)", "hypercoherent (+)", "stable"),
        col = unname(col_map), lwd = 2.2, bty = "n", cex = 0.78
      )
    }
    engine <- .plot_engine(engine, "plot_cilp")
    if (engine == "ggplot") {
      out_file <- dots$output
      dots$output <- NULL
      p <- do.call(plot_expression_hierarchy,
                   c(list(net, edge_col = e_col, main = ttl, engine = "ggplot"), dots))
      p <- .gg_add_line_legend(p, c("decoherent (-)", "hypercoherent (+)", "stable"),
                               unname(col_map), "Shift")
      if (!is.null(out_file)) {
        ggplot2::ggsave(out_file, p, width = if (is.null(dots$width)) 7 else dots$width,
                        height = if (is.null(dots$height)) 7 else dots$height,
                        dpi = if (is.null(dots$dpi)) 150 else dots$dpi)
        return(invisible(p))
      }
      return(p)
    }
    lay <- do.call(plot_expression_hierarchy,
                   c(list(net, edge_col = e_col, main = ttl, annotate = leg, engine = "base"), dots))
    return(invisible(lay))
  }

  engine <- .plot_engine(engine, "plot_cilp")

  dir_pal <- c(
    decoherent = "#DC2626",
    hypercoherent = "#2E7D6F",
    mixed = "#D97706",
    stable = "#64748B"
  )

  if (type == "blocks") {
    if (!is.null(dec_obj) && !is.null(dec_obj$modules)) {
      df <- dec_obj$modules
      df$estimate <- df$block_estimate
      df$se <- df$block_se
      df$padj <- df$block_padj
      df$status <- df$decoherence_status
      contrast_txt <- dec_obj$global$contrast
    } else {
      if (cilp_obj$scope == "block_pairs") {
        df <- cilp_obj$results[cilp_obj$results$is_within, , drop = FALSE]
        df$module <- df$module_a
        df$size <- NA_integer_
      } else if (cilp_obj$scope == "blocks") {
        df <- cilp_obj$results
      } else {
        stop("type = 'blocks' requires scope = 'blocks'/'block_pairs' or a gensbm_decoherence object",
             call. = FALSE)
      }
      df$status <- df$direction
      contrast_txt <- cilp_obj$contrast
    }

    df <- df[order(df$estimate, decreasing = FALSE), , drop = FALSE]
    lbl <- if ("size" %in% names(df) && all(!is.na(df$size))) {
      sprintf("%s (n=%d)", df$module, df$size)
    } else {
      df$module
    }
    df$mod_label <- factor(lbl, levels = lbl)
    df$ci_lo <- df$estimate - 1.96 * df$se
    df$ci_hi <- df$estimate + 1.96 * df$se
    stars <- .sig_stars(df$padj)
    span <- diff(range(c(0, df$ci_lo, df$ci_hi), na.rm = TRUE))
    dx <- if (is.finite(span) && span > 0) 0.03 * span else 0.02
    df$lbl_x <- ifelse(df$estimate >= 0, df$ci_hi + dx, df$ci_lo - dx)
    df$lbl_hj <- ifelse(df$estimate >= 0, 0, 1)
    df$val_lbl <- sprintf("%+.3f%s", df$estimate, stars)
    df$status <- factor(df$status, levels = names(dir_pal))

    ttl <- if (is.null(title)) "Shift in the coherence of each block" else title
    sub_txt <- sprintf(
      "Contrast: %s | negative = decoherent, positive = hypercoherent (95%% interval)",
      contrast_txt
    )
    xl <- "Change in the mean product within the block (CILP estimate)"
    if (engine == "base") {
      n <- nrow(df)
      lg <- .present_levels(df$status, dir_pal)
      lg$title <- "Status"
      # ggplot draws the first factor level at the bottom; keep that order
      o <- n:1
      .base_lollipop(df$estimate[o], as.character(df$mod_label)[o],
                     col = dir_pal[as.character(df$status)][o], cex = 1.6,
                     text = df$val_lbl[o], lo = df$ci_lo[o], hi = df$ci_hi[o], xlab = xl,
                     title = ttl, subtitle = sub_txt, legends = list(lg), pad = c(0.22, 0.24))
      return(invisible(df))
    }

    mod_label <- estimate <- ci_lo <- ci_hi <- status <- lbl_x <- val_lbl <- NULL
    return(
      ggplot2::ggplot(df, ggplot2::aes(y = mod_label, colour = status)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#475569") +
        ggplot2::geom_errorbar(
          ggplot2::aes(xmin = ci_lo, xmax = ci_hi),
          width = 0.22, linewidth = 0.85, orientation = "y"
        ) +
        ggplot2::geom_point(
          ggplot2::aes(x = estimate, fill = status),
          size = 3.6, shape = 21, colour = "#0F172A", stroke = 0.6
        ) +
        ggplot2::geom_text(
          ggplot2::aes(x = lbl_x, label = val_lbl),
          hjust = df$lbl_hj, size = 3.0, colour = "#0F172A", show.legend = FALSE
        ) +
        ggplot2::scale_colour_manual(values = dir_pal, drop = TRUE, name = "CILP status") +
        ggplot2::scale_fill_manual(values = dir_pal, drop = TRUE, name = "CILP status") +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.22, 0.24))) +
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

  if (type == "matrix") {
    if (is.null(cilp_obj) || cilp_obj$scope != "block_pairs" || is.null(cilp_obj$estimate_matrix)) {
      stop("type = 'matrix' requires a gensbm_cilp object fitted with scope = 'block_pairs'",
           call. = FALSE)
    }
    est_m <- cilp_obj$estimate_matrix
    padj_m <- cilp_obj$padj_matrix
    mods <- rownames(est_m)
    nr <- nrow(est_m)
    nc <- ncol(est_m)
    tile_df <- data.frame(
      mod_a = factor(rep(mods, times = nc), levels = rev(mods)),
      mod_b = factor(rep(mods, each = nr), levels = mods),
      estimate = as.numeric(est_m),
      padj = as.numeric(padj_m),
      is_diag = as.vector(row(est_m) == col(est_m)),
      stringsAsFactors = FALSE
    )
    stars <- .sig_stars(tile_df$padj)
    tile_df$label <- sprintf("%+.2f%s", tile_df$estimate, stars)
    cap <- max(c(0.05, abs(tile_df$estimate)), na.rm = TRUE)
    ttl <- if (is.null(title)) "Shift in correlation within and between blocks" else title
    sub_txt <- sprintf(
      "%s | blue = higher mean product, red = lower",
      cilp_obj$contrast
    )
    if (engine == "base") {
      lab <- if (nr <= 18L) matrix(tile_df$label, nr, nc) else NULL
      .base_heatmap(est_m, .diverging_cols(), c(-cap, cap), labels = lab, title = ttl,
                    subtitle = sub_txt, xlab = "Module", ylab = "Module",
                    legend_title = "CILP estimate", box_diag = TRUE)
      return(invisible(tile_df))
    }

    mod_a <- mod_b <- estimate <- label <- NULL
    p <- ggplot2::ggplot(tile_df, ggplot2::aes(x = mod_b, y = mod_a, fill = estimate)) +
      ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.5)
    diag_df <- tile_df[tile_df$is_diag, , drop = FALSE]
    if (nrow(diag_df) > 0L) {
      p <- p + ggplot2::geom_tile(data = diag_df, fill = NA, colour = "#0F172A", linewidth = 0.85)
    }
    p <- p + .gg_fill_diverging(limits = c(-cap, cap), name = "CILP\nestimate")
    if (nr <= 18L) {
      p <- p + ggplot2::geom_text(ggplot2::aes(label = label), size = 2.9, colour = "#0F172A")
    }
    return(
      p + ggplot2::coord_equal() +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = "Module", y = "Module") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
          plot.title.position = "plot",
          plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
        )
    )
  }

  if (type == "edges") {
    ed_obj <- if (!is.null(dec_obj) && !is.null(dec_obj$cilp_edges)) dec_obj$cilp_edges else cilp_obj
    if (is.null(ed_obj) || !(ed_obj$scope %in% c("edges", "within_blocks"))) {
      stop("type = 'edges' requires scope = 'edges' or 'within_blocks'", call. = FALSE)
    }
    df <- ed_obj$results
    if (!is.null(block)) {
      b_chr <- paste0("M", block)
      if ("module" %in% names(df)) {
        df <- df[df$block %in% block | df$module %in% c(as.character(block), b_chr), , drop = FALSE]
      } else {
        df <- df[df$from_block %in% block | df$to_block %in% block, , drop = FALSE]
      }
    }
    ord <- order(df$padj, -abs(df$estimate))
    df$label <- ""
    if (top_n > 0L && nrow(df) > 0L) {
      pick <- utils::head(ord[df$direction[ord] != "stable"], min(top_n, nrow(df)))
      if (length(pick) == 0L) pick <- utils::head(ord, min(top_n, nrow(df)))
      df$label[pick] <- df$id[pick]
    }
    df$direction <- factor(df$direction, levels = names(dir_pal))
    ttl <- if (is.null(title)) "Shift of each pair against its mean product" else title
    sub_txt <- sprintf(
      "Contrast: %s | decoherent pairs: %d | hypercoherent pairs: %d",
      ed_obj$contrast, sum(df$direction == "decoherent"), sum(df$direction == "hypercoherent")
    )
    xl <- "Mean product over all samples"
    yl <- "CILP estimate (change in the product)"
    if (engine == "base") {
      lg <- .present_levels(df$direction, dir_pal)
      lg$title <- "Shift"
      .base_scatter(df$mean_product, df$estimate,
                    col = grDevices::adjustcolor(dir_pal[as.character(df$direction)], 0.8),
                    labels = df$label, xlab = xl, ylab = yl, title = ttl, subtitle = sub_txt,
                    hline = 0, vline = 0, legends = list(lg))
      return(invisible(df))
    }

    mean_product <- estimate <- direction <- label <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = mean_product, y = estimate, colour = direction)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#475569") +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "#64748B") +
      ggplot2::geom_point(size = 2.0, alpha = 0.8) +
      ggplot2::scale_colour_manual(values = dir_pal, drop = TRUE, name = "Edge shift") +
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
        size = 2.7, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE,
        colour = "#0F172A"
      )
    }
    return(p)
  }

  # type == "trajectory"
  if (is.null(cilp_obj) || is.null(cilp_obj$products)) {
    stop("type = 'trajectory' requires a gensbm_cilp object fitted with scope = 'blocks' or 'block_pairs'",
         call. = FALSE)
  }
  pmat <- cilp_obj$products
  res <- cilp_obj$results
  keep_ids <- if (cilp_obj$scope == "block_pairs") {
    res$id[res$is_within]
  } else {
    res$id
  }
  if (!is.null(block)) {
    b_nm <- c(as.character(block), paste0("M", block))
    keep_ids <- intersect(keep_ids, b_nm)
    if (length(keep_ids) == 0L) {
      stop("Requested block filter matched 0 modules", call. = FALSE)
    }
  } else if (length(keep_ids) > 6L) {
    keep_ids <- utils::head(keep_ids, 6L)
  }

  pred <- cilp_obj$predictor_values
  is_cat <- isTRUE(cilp_obj$predictor_categorical) || is.factor(pred) || is.character(pred)
  M <- ncol(pmat)

  df_list <- lapply(keep_ids, function(id_k) {
    ir <- match(id_k, res$id)
    stars <- .sig_stars(res$padj[ir])
    data.frame(
      module = id_k,
      facet_lbl = sprintf("%s (%+.2f%s)", id_k, res$estimate[ir], stars),
      predictor = pred,
      coherence = as.numeric(pmat[id_k, ]),
      stringsAsFactors = FALSE
    )
  })
  traj_df <- do.call(rbind, df_list)
  traj_df$facet_lbl <- factor(traj_df$facet_lbl, levels = unique(traj_df$facet_lbl))
  ttl <- if (is.null(title)) "Coherence of each module in each sample" else title
  sub_traj <- sprintf("Predictor: %s | y = mean product within the module in one sample",
                      cilp_obj$predictor_label)
  if (engine == "base") {
    lv <- levels(traj_df$facet_lbl)
    gr <- .base_grid(length(lv))
    op <- .base_panels_begin(gr[1L], gr[2L], ttl, sub_traj)
    on.exit(graphics::par(op), add = TRUE)
    box_cols <- c("#2E7D6F", "#DC2626", "#2563EB", "#D97706")
    for (fl in lv) {
      d <- traj_df[traj_df$facet_lbl == fl, , drop = FALSE]
      .base_par(mar = c(3.8, 4, 2, 1))
      yr <- grDevices::extendrange(d$coherence[is.finite(d$coherence)], f = 0.08)
      if (is_cat) {
        f <- if (is.factor(pred)) factor(d$predictor, levels = levels(pred)) else factor(d$predictor)
        k <- nlevels(f)
        .base_window(c(0.4, k + 0.6), yr, xlab = cilp_obj$predictor_label,
                     ylab = "Mean product", grid = "y", xaxt = FALSE)
        graphics::axis(1L, at = seq_len(k), labels = levels(f), tick = FALSE)
        graphics::abline(h = 0, lty = 3L, col = "#64748B")
        graphics::boxplot(d$coherence ~ f, add = TRUE, axes = FALSE, outline = FALSE,
                          boxwex = 0.55, col = grDevices::adjustcolor(rep(box_cols, length.out = k), 0.45),
                          border = "#334155", lwd = 0.9)
        graphics::points(jitter(as.integer(f), amount = 0.16), d$coherence, pch = 16L, cex = 0.6,
                         col = grDevices::adjustcolor("#0F172A", 0.55))
      } else {
        xv <- as.numeric(d$predictor)
        .base_window(grDevices::extendrange(xv, f = 0.05), yr, xlab = cilp_obj$predictor_label,
                     ylab = "Mean product")
        graphics::abline(h = 0, lty = 3L, col = "#64748B")
        graphics::points(xv, d$coherence, pch = 16L, cex = 0.7,
                         col = grDevices::adjustcolor("#334155", 0.5))
        fit <- stats::lm(d$coherence ~ xv)
        xs <- seq(min(xv, na.rm = TRUE), max(xv, na.rm = TRUE), length.out = 60L)
        pr <- stats::predict(fit, data.frame(xv = xs), interval = "confidence")
        graphics::polygon(c(xs, rev(xs)), c(pr[, "lwr"], rev(pr[, "upr"])),
                          col = grDevices::adjustcolor("#DC2626", 0.2), border = NA)
        graphics::lines(xs, pr[, "fit"], col = "#DC2626", lwd = 2)
      }
      .base_panel_label(fl)
    }
    .base_panels_title(ttl, sub_traj)
    return(invisible(traj_df))
  }

  predictor <- coherence <- NULL
  if (is_cat) {
    traj_df$predictor <- if (is.factor(pred)) {
      factor(traj_df$predictor, levels = levels(pred))
    } else {
      factor(traj_df$predictor)
    }
    p <- ggplot2::ggplot(traj_df, ggplot2::aes(x = predictor, y = coherence, fill = predictor)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "#64748B") +
      ggplot2::geom_boxplot(alpha = 0.45, outlier.shape = NA, width = 0.55) +
      ggplot2::geom_jitter(width = 0.16, size = 1.2, alpha = 0.55, colour = "#0F172A") +
      ggplot2::scale_fill_manual(
        values = rep(c("#2E7D6F", "#DC2626", "#2563EB", "#D97706"),
                     length.out = nlevels(traj_df$predictor)),
        guide = "none"
      )
  } else {
    p <- ggplot2::ggplot(traj_df, ggplot2::aes(x = predictor, y = coherence)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "#64748B") +
      ggplot2::geom_point(size = 1.4, alpha = 0.5, colour = "#334155") +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "#DC2626",
                           fill = "#FCA5A5", linewidth = 0.9)
  }

  p +
    ggplot2::facet_wrap(~ facet_lbl, scales = "free_y") +
    ggplot2::labs(
      title = ttl,
      subtitle = sub_traj,
      x = cilp_obj$predictor_label,
      y = "Mean product"
    ) +
    ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
    )
}

#' @rdname plot_cilp
#' @method plot gensbm_cilp
#' @export
plot.gensbm_cilp <- function(x, ...) {
  plot_cilp(x, ...)
}

#' @rdname plot_cilp
#' @method plot gensbm_decoherence
#' @export
plot.gensbm_decoherence <- function(x, ...) {
  plot_cilp(x, ...)
}
