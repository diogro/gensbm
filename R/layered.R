# Multilayer differential co-expression inference and rewiring attribution.

# Shrinkage partial correlations from sample-space residuals `R` (genes x
# samples, zero-mean rows when the design has an intercept).
.compute_pcor_matrix <- function(R) {
  if (requireNamespace("corpcor", quietly = TRUE)) {
    pcor_mat <- unclass(corpcor::pcor.shrink(t(R), verbose = FALSE))
  } else {
    cov_sh <- rgraphtool::shrinkage_covariance(R, target = "diagonal", center = FALSE)$cov
    prec <- solve(cov_sh)
    d_inv <- 1 / sqrt(pmax(diag(prec), 1e-12))
    pcor_mat <- -prec * tcrossprod(d_inv)
  }
  diag(pcor_mat) <- 0
  pcor_mat
}

.split_layered_inputs <- function(expr, condition = NULL, col_data = NULL,
                                  assay = NULL) {
  if (is.list(expr) && !is.data.frame(expr) &&
      !inherits(expr, "SummarizedExperiment") && !inherits(expr, "DGEList")) {
    if (length(expr) < 2L) {
      stop("expr list must contain at least 2 condition/cohort matrices", call. = FALSE)
    }
    layer_names <- names(expr)
    if (is.null(layer_names) || any(!nzchar(layer_names)) ||
        anyDuplicated(layer_names)) {
      layer_names <- paste0("layer_", seq_along(expr))
    }
    cd_list <- if (is.list(col_data) && !is.data.frame(col_data) &&
                   length(col_data) == length(expr)) {
      col_data
    } else {
      vector("list", length(expr))
    }
    out <- vector("list", length(expr))
    names(out) <- layer_names
    for (i in seq_along(expr)) {
      inp <- .extract_expr_input(expr[[i]], col_data = cd_list[[i]], assay = assay)
      if (ncol(inp$expr) < 3L) {
        stop(sprintf("Layer '%s' must have at least 3 samples", layer_names[i]),
             call. = FALSE)
      }
      out[[i]] <- inp
    }
    return(out)
  }

  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  cd <- inp$col_data
  M <- ncol(mat)

  if (is.null(condition)) {
    stop("condition must be provided when expr is a single matrix or container",
         call. = FALSE)
  }
  if (is.character(condition) && length(condition) == 1L &&
      !is.null(cd) && condition %in% names(cd)) {
    cond_vec <- cd[[condition]]
  } else if (length(condition) == M) {
    cond_vec <- condition
  } else {
    stop("condition must be a column name in col_data or a vector of length ncol(expr)",
         call. = FALSE)
  }
  if (anyNA(cond_vec)) {
    stop("condition must not contain missing values", call. = FALSE)
  }
  cond_fac <- factor(cond_vec)
  if (nlevels(cond_fac) < 2L) {
    stop("condition must have at least 2 distinct levels", call. = FALSE)
  }
  lvls <- levels(cond_fac)
  out <- vector("list", length(lvls))
  names(out) <- lvls
  for (i in seq_along(lvls)) {
    idx <- which(cond_fac == lvls[i])
    if (length(idx) < 3L) {
      stop(sprintf("Condition '%s' has %d samples; at least 3 are required",
                   lvls[i], length(idx)), call. = FALSE)
    }
    out[[i]] <- list(
      expr = mat[, idx, drop = FALSE],
      col_data = if (!is.null(cd)) cd[idx, , drop = FALSE] else NULL
    )
  }
  out
}

# Residualize one layer (see .residualize()); returns Z, R, E and df.
.project_layer_nuisance <- function(mat, design, col_data, transform) {
  if (is.null(design)) {
    return(.residualize(mat, design = NULL, transform = transform))
  }
  X <- .build_design_matrix(design, col_data, ncol(mat))
  # Drop constant zero-variance columns (except an intercept column) within a condition
  col_sd <- apply(X, 2L, stats::sd)
  is_int <- apply(X, 2L, function(col) all(abs(col - 1) < 1e-12))
  keep_cols <- is_int | (col_sd > 1e-12)
  if (any(is_int) && sum(is_int) > 1L) {
    first_int <- which(is_int)[1L]
    keep_cols[is_int] <- FALSE
    keep_cols[first_int] <- TRUE
  }
  X_clean <- X[, keep_cols, drop = FALSE]
  if (ncol(X_clean) == 0L) {
    return(.residualize(mat, design = NULL, transform = transform))
  }
  .residualize(mat, design = X_clean, transform = transform)
}

# Per-layer expression used for module eigengenes: design-residualized when
# available (graphs built before residual matrices were stored fall back to
# the raw layer matrix).
.layer_eigengene_matrix <- function(lg, l) {
  if (!is.null(lg$residual_matrices)) lg$residual_matrices[[l]] else lg$raw_matrices[[l]]
}

#' Build an aligned multilayer co-expression graph across conditions or cohorts
#'
#' Harmonizes shared genes across two or more conditions/cohorts, projects out
#' optional nuisance covariates per layer, estimates each condition's network
#' (`"pcor_shrink"`, `"shrink_cov"`, `"mdl_cov"`, or `"auto"`), and constructs
#' an aligned undirected multilayer `rgraphtool` graph with `"layer"` and
#' `"z_pcor"` edge attributes.
#'
#' @param expr Either a named list of expression matrices / `SummarizedExperiment`
#'   / `DGEList` objects (one per condition), or a single expression object
#'   split by `condition`.
#' @param condition When `expr` is a single object, a column name in `col_data`
#'   or a vector of length `ncol(expr)` with at least 2 levels.
#' @param col_data Sample metadata `data.frame` (or list of `data.frame`s when
#'   `expr` is a list).
#' @param design Optional nuisance formula or design matrix (or list thereof)
#'   projected out per condition via [project_fixed_effects()].
#' @param assay Optional assay name or index for `SummarizedExperiment` inputs.
#' @param method Per-layer network estimation method: `"pcor_shrink"` (default,
#'   gives dense aligned layers for cross-condition comparison), `"auto"`,
#'   `"mdl_cov"`, or `"shrink_cov"`.
#' @param density Target upper-triangle edge density per layer when using
#'   `"pcor_shrink"` (default `0.02`).
#' @param top_n Optional cap on shared genes ranked by mean across-layer
#'   residual variance.
#' @param transform Row scaling/transformation applied per layer: `"zscore"`
#'   (default), `"nonparanormal"`, or `"none"`.
#' @param fallback Logical; whether `"auto"` falls back on 0-edge collapse
#'   (default `TRUE`).
#' @param xdelta,xl1,refresh_every,merge_split,niter `PseudoNormal` options when
#'   using `"mdl_cov"` or `"shrink_cov"`.
#' @param nthreads Optional number of OpenMP/C++ threads.
#' @return An S3 object of class `"gensbm_layered_graph"`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lg <- build_layered_expression_graph(list(ctrl = e1, treat = e2), density = 0.2)
#' lg
build_layered_expression_graph <- function(expr, condition = NULL, col_data = NULL,
                                           design = NULL, assay = NULL,
                                           method = c("pcor_shrink", "auto", "mdl_cov", "shrink_cov"),
                                           density = 0.02, top_n = NULL,
                                           transform = c("zscore", "nonparanormal", "none"),
                                           fallback = TRUE,
                                           xdelta = 1e-3, xl1 = NULL,
                                           refresh_every = 3L, merge_split = TRUE,
                                           niter = 25L, nthreads = NULL) {
  method <- match.arg(method)
  transform <- match.arg(transform)

  layers_in <- .split_layered_inputs(
    expr, condition = condition, col_data = col_data, assay = assay
  )
  layer_names <- names(layers_in)
  C <- length(layers_in)

  # Harmonize shared genes across all layers
  rn_list <- lapply(layers_in, function(x) rownames(x$expr))
  if (all(vapply(rn_list, is.null, logical(1)))) {
    nrows <- vapply(layers_in, function(x) nrow(x$expr), integer(1))
    if (length(unique(nrows)) != 1L) {
      stop("Unnamed expression matrices across layers must have identical nrow()",
           call. = FALSE)
    }
    common_genes <- paste0("G", seq_len(nrows[1L]))
    for (l in seq_len(C)) {
      rownames(layers_in[[l]]$expr) <- common_genes
    }
  } else {
    if (any(vapply(rn_list, is.null, logical(1)))) {
      stop("Either all or none of the layer matrices must have rownames", call. = FALSE)
    }
    common_genes <- Reduce(intersect, rn_list)
  }
  if (length(common_genes) < 4L) {
    stop("At least 4 shared genes across all conditions are required", call. = FALSE)
  }

  design_list <- if (is.list(design) && !inherits(design, "formula") &&
                     length(design) == C) {
    design
  } else {
    replicate(C, design, simplify = FALSE)
  }

  raw_mats <- vector("list", C)
  z_list <- vector("list", C)
  r_list <- vector("list", C)
  e_list <- vector("list", C)
  df_vec <- integer(C)
  names(raw_mats) <- names(z_list) <- names(r_list) <- names(e_list) <-
    names(df_vec) <- layer_names

  for (l in seq_len(C)) {
    mat_l <- layers_in[[l]]$expr[common_genes, , drop = FALSE]
    .warn_if_count_like(mat_l, "build_layered_expression_graph")
    proj_l <- .project_layer_nuisance(
      mat_l, design = design_list[[l]], col_data = layers_in[[l]]$col_data,
      transform = transform
    )
    .check_zero_variance_rows(proj_l$E, rownames(mat_l),
                              what = sprintf("layer '%s'", layer_names[l]))
    raw_mats[[l]] <- mat_l
    z_list[[l]] <- proj_l$Z
    r_list[[l]] <- proj_l$R
    e_list[[l]] <- proj_l$E
    df_vec[l] <- proj_l$df
  }

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (top_n < length(common_genes)) {
      # Rank by residual variance on the original (untransformed) scale; the
      # scaled residuals all have unit variance.
      var_mat <- vapply(seq_len(C), function(l) {
        rowSums(e_list[[l]]^2) / df_vec[l]
      }, numeric(length(common_genes)))
      mean_var <- rowMeans(var_mat)
      sel <- common_genes[order(mean_var, decreasing = TRUE)[seq_len(top_n)]]
      common_genes <- sel
      for (l in seq_len(C)) {
        raw_mats[[l]] <- raw_mats[[l]][sel, , drop = FALSE]
        z_list[[l]] <- z_list[[l]][sel, , drop = FALSE]
        r_list[[l]] <- r_list[[l]][sel, , drop = FALSE]
        e_list[[l]] <- e_list[[l]][sel, , drop = FALSE]
      }
    }
  }

  N <- length(common_genes)
  if (!is.null(nthreads) && method %in% c("auto", "mdl_cov", "shrink_cov")) {
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }

  pcor_list <- vector("list", C)
  zmat_list <- vector("list", C)
  edge_chunks <- vector("list", C)
  key_list <- vector("list", C)
  zf_edge_list <- vector("list", C)
  used_methods <- character(C)

  for (l in seq_len(C)) {
    res_l <- list(Z = z_list[[l]], R = r_list[[l]], df = df_vec[l])
    pcor_l <- .compute_pcor_matrix(r_list[[l]])
    z_full_l <- atanh(pmin(pmax(pcor_l, -0.999), 0.999))
    pcor_list[[l]] <- pcor_l
    zmat_list[[l]] <- z_full_l

    m_l <- if (method == "auto") select_network_method(N, df_vec[l])$method else method
    rec_l <- NULL
    if (m_l %in% c("mdl_cov", "shrink_cov")) {
      rec_l <- .run_dynamics_fit(
        res_l, kind = m_l, nested = TRUE, xdelta = xdelta, xl1 = xl1,
        refresh_every = refresh_every, merge_split = merge_split,
        niter = niter, nsamples = 0L
      )
      if (method == "auto" && isTRUE(fallback)) {
        if (m_l == "mdl_cov" && nrow(rec_l$edges) == 0L) {
          message("gensbm: layer '", layer_names[l], "' mdl_cov returned 0 edges; falling back to 'shrink_cov'.")
          m_l <- "shrink_cov"
          rec_l <- .run_dynamics_fit(
            res_l, kind = "shrink_cov", nested = TRUE, xdelta = xdelta, xl1 = NULL,
            refresh_every = refresh_every, merge_split = merge_split,
            niter = niter, nsamples = 0L
          )
        }
        if (m_l == "shrink_cov" && nrow(rec_l$edges) == 0L) {
          message("gensbm: layer '", layer_names[l], "' shrink_cov returned 0 edges; falling back to 'pcor_shrink'.")
          m_l <- "pcor_shrink"
          rec_l <- NULL
        }
      }
    }
    used_methods[l] <- m_l

    if (m_l %in% c("mdl_cov", "shrink_cov") && nrow(rec_l$edges) > 0L) {
      u <- pmin(as.integer(rec_l$edges$from), as.integer(rec_l$edges$to))
      v <- pmax(as.integer(rec_l$edges$from), as.integer(rec_l$edges$to))
      w <- as.numeric(rec_l$edges$weight)
      zf <- z_full_l[cbind(u, v)]
    } else if (m_l == "pcor_shrink") {
      ut <- which(upper.tri(pcor_l))
      vals <- pcor_l[ut]
      k_keep <- max(1L, min(length(vals), as.integer(round(density * length(vals)))))
      ord <- order(abs(vals), decreasing = TRUE)[seq_len(k_keep)]
      rc <- arrayInd(ut[ord], dim(pcor_l))
      u <- as.integer(rc[, 1L])
      v <- as.integer(rc[, 2L])
      w <- as.numeric(vals[ord])
      zf <- atanh(pmin(pmax(w, -0.999), 0.999))
    } else {
      u <- integer(0)
      v <- integer(0)
      w <- numeric(0)
      zf <- numeric(0)
    }

    key_list[[l]] <- if (length(u) > 0L) paste(u, v, sep = "_") else character(0)
    zf_edge_list[[l]] <- zf
    edge_chunks[[l]] <- data.frame(
      from = u,
      to = v,
      from_gene = common_genes[u],
      to_gene = common_genes[v],
      layer = rep.int(as.integer(l), length(u)),
      layer_name = rep.int(layer_names[l], length(u)),
      weight = w,
      z_pcor = zf,
      stringsAsFactors = FALSE
    )
  }

  edges_df <- do.call(rbind, edge_chunks)
  rownames(edges_df) <- NULL

  g <- rgraphtool::graph_create(N, directed = FALSE)
  if (nrow(edges_df) > 0L) {
    rgraphtool::graph_add_edges(
      g,
      cbind(edges_df$from, edges_df$to),
      properties = list(
        layer = edges_df$layer,
        weight = edges_df$weight,
        z_pcor = edges_df$z_pcor
      )
    )
  }

  # Pairwise Jaccard & Fisher-z correlation across layers
  pw_jacc <- matrix(1, nrow = C, ncol = C, dimnames = list(layer_names, layer_names))
  pw_zcor <- matrix(1, nrow = C, ncol = C, dimnames = list(layer_names, layer_names))
  for (a in seq_len(C - 1L)) {
    for (b in (a + 1L):C) {
      ka <- key_list[[a]]
      kb <- key_list[[b]]
      inter <- intersect(ka, kb)
      uni <- union(ka, kb)
      jc <- if (length(uni) > 0L) length(inter) / length(uni) else 1
      pw_jacc[a, b] <- pw_jacc[b, a] <- jc
      if (length(inter) >= 3L) {
        za <- zf_edge_list[[a]][match(inter, ka)]
        zb <- zf_edge_list[[b]][match(inter, kb)]
        cc <- if (stats::sd(za) > 0 && stats::sd(zb) > 0) stats::cor(za, zb) else NA_real_
      } else {
        cc <- NA_real_
      }
      pw_zcor[a, b] <- pw_zcor[b, a] <- cc
    }
  }

  # Union edges with per-layer presence, weight, and Fisher-z partial correlation
  if (nrow(edges_df) > 0L) {
    pair_key <- paste(edges_df$from, edges_df$to, sep = "_")
    keep_u <- !duplicated(pair_key)
    u_from <- edges_df$from[keep_u]
    u_to <- edges_df$to[keep_u]
    u_keys <- pair_key[keep_u]
    U <- length(u_keys)
    pres_mat <- matrix(FALSE, nrow = U, ncol = C, dimnames = list(NULL, layer_names))
    w_mat <- matrix(0, nrow = U, ncol = C, dimnames = list(NULL, layer_names))
    z_mat <- matrix(0, nrow = U, ncol = C, dimnames = list(NULL, layer_names))
    for (l in seq_len(C)) {
      m_idx <- match(u_keys, key_list[[l]])
      hit <- !is.na(m_idx)
      pres_mat[, l] <- hit
      z_mat[, l] <- zmat_list[[l]][cbind(u_from, u_to)]
      if (any(hit)) {
        w_mat[hit, l] <- edge_chunks[[l]]$weight[m_idx[hit]]
      }
      if (used_methods[l] == "pcor_shrink" && any(!hit)) {
        w_mat[!hit, l] <- pcor_list[[l]][cbind(u_from[!hit], u_to[!hit])]
      }
    }
    union_edges <- list(
      from = u_from,
      to = u_to,
      from_gene = common_genes[u_from],
      to_gene = common_genes[u_to],
      present = pres_mat,
      weight = w_mat,
      z = z_mat
    )
  } else {
    union_edges <- list(
      from = integer(0),
      to = integer(0),
      from_gene = character(0),
      to_gene = character(0),
      present = matrix(FALSE, nrow = 0L, ncol = C, dimnames = list(NULL, layer_names)),
      weight = matrix(0, nrow = 0L, ncol = C, dimnames = list(NULL, layer_names)),
      z = matrix(0, nrow = 0L, ncol = C, dimnames = list(NULL, layer_names))
    )
  }

  layer_stats <- data.frame(
    layer = seq_len(C),
    layer_name = layer_names,
    n_samples = vapply(raw_mats, ncol, integer(1)),
    df_resid = as.integer(df_vec),
    method = used_methods,
    n_edges = vapply(edge_chunks, nrow, integer(1)),
    stringsAsFactors = FALSE
  )

  structure(
    list(
      graph = g,
      genes = common_genes,
      n_genes = N,
      n_layers = C,
      layer_names = layer_names,
      edges = edges_df,
      union_edges = union_edges,
      layer_stats = layer_stats,
      pairwise_jaccard = pw_jacc,
      pairwise_z_cor = pw_zcor,
      residuals = z_list,
      residual_matrices = e_list,
      raw_matrices = raw_mats
    ),
    class = "gensbm_layered_graph"
  )
}

#' @noRd
#' @export
print.gensbm_layered_graph <- function(x, ...) {
  cat(sprintf(
    "<gensbm_layered_graph: %d genes, %d layers (%s), %d total edges (%d unique pairs)>\n",
    x$n_genes, x$n_layers, paste(x$layer_names, collapse = ", "),
    nrow(x$edges), length(x$union_edges$from)
  ))
  print(x$layer_stats, row.names = FALSE)
  invisible(x)
}

#' Compare conserved vs. rewired layered co-expression models
#'
#' Tests whether co-expression across conditions/cohorts is best explained by a
#' conserved block affinity structure (`edge_covariates`, `pp_edge_covariates`)
#' or by condition-specific rewiring (`independent_layers`,
#' `pp_independent_layers`), using [rgraphtool::compare_layered_models()].
#'
#' @param network A `"gensbm_layered_network"`, `"gensbm_layered_graph"`, or raw
#'   expression input accepted by [build_layered_expression_graph()].
#' @param condition,col_data,design,assay Passed to
#'   [build_layered_expression_graph()] when `network` is raw expression data.
#' @param blocks Candidate model scope when `models = NULL`: `"auto"` (compares
#'   both general layered SBMs and assortative layered planted-partition models),
#'   `"general"`, or `"modular"`.
#' @param models Optional character vector overriding `blocks` (subset of valid
#'   models in [rgraphtool::compare_layered_models()]).
#' @param nested Logical; whether layered SBMs should be hierarchical
#'   (`TRUE`, default) or flat (`FALSE`).
#' @param weighted Logical; whether to include `"z_pcor"` edge weights
#'   (default `TRUE`).
#' @param types,params Edge covariate specification passed to `rgraphtool`.
#' @param degree_corrected,degree_prior Degree sequence options.
#' @param method Comparison criterion: `"map"` (description length) or
#'   `"posterior"` (marginal likelihood via `model_evidence()`).
#' @param evidence_method Evidence estimator when `method = "posterior"`.
#' @param nruns,nsamples,thin,burnin,mle,B_min,B_max,refine,nthreads Passed to
#'   [rgraphtool::compare_layered_models()].
#' @param ... Additional arguments forwarded to [build_layered_expression_graph()]
#'   when `network` is raw expression data.
#' @return An S3 object of class `"gensbm_condition_comparison"`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' cmp <- compare_condition_networks(list(ctrl = e1, treat = e2), density = 0.25)
#' cmp
compare_condition_networks <- function(network,
                                       condition = NULL,
                                       col_data = NULL,
                                       design = NULL,
                                       assay = NULL,
                                       blocks = c("auto", "general", "modular"),
                                       models = NULL,
                                       nested = TRUE,
                                       weighted = TRUE,
                                       types = "real-normal",
                                       params = "microcanonical",
                                       degree_corrected = TRUE,
                                       degree_prior = c("distributed", "uniform"),
                                       method = c("map", "posterior"),
                                       evidence_method = c("variational", "importance"),
                                       nruns = 1L,
                                       nsamples = 200L,
                                       thin = 5L,
                                       burnin = NULL,
                                       mle = TRUE,
                                       B_min = 1L,
                                       B_max = Inf,
                                       refine = TRUE,
                                       nthreads = NULL,
                                       ...) {
  blocks <- match.arg(blocks)
  degree_prior <- match.arg(degree_prior)
  method <- match.arg(method)
  evidence_method <- match.arg(evidence_method)

  if (inherits(network, "gensbm_layered_network")) {
    lg <- network$layered_graph
  } else if (inherits(network, "gensbm_layered_graph")) {
    lg <- network
  } else {
    lg <- build_layered_expression_graph(
      network, condition = condition, col_data = col_data,
      design = design, assay = assay, nthreads = nthreads, ...
    )
  }

  if (rgraphtool::graph_num_edges(lg$graph) == 0L) {
    stop("Layered graph contains 0 edges; cannot compare layered models", call. = FALSE)
  }

  if (is.null(models)) {
    models <- switch(
      blocks,
      general = c("edge_covariates", "independent_layers"),
      modular = c("pp_edge_covariates", "pp_independent_layers"),
      auto = c("edge_covariates", "independent_layers",
               "pp_edge_covariates", "pp_independent_layers")
    )
  }

  cmp <- rgraphtool::compare_layered_models(
    lg$graph,
    layers = "layer",
    models = models,
    nested = isTRUE(nested),
    degree_corrected = isTRUE(degree_corrected),
    degree_prior = degree_prior,
    method = method,
    evidence_method = evidence_method,
    nruns = as.integer(nruns),
    nsamples = as.integer(nsamples),
    thin = as.integer(thin),
    burnin = burnin,
    mle = isTRUE(mle),
    B_min = B_min,
    B_max = B_max,
    refine = isTRUE(refine),
    weights = if (isTRUE(weighted)) "z_pcor" else NULL,
    types = if (isTRUE(weighted)) types else NULL,
    params = params,
    nthreads = nthreads
  )

  tab <- cmp$summary
  indep_rows <- isTRUE_vec(tab$independent)
  cons_rows <- !indep_rows
  lbf_rw <- if (any(indep_rows) && any(cons_rows)) {
    min(tab$neg_log_evidence[cons_rows]) - min(tab$neg_log_evidence[indep_rows])
  } else {
    NA_real_
  }
  post_rw <- if (any(indep_rows)) sum(tab$posterior_weight[indep_rows]) else 0
  is_rw <- isTRUE(tab$independent[1L]) && (is.na(lbf_rw) || lbf_rw > 0)

  structure(
    list(
      summary = tab,
      best_model = cmp$best_model,
      best_state = cmp$best_state,
      states = cmp$states,
      log_bayes_factors = cmp$log_bayes_factors,
      log_bf_rewired_vs_conserved = lbf_rw,
      posterior_rewired = post_rw,
      is_rewired = is_rw,
      layer_names = lg$layer_names,
      n_layers = lg$n_layers,
      nested = isTRUE(nested),
      weighted = isTRUE(weighted),
      method = method,
      evidence_method = if (method == "posterior") evidence_method else NULL,
      layered_graph = lg
    ),
    class = "gensbm_condition_comparison"
  )
}

isTRUE_vec <- function(x) {
  !is.na(x) & as.logical(x)
}

#' @noRd
#' @export
print.gensbm_condition_comparison <- function(x, ...) {
  cat(sprintf(
    "<gensbm_condition_comparison (%s, %d layers [%s], %s%s)>\n",
    if (x$nested) "nested" else "flat",
    x$n_layers,
    paste(x$layer_names, collapse = ", "),
    if (x$method == "posterior") paste0("posterior/", x$evidence_method) else "MAP",
    if (isTRUE(x$weighted)) ", weighted" else ", unweighted"
  ))
  cols <- if (x$method == "posterior") {
    c("model", "independent", "B", "description_length", "posterior_entropy",
      "neg_log_evidence", "delta", "posterior_weight")
  } else {
    c("model", "independent", "B", "description_length", "delta", "posterior_weight")
  }
  out <- x$summary[, intersect(cols, names(x$summary)), drop = FALSE]
  for (col in intersect(c("description_length", "posterior_entropy",
                          "neg_log_evidence", "delta"), names(out))) {
    out[[col]] <- round(out[[col]], 3)
  }
  out$posterior_weight <- signif(out$posterior_weight, 3)
  print(out, row.names = FALSE)
  verdict <- if (isTRUE(x$is_rewired)) {
    sprintf("Verdict: condition-specific rewiring supported (best = %s, logBF_rewired = %.3f)",
            x$best_model, x$log_bf_rewired_vs_conserved)
  } else if (!is.na(x$log_bf_rewired_vs_conserved)) {
    sprintf("Verdict: conserved co-expression supported (best = %s, logBF_rewired = %.3f)",
            x$best_model, x$log_bf_rewired_vs_conserved)
  } else {
    sprintf("Best model: %s", x$best_model)
  }
  cat(verdict, "\n", sep = "")
  invisible(x)
}

#' Fit a joint layered co-expression network across conditions or cohorts
#'
#' Builds or takes a [build_layered_expression_graph()] and fits a joint
#' multilayer stochastic block model (`"general"`, `"modular"`, or `"auto"`),
#' optionally comparing conserved vs. rewired dynamics via
#' [compare_condition_networks()].
#'
#' @param expr A `"gensbm_layered_graph"` or expression data accepted by
#'   [build_layered_expression_graph()].
#' @param condition,col_data,design,assay,method,density,top_n,transform Passed
#'   to [build_layered_expression_graph()] when `expr` is not already a
#'   `"gensbm_layered_graph"`.
#' @param blocks Community block structure: `"auto"` (default, compares general
#'   and modular layered models), `"general"` (layered weighted SBM), or
#'   `"modular"` (layered weighted planted-partition).
#' @param layers_mode Layer coupling mode: `"auto"` (default, tests conserved vs.
#'   rewired via [compare_condition_networks()]), `"conserved"`
#'   (`independent = FALSE`), or `"independent"` (`independent = TRUE`).
#' @param nested Logical; whether general layered SBMs are hierarchical
#'   (`TRUE`, default) or flat (`FALSE`).
#' @param comparison_method Criterion (`"map"` or `"posterior"`) when `blocks`
#'   or `layers_mode` is `"auto"`.
#' @param weighted,degree_corrected,degree_prior Model fitting options passed to
#'   `rgraphtool`.
#' @param nthreads Optional number of OpenMP/C++ threads.
#' @param min_module_size Minimum module size for per-layer
#'   [module_eigengenes()] calculation (default `2L`).
#' @param polish Optional post-fit SBM refinement via [polish_network()]:
#'   `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or `"restarts"`.
#' @param polish_args Optional named list of arguments forwarded to
#'   [polish_network()].
#' @param ... Additional arguments forwarded to [build_layered_expression_graph()]
#'   or [compare_condition_networks()].
#' @return An S3 object of class `"gensbm_layered_network"`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
#' lnet
fit_layered_expression_network <- function(expr, condition = NULL, col_data = NULL,
                                           design = NULL, assay = NULL,
                                           method = c("pcor_shrink", "auto", "mdl_cov", "shrink_cov"),
                                           blocks = c("auto", "general", "modular"),
                                           layers_mode = c("auto", "independent", "conserved"),
                                           nested = TRUE,
                                           comparison_method = c("map", "posterior"),
                                           weighted = TRUE,
                                           degree_corrected = TRUE,
                                           degree_prior = c("distributed", "uniform"),
                                           density = 0.02, top_n = NULL,
                                           transform = c("zscore", "nonparanormal", "none"),
                                           nthreads = NULL, min_module_size = 2L,
                                           polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
                                           polish_args = list(),
                                           ...) {
  method <- match.arg(method)
  blocks <- match.arg(blocks)
  layers_mode <- match.arg(layers_mode)
  comparison_method <- match.arg(comparison_method)
  degree_prior <- match.arg(degree_prior)
  transform <- match.arg(transform)
  polish <- match.arg(polish)

  if (inherits(expr, "gensbm_layered_graph")) {
    lg <- expr
  } else {
    lg <- build_layered_expression_graph(
      expr, condition = condition, col_data = col_data,
      design = design, assay = assay, method = method,
      density = density, top_n = top_n, transform = transform,
      nthreads = nthreads, ...
    )
  }

  cmp <- NULL
  if (blocks == "auto" || layers_mode == "auto") {
    cand_models <- if (blocks == "general" && layers_mode == "auto") {
      c("edge_covariates", "independent_layers")
    } else if (blocks == "modular" && layers_mode == "auto") {
      c("pp_edge_covariates", "pp_independent_layers")
    } else if (blocks == "auto" && layers_mode == "auto") {
      c("edge_covariates", "independent_layers",
        "pp_edge_covariates", "pp_independent_layers")
    } else if (blocks == "auto" && layers_mode == "conserved") {
      c("edge_covariates", "pp_edge_covariates")
    } else {
      c("independent_layers", "pp_independent_layers")
    }

    cmp <- compare_condition_networks(
      lg, models = cand_models, nested = nested, weighted = weighted,
      degree_corrected = degree_corrected, degree_prior = degree_prior,
      method = comparison_method, nthreads = nthreads
    )
    fit_state <- cmp$best_state
    used_model <- cmp$best_model
    entropy <- cmp$summary$description_length[1L]
    is_rw <- cmp$is_rewired
  } else {
    indep <- (layers_mode == "independent")
    w_arg <- if (isTRUE(weighted)) "z_pcor" else NULL
    t_arg <- if (isTRUE(weighted)) "real-normal" else NULL

    if (blocks == "modular") {
      fit_state <- rgraphtool::minimize_pp_blockmodel_dl(
        lg$graph, uniform = FALSE, degree_corrected = isTRUE(degree_corrected),
        degree_prior = degree_prior, weights = w_arg, types = t_arg,
        layers = "layer", independent = indep
      )
      used_model <- if (indep) "pp_independent_layers" else "pp_edge_covariates"
      entropy <- fit_state$fit$description_length
    } else if (isTRUE(nested)) {
      fit_state <- rgraphtool::minimize_nested_layered_blockmodel_dl(
        lg$graph, layers = "layer", independent = indep,
        degree_corrected = isTRUE(degree_corrected), degree_prior = degree_prior,
        weights = w_arg, types = t_arg, nthreads = nthreads
      )
      used_model <- if (indep) "independent_layers" else "edge_covariates"
      entropy <- fit_state$fit$description_length
    } else {
      fit_state <- rgraphtool::minimize_layered_blockmodel_dl(
        lg$graph, layers = "layer", independent = indep,
        degree_corrected = isTRUE(degree_corrected), degree_prior = degree_prior,
        weights = w_arg, types = t_arg, nthreads = nthreads
      )
      used_model <- if (indep) "independent_layers" else "edge_covariates"
      entropy <- fit_state$fit$description_length
    }
    is_rw <- indep
  }

  if (inherits(fit_state, "rgraphtool_nested_layered_block_state")) {
    block_vec <- as.integer(rgraphtool::nested_project(fit_state, level = 0L))
    blocks_l1 <- if (length(fit_state$levels) >= 2L) {
      as.integer(rgraphtool::nested_project(fit_state, level = 1L))
    } else {
      NULL
    }
  } else {
    block_vec <- as.integer(fit_state$blocks)
    blocks_l1 <- NULL
  }

  me_list <- vector("list", lg$n_layers)
  names(me_list) <- lg$layer_names
  for (l in seq_len(lg$n_layers)) {
    me_list[[l]] <- module_eigengenes(
      .layer_eigengene_matrix(lg, l), block_vec, min_size = min_module_size
    )
  }

  out <- structure(
    list(
      block_structure = blocks,
      model = used_model,
      layers_mode = layers_mode,
      is_rewired = is_rw,
      layer_names = lg$layer_names,
      n_layers = lg$n_layers,
      n_genes = lg$n_genes,
      genes = lg$genes,
      blocks = block_vec,
      blocks_l1 = blocks_l1,
      graph = lg$graph,
      edges = lg$edges,
      union_edges = lg$union_edges,
      layer_stats = lg$layer_stats,
      state = fit_state,
      entropy = entropy,
      comparison = cmp,
      eigengenes = me_list,
      layered_graph = lg
    ),
    class = "gensbm_layered_network"
  )
  if (polish != "none") {
    out <- do.call(
      polish_network,
      c(list(network = out, method = polish, min_module_size = min_module_size,
             nthreads = nthreads), polish_args)
    )
  }
  out
}

#' @noRd
#' @export
print.gensbm_layered_network <- function(x, ...) {
  b0 <- length(unique(x$blocks))
  b1_txt <- if (!is.null(x$blocks_l1)) {
    sprintf(", B1 = %d", length(unique(x$blocks_l1)))
  } else {
    ""
  }
  rw_txt <- if (isTRUE(x$is_rewired)) "rewired" else "conserved"
  pol_txt <- if (!is.null(x$polish)) {
    sprintf(" [polished: %s, dS = %.2f]", x$polish$method, x$polish$dS)
  } else {
    ""
  }
  cat(sprintf(
    "<gensbm_layered_network (%s, %s): %d genes, %d layers [%s], B0 = %d%s, DL = %.2f%s>\n",
    x$model, rw_txt, x$n_genes, x$n_layers, paste(x$layer_names, collapse = ", "),
    b0, b1_txt, x$entropy, pol_txt
  ))
  invisible(x)
}

.extract_layered_context <- function(network, blocks = NULL, level = 0L) {
  if (inherits(network, "gensbm_layered_network")) {
    lg <- network$layered_graph
    b_vec <- if (is.null(blocks)) {
      .resolve_block_vector(network, level = level)
    } else {
      .resolve_block_vector(blocks, level = level)
    }
  } else if (inherits(network, "gensbm_layered_graph")) {
    lg <- network
    if (is.null(blocks)) {
      stop("blocks must be provided when network is a gensbm_layered_graph",
           call. = FALSE)
    }
    b_vec <- .resolve_block_vector(blocks, level = level)
  } else {
    stop("network must be a gensbm_layered_network or gensbm_layered_graph",
         call. = FALSE)
  }
  if (length(b_vec) != lg$n_genes) {
    stop("blocks length must match n_genes", call. = FALSE)
  }
  list(lg = lg, blocks = b_vec)
}

#' Summarize per-module co-expression rewiring across conditions
#'
#' Computes per-module cross-condition internal edge Jaccard overlap, shared
#' partial-correlation consistency, and per-layer internal density, mean weight,
#' and intramodular edge fraction.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @return A `data.frame` ordered from most rewired (lowest `mean_jaccard`,
#'   highest `max_delta_z`) to most conserved. Blocks with no within-block
#'   edges in any layer have `mean_jaccard = NA` (undefined) and sort last.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
#' module_rewiring(lnet)
module_rewiring <- function(network, blocks = NULL, level = 0L) {
  ctx <- .extract_layered_context(network, blocks = blocks, level = level)
  lg <- ctx$lg
  b_vec <- ctx$blocks
  C <- lg$n_layers
  lnames <- lg$layer_names

  tab <- table(b_vec)
  kept <- sort(as.integer(names(tab)[tab >= 2L]))
  if (length(kept) == 0L) {
    return(data.frame(
      block = integer(0), size = integer(0),
      mean_jaccard = numeric(0), mean_z_cor = numeric(0),
      max_delta_density = numeric(0), max_delta_z = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  ue <- lg$union_edges
  u_blk <- if (length(ue$from) > 0L) b_vec[ue$from] else integer(0)
  v_blk <- if (length(ue$to) > 0L) b_vec[ue$to] else integer(0)
  edges_df <- lg$edges

  rows <- vector("list", length(kept))
  for (i in seq_along(kept)) {
    b <- kept[i]
    n_b <- as.integer(tab[[as.character(b)]])
    max_pairs <- n_b * (n_b - 1L) / 2
    in_ue <- which((u_blk == b) & (v_blk == b))

    n_e <- integer(C)
    dens <- numeric(C)
    mean_z <- numeric(C)
    in_frac <- numeric(C)

    for (l in seq_len(C)) {
      pres_l <- if (length(in_ue) > 0L) ue$present[in_ue, l] else logical(0)
      n_e[l] <- sum(pres_l)
      dens[l] <- n_e[l] / max_pairs
      mean_z[l] <- if (length(in_ue) > 0L) mean(ue$z[in_ue, l]) else 0

      if (nrow(edges_df) > 0L) {
        el <- edges_df[edges_df$layer == l, , drop = FALSE]
        bu <- b_vec[el$from]
        bv <- b_vec[el$to]
        inc <- (bu == b) | (bv == b)
        n_inc <- sum(inc)
        n_int <- sum((bu == b) & (bv == b))
        in_frac[l] <- if (n_inc > 0L) n_int / n_inc else 0
      } else {
        in_frac[l] <- 0
      }
    }

    jacc <- numeric(0)
    zcor <- numeric(0)
    for (a in seq_len(C - 1L)) {
      for (c_idx in (a + 1L):C) {
        # A block with no within-block edges in either layer has an undefined
        # (0/0) Jaccard index: report NA rather than "fully conserved".
        if (length(in_ue) == 0L) {
          jacc <- c(jacc, NA_real_)
          next
        }
        pa <- ue$present[in_ue, a]
        pb <- ue$present[in_ue, c_idx]
        uni <- sum(pa | pb)
        jacc <- c(jacc, if (uni > 0L) sum(pa & pb) / uni else NA_real_)
        if (length(in_ue) >= 3L && any(pa | pb)) {
          idx_sub <- in_ue[pa | pb]
          if (length(idx_sub) >= 3L) {
            za <- ue$z[idx_sub, a]
            zb <- ue$z[idx_sub, c_idx]
            if (stats::sd(za) > 0 && stats::sd(zb) > 0) {
              zcor <- c(zcor, stats::cor(za, zb))
            }
          }
        }
      }
    }

    row <- data.frame(
      block = b,
      size = n_b,
      mean_jaccard = if (any(is.finite(jacc))) mean(jacc, na.rm = TRUE) else NA_real_,
      mean_z_cor = if (length(zcor) > 0L) mean(zcor) else NA_real_,
      max_delta_density = max(dens) - min(dens),
      max_delta_z = max(mean_z) - min(mean_z),
      stringsAsFactors = FALSE
    )
    for (l in seq_len(C)) {
      nm <- make.names(lnames[l])
      row[[paste0("edges_", nm)]] <- n_e[l]
      row[[paste0("density_", nm)]] <- dens[l]
      row[[paste0("mean_z_", nm)]] <- mean_z[l]
      row[[paste0("in_frac_", nm)]] <- in_frac[l]
    }
    rows[[i]] <- row
  }

  df <- do.call(rbind, rows)
  ord <- order(df$mean_jaccard, -df$max_delta_z, df$block)
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL
  df
}

.resolve_two_layers <- function(lg, layers) {
  lnames <- lg$layer_names
  if (is.null(layers)) {
    idx <- c(1L, 2L)
  } else {
    if (length(layers) != 2L) {
      stop("layers must specify exactly 2 layers to compare", call. = FALSE)
    }
    if (is.character(layers)) {
      idx <- match(layers, lnames)
      if (anyNA(idx)) {
        stop("Unknown layer name(s): ",
             paste(layers[is.na(idx)], collapse = ", "), call. = FALSE)
      }
    } else {
      idx <- as.integer(layers)
      if (anyNA(idx) || any(idx < 1L | idx > lg$n_layers)) {
        stop("Layer indices out of range", call. = FALSE)
      }
    }
  }
  idx
}

#' Identify differential hub genes between two conditions
#'
#' Computes intramodular and total connectivity ([hub_genes()]) separately in
#' two layers and ranks genes by the shift in intramodular hub strength
#' `delta_k_in = k_in_b - k_in_a`.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param layers Optional length-2 character or integer vector selecting the two
#'   layers to compare (defaults to the first two layers).
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param top_n Optional maximum number of top differential hubs to return.
#' @return A `data.frame` sorted by `abs(delta_k_in)` and `abs(delta_k_total)`
#'   descending.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
#' differential_hubs(lnet, top_n = 5L)
differential_hubs <- function(network, layers = NULL, blocks = NULL,
                              level = 0L, top_n = NULL) {
  ctx <- .extract_layered_context(network, blocks = blocks, level = level)
  lg <- ctx$lg
  b_vec <- ctx$blocks
  idx <- .resolve_two_layers(lg, layers)
  ia <- idx[1L]
  ib <- idx[2L]
  la <- lg$layer_names[ia]
  lb <- lg$layer_names[ib]

  ed_a <- lg$edges[lg$edges$layer == ia, c("from", "to", "weight"), drop = FALSE]
  ed_b <- lg$edges[lg$edges$layer == ib, c("from", "to", "weight"), drop = FALSE]
  ha <- hub_genes(ed_a, blocks = b_vec)
  hb <- hub_genes(ed_b, blocks = b_vec)

  # hub_genes uses G1..GN when passed edge data.frame; align by vertex order
  ord_a <- match(paste0("G", seq_len(lg$n_genes)), ha$gene)
  ord_b <- match(paste0("G", seq_len(lg$n_genes)), hb$gene)
  ha <- ha[ord_a, , drop = FALSE]
  hb <- hb[ord_b, , drop = FALSE]

  df <- data.frame(
    gene = lg$genes,
    block = b_vec,
    k_in_a = ha$k_in,
    k_in_b = hb$k_in,
    delta_k_in = hb$k_in - ha$k_in,
    k_total_a = ha$k_total,
    k_total_b = hb$k_total,
    delta_k_total = hb$k_total - ha$k_total,
    deg_in_a = ha$deg_in,
    deg_in_b = hb$deg_in,
    deg_total_a = ha$deg_total,
    deg_total_b = hb$deg_total,
    layer_a = rep.int(la, lg$n_genes),
    layer_b = rep.int(lb, lg$n_genes),
    stringsAsFactors = FALSE
  )
  df <- df[order(-abs(df$delta_k_in), -abs(df$delta_k_total), df$gene), , drop = FALSE]
  rownames(df) <- NULL

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (top_n < 1L) stop("top_n must be >= 1", call. = FALSE)
    df <- df[seq_len(min(nrow(df), top_n)), , drop = FALSE]
    rownames(df) <- NULL
  }
  df
}

#' Test for differential partial correlations per edge between two conditions
#'
#' Evaluates a two-sample Fisher-z test across every edge present in at least
#' one of the two compared layers, adjusting p-values via Benjamini-Hochberg
#' FDR and classifying edges as `"gained"`, `"lost"`, `"sign_flipped"`,
#' `"rewired"`, or `"conserved"`.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param layers Optional length-2 character or integer vector selecting the two
#'   layers to compare (defaults to the first two layers).
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param padj_threshold BH FDR cutoff separating `"rewired"`/`"sign_flipped"`
#'   from `"conserved"` edges (default `0.05`).
#' @return A `data.frame` sorted by `padj` ascending and `abs(delta_z)`
#'   descending.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
#'                                            n_samples = M, burnin = 80L,
#'                                            mode = "equilibrium")
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
#' head(differential_edges(lnet))
differential_edges <- function(network, layers = NULL, blocks = NULL,
                               level = 0L, padj_threshold = 0.05) {
  if (inherits(network, "gensbm_layered_network")) {
    lg <- network$layered_graph
    b_vec <- if (is.null(blocks)) {
      .resolve_block_vector(network, level = level)
    } else {
      .resolve_block_vector(blocks, level = level)
    }
  } else if (inherits(network, "gensbm_layered_graph")) {
    lg <- network
    b_vec <- if (is.null(blocks)) NULL else .resolve_block_vector(blocks, level = level)
  } else {
    stop("network must be a gensbm_layered_network or gensbm_layered_graph",
         call. = FALSE)
  }

  idx <- .resolve_two_layers(lg, layers)
  ia <- idx[1L]
  ib <- idx[2L]
  la <- lg$layer_names[ia]
  lb <- lg$layer_names[ib]

  ue <- lg$union_edges
  if (length(ue$from) == 0L) {
    return(data.frame(
      from = integer(0), to = integer(0),
      from_gene = character(0), to_gene = character(0),
      present_a = logical(0), present_b = logical(0),
      weight_a = numeric(0), weight_b = numeric(0),
      z_a = numeric(0), z_b = numeric(0), delta_z = numeric(0),
      z_stat = numeric(0), pvalue = numeric(0), padj = numeric(0),
      status = character(0), same_block = logical(0),
      layer_a = character(0), layer_b = character(0),
      stringsAsFactors = FALSE
    ))
  }

  pres_a <- ue$present[, ia]
  pres_b <- ue$present[, ib]
  keep <- pres_a | pres_b
  if (!any(keep)) {
    return(data.frame(
      from = integer(0), to = integer(0),
      from_gene = character(0), to_gene = character(0),
      present_a = logical(0), present_b = logical(0),
      weight_a = numeric(0), weight_b = numeric(0),
      z_a = numeric(0), z_b = numeric(0), delta_z = numeric(0),
      z_stat = numeric(0), pvalue = numeric(0), padj = numeric(0),
      status = character(0), same_block = logical(0),
      layer_a = character(0), layer_b = character(0),
      stringsAsFactors = FALSE
    ))
  }

  df_a <- lg$layer_stats$df_resid[ia]
  df_b <- lg$layer_stats$df_resid[ib]
  se <- sqrt(1 / max(1, df_a - 3) + 1 / max(1, df_b - 3))

  za <- ue$z[keep, ia]
  zb <- ue$z[keep, ib]
  dz <- zb - za
  z_stat <- dz / se
  pval <- 2 * stats::pnorm(abs(z_stat), lower.tail = FALSE)
  padj <- stats::p.adjust(pval, method = "BH")

  pa <- pres_a[keep]
  pb <- pres_b[keep]
  status <- rep.int("conserved", length(dz))
  status[!pa & pb] <- "gained"
  status[pa & !pb] <- "lost"
  both_sig <- pa & pb & (padj <= padj_threshold)
  flipped <- both_sig & ((za * zb) < 0)
  status[flipped] <- "sign_flipped"
  status[both_sig & !flipped] <- "rewired"

  u_keep <- ue$from[keep]
  v_keep <- ue$to[keep]
  same_blk <- if (!is.null(b_vec)) (b_vec[u_keep] == b_vec[v_keep]) else rep(NA, length(u_keep))

  df <- data.frame(
    from = u_keep,
    to = v_keep,
    from_gene = ue$from_gene[keep],
    to_gene = ue$to_gene[keep],
    present_a = pa,
    present_b = pb,
    weight_a = ue$weight[keep, ia],
    weight_b = ue$weight[keep, ib],
    z_a = za,
    z_b = zb,
    delta_z = dz,
    z_stat = z_stat,
    pvalue = pval,
    padj = padj,
    status = status,
    same_block = same_blk,
    layer_a = rep.int(la, length(u_keep)),
    layer_b = rep.int(lb, length(u_keep)),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$padj, -abs(df$delta_z)), , drop = FALSE]
  rownames(df) <- NULL
  df
}
