# Multilayer differential co-expression inference and rewiring attribution.

# One shrinkage intensity for several layers, estimated from their pooled
# (per-layer residualized, unit-variance) samples. A common intensity keeps
# shrinkage bias from differing between conditions of different size.
.pooled_shrinkage_lambda <- function(r_list) {
  rgraphtool::shrink_pcor_lambda(do.call(cbind, unname(r_list)))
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

# Report conditions that measure different genes when only the shared genes
# are used: a message, or a warning when more than half of the genes go. Both
# carry class "gensbm_gene_sets". `union_hint`: the caller offers
# genes = "union".
.report_gene_sets <- function(rn_list, layer_names, union_hint = TRUE) {
  all_g <- unique(unlist(rn_list, use.names = FALSE))
  shared <- Reduce(intersect, rn_list)
  n_drop <- length(all_g) - length(shared)
  if (n_drop == 0L) return(invisible(NULL))
  n_missing <- vapply(rn_list, function(g) length(all_g) - length(g), numeric(1))
  lim <- which.max(n_missing)
  txt <- sprintf(paste0(
    "Conditions have different genes (%s). Only the %d genes present in every condition are ",
    "used; %d present in some are dropped. '%s' limits the set most (it lacks %d). A gene ",
    "absent from a condition was not measured or not told from noise there, which is not ",
    "evidence that its co-expression is lost.%s"),
    paste(sprintf("%s %d", layer_names, lengths(rn_list)), collapse = ", "),
    length(shared), n_drop, layer_names[lim], as.integer(n_missing[lim]),
    if (union_hint) " Use genes = 'union' to keep every gene." else "")
  if (n_drop > length(all_g) / 2) {
    warning(structure(class = c("gensbm_gene_sets", "warning", "condition"),
                      list(message = txt, call = NULL)))
  } else {
    message(structure(class = c("gensbm_gene_sets", "message", "condition"),
                      list(message = paste0(txt, "\n"), call = NULL)))
  }
  invisible(NULL)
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

# Module eigengenes of every layer for a partition of lg$genes; each layer
# uses the genes it measures.
.layered_eigengenes <- function(lg, blocks, min_module_size = 2L) {
  me_list <- vector("list", lg$n_layers)
  names(me_list) <- lg$layer_names
  for (l in seq_len(lg$n_layers)) {
    me_list[[l]] <- module_eigengenes(
      .layer_eigengene_matrix(lg, l), blocks[.layer_gene_index(lg, l)], min_module_size = min_module_size
    )
  }
  me_list
}

#' Build a layered co-expression graph, one layer per condition
#'
#' Matches the genes of two or more conditions or cohorts, projects out
#' nuisance covariates within each, estimates each condition's network
#' (`"pcor_shrink"`, `"shrink_cov"`, `"mdl_cov"`, or `"auto"`), and puts the
#' networks in one undirected `rgraphtool` graph as layers, with `"layer"` and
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
#' @param top_n Optional cap on genes ranked by mean across-layer residual
#'   variance (averaged over the layers measuring each gene).
#' @param transform Row scaling/transformation applied per layer: `"zscore"`
#'   (default), `"nonparanormal"`, or `"none"`.
#' @param fallback Whether `"auto"` tries the next estimator when a network
#'   has no edges (default `TRUE`).
#' @param xdelta,xl1,refresh_every,merge_split,niter `PseudoNormal` options when
#'   using `"mdl_cov"` or `"shrink_cov"`.
#' @param nthreads Number of `rgraphtool` threads (`NULL` leaves the current setting unchanged).
#' @param shrinkage Partial-correlation shrinkage across layers: `"common"`
#'   (default) uses one intensity estimated from the pooled layers, so
#'   conditions of different size are shrunk equally and their partial
#'   correlations are comparable; `"per_layer"` estimates one per layer. With
#'   `genes = "union"` the common intensity is estimated on the genes measured
#'   in every layer.
#' @param genes Which genes enter the graph: `"intersect"` (default) keeps
#'   the genes measured in every condition; `"union"` keeps every gene
#'   measured in any condition (see Details). When the conditions have
#'   different genes, `"intersect"` reports how many are dropped and which
#'   condition limits the set (a warning when more than half are dropped).
#'   This is the usual case after the per-cell-type noise filter of
#'   [aggregate_pseudobulk()].
#' @details With `method = "auto"`, one estimator is chosen for all layers from
#'   the smallest layer's residual df, so every layer is estimated the same
#'   way.
#'
#'   With `genes = "union"`, each condition's network is estimated on the genes
#'   measured in that condition, and the graph has one vertex per gene in the
#'   union. `gene_present` (genes x layers) records where each gene was
#'   measured; it is passed as the known per-layer vertex set to the
#'   independent-layers fits (see [rgraphtool::layered_block_state()]), so a
#'   gene's absence from a condition is not read as loss of all its edges.
#'   Partial correlations condition on all genes of a layer, so for shared
#'   pairs they differ between conditions partly because the gene sets differ.
#'   The between-condition analyses ([compare_condition_networks()],
#'   [differential_edges()], [differential_hubs()], [module_rewiring()])
#'   therefore re-estimate the compared layers on their shared genes. Edges of
#'   genes measured in only one condition are reported separately rather than
#'   tested. Union-edge `weight` and `z` are `NA` in layers that do not measure
#'   both genes.
#' @return An object of class `"gensbm_layered_graph"`.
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
                                           niter = 25L, nthreads = NULL,
                                           shrinkage = c("common", "per_layer"),
                                           genes = c("intersect", "union")) {
  method <- match.arg(method)
  transform <- match.arg(transform)
  shrinkage <- match.arg(shrinkage)
  genes_mode <- match.arg(genes)

  layers_in <- .split_layered_inputs(
    expr, condition = condition, col_data = col_data, assay = assay
  )
  layer_names <- names(layers_in)
  C <- length(layers_in)

  # Gene sets: the shared genes, or (union) every gene measured in any layer
  rn_list <- lapply(layers_in, function(x) rownames(x$expr))
  if (all(vapply(rn_list, is.null, logical(1)))) {
    if (genes_mode == "union") {
      stop("genes = 'union' needs gene names (rownames) on every layer matrix",
           call. = FALSE)
    }
    nrows <- vapply(layers_in, function(x) nrow(x$expr), integer(1))
    if (length(unique(nrows)) != 1L) {
      stop("Unnamed expression matrices across layers must have identical nrow()",
           call. = FALSE)
    }
    all_genes <- paste0("G", seq_len(nrows[1L]))
    for (l in seq_len(C)) {
      rownames(layers_in[[l]]$expr) <- all_genes
    }
    rn_list <- rep(list(all_genes), C)
  } else {
    if (any(vapply(rn_list, is.null, logical(1)))) {
      stop("Either all or none of the layer matrices must have rownames", call. = FALSE)
    }
    for (l in seq_len(C)) {
      if (anyDuplicated(rn_list[[l]])) {
        stop(sprintf("Layer '%s' has duplicated gene names", layer_names[l]), call. = FALSE)
      }
    }
    all_genes <- if (genes_mode == "union") unique(unlist(rn_list, use.names = FALSE)) else
      Reduce(intersect, rn_list)
    if (genes_mode == "intersect") .report_gene_sets(rn_list, layer_names)
  }
  n_shared <- length(Reduce(intersect, rn_list))
  if (n_shared < 4L) {
    stop("At least 4 genes measured in all conditions are required", call. = FALSE)
  }

  design_list <- if (is.list(design) && !inherits(design, "formula") &&
                     length(design) == C) {
    design
  } else {
    replicate(C, design, simplify = FALSE)
  }

  raw_mats <- z_list <- r_list <- e_list <- gidx <- vector("list", C)
  df_vec <- integer(C)
  names(raw_mats) <- names(z_list) <- names(r_list) <- names(e_list) <-
    names(gidx) <- names(df_vec) <- layer_names

  for (l in seq_len(C)) {
    genes_l <- all_genes[all_genes %in% rn_list[[l]]]
    mat_l <- layers_in[[l]]$expr[genes_l, , drop = FALSE]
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
    gidx[[l]] <- match(genes_l, all_genes)
  }

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (top_n < length(all_genes)) {
      # Rank by residual variance on the original (untransformed) scale (the
      # scaled residuals all have unit variance), averaged over the layers
      # where each gene is measured.
      var_sum <- n_meas <- numeric(length(all_genes))
      for (l in seq_len(C)) {
        v_l <- rowSums(e_list[[l]]^2) / df_vec[l]
        var_sum[gidx[[l]]] <- var_sum[gidx[[l]]] + v_l
        n_meas[gidx[[l]]] <- n_meas[gidx[[l]]] + 1
      }
      sel <- order(var_sum / n_meas, decreasing = TRUE)[seq_len(top_n)]
      for (l in seq_len(C)) {
        # rows in the order of `sel`, so shared genes keep residual row i = gene i
        rows <- match(sel, gidx[[l]])
        rows <- rows[!is.na(rows)]
        raw_mats[[l]] <- raw_mats[[l]][rows, , drop = FALSE]
        z_list[[l]] <- z_list[[l]][rows, , drop = FALSE]
        r_list[[l]] <- r_list[[l]][rows, , drop = FALSE]
        e_list[[l]] <- e_list[[l]][rows, , drop = FALSE]
        gidx[[l]] <- match(gidx[[l]][rows], sel)
      }
      all_genes <- all_genes[sel]
      n_shared <- sum(tabulate(unlist(gidx), nbins = length(all_genes)) == C)
      if (n_shared < 4L) {
        stop("top_n keeps fewer than 4 genes measured in all conditions", call. = FALSE)
      }
    }
  }

  # One estimator for every layer: comparing layers estimated differently
  # (e.g. pcor_shrink vs shrink_cov) would compare estimators, not biology.
  N <- length(all_genes)
  method_all <- if (method == "auto") select_network_method(N, min(df_vec))$method else method
  if (!is.null(nthreads)) {
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }

  .assemble_layered_graph(
    genes = all_genes, layer_names = layer_names, gidx = gidx,
    z_list = z_list, r_list = r_list, e_list = e_list, raw_mats = raw_mats,
    df_vec = df_vec, method_all = method_all, auto = (method == "auto"),
    density = density, shrinkage = shrinkage, fallback = fallback,
    dyn = list(xdelta = xdelta, xl1 = xl1, refresh_every = refresh_every,
               merge_split = merge_split, niter = niter),
    genes_mode = genes_mode
  )
}

# Common shrinkage intensity for layers that may measure different genes: it
# is estimated on the genes measured in every layer, so all conditions are
# shrunk equally.
.common_lambda_shared <- function(r_list, gidx) {
  shared <- Reduce(intersect, gidx)
  .pooled_shrinkage_lambda(lapply(seq_along(r_list), function(l) {
    r_list[[l]][match(shared, gidx[[l]]), , drop = FALSE]
  }))
}

# Estimate each layer's network on its own genes and assemble the aligned
# multilayer graph over `genes`. `gidx[[l]]` maps layer l's residual rows to
# positions in `genes`. `edges_fixed`, when given, supplies each layer's edges
# (data.frames with global from, to, weight) instead of estimating them.
.assemble_layered_graph <- function(genes, layer_names, gidx, z_list, r_list, e_list,
                                    raw_mats, df_vec, method_all, auto = FALSE,
                                    density, shrinkage, fallback = TRUE, dyn,
                                    genes_mode = "intersect", lambda = NULL,
                                    edges_fixed = NULL) {
  C <- length(layer_names)
  N <- length(genes)
  present_genes <- matrix(FALSE, N, C, dimnames = list(genes, layer_names))
  for (l in seq_len(C)) present_genes[gidx[[l]], l] <- TRUE

  lam_common <- if (!is.null(lambda)) {
    lambda
  } else if (shrinkage == "common") {
    .common_lambda_shared(r_list, gidx)
  } else {
    NULL
  }
  lam_vec <- rep(NA_real_, C)

  # Partial correlations are never stored as N x N matrices: each layer's
  # graph takes the top-k pairs and later lookups use pair queries. Pairs are
  # given in global indices; pairs not measured in a layer get NA.
  pcor_at <- function(l, pairs) {
    loc <- cbind(match(pairs[, 1L], gidx[[l]]), match(pairs[, 2L], gidx[[l]]))
    ok <- !is.na(loc[, 1L]) & !is.na(loc[, 2L])
    out <- rep(NA_real_, nrow(pairs))
    if (any(ok)) {
      out[ok] <- rgraphtool::shrink_pcor(r_list[[l]], lambda = lam_vec[l],
                                         pairs = loc[ok, , drop = FALSE])$pairs
    }
    out
  }
  fz <- function(x) atanh(pmin(pmax(x, -0.999), 0.999))
  edge_chunks <- key_list <- zf_edge_list <- vector("list", C)
  used_methods <- character(C)

  for (l in seq_len(C)) {
    n_l <- length(gidx[[l]])
    res_l <- list(Z = z_list[[l]], R = r_list[[l]], df = df_vec[l])
    lam_vec[l] <- if (is.null(lam_common)) {
      rgraphtool::shrink_pcor_lambda(r_list[[l]])
    } else {
      lam_common
    }

    m_l <- method_all
    rec_l <- NULL
    if (is.null(edges_fixed) && m_l %in% c("mdl_cov", "shrink_cov")) {
      rec_l <- .run_dynamics_fit(
        res_l, kind = m_l, nested = TRUE, xdelta = dyn$xdelta, xl1 = dyn$xl1,
        refresh_every = dyn$refresh_every, merge_split = dyn$merge_split,
        niter = dyn$niter, nsamples = 0L
      )
      if (auto && isTRUE(fallback)) {
        if (m_l == "mdl_cov" && nrow(rec_l$edges) == 0L) {
          message("gensbm: layer '", layer_names[l], "' mdl_cov returned 0 edges; falling back to 'shrink_cov'.")
          m_l <- "shrink_cov"
          rec_l <- .run_dynamics_fit(
            res_l, kind = "shrink_cov", nested = TRUE, xdelta = dyn$xdelta, xl1 = NULL,
            refresh_every = dyn$refresh_every, merge_split = dyn$merge_split,
            niter = dyn$niter, nsamples = 0L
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
    if (l == C && length(unique(used_methods)) > 1L) {
      warning("Layers were estimated with different methods after 0-edge fallback (",
              paste(unique(used_methods), collapse = ", "),
              "); cross-layer comparisons then mix estimators.", call. = FALSE)
    }

    if (!is.null(edges_fixed)) {
      ef <- edges_fixed[[l]]
      u <- as.integer(ef$from)
      v <- as.integer(ef$to)
      w <- as.numeric(ef$weight)
      zf <- fz(pcor_at(l, cbind(u, v)))
    } else if (m_l %in% c("mdl_cov", "shrink_cov") && nrow(rec_l$edges) > 0L) {
      lu <- as.integer(rec_l$edges$from)
      lv <- as.integer(rec_l$edges$to)
      u <- gidx[[l]][pmin(lu, lv)]
      v <- gidx[[l]][pmax(lu, lv)]
      w <- as.numeric(rec_l$edges$weight)
      zf <- fz(pcor_at(l, cbind(u, v)))
    } else if (m_l == "pcor_shrink") {
      n_pairs <- n_l * (n_l - 1) / 2
      k_keep <- max(1L, min(n_pairs, as.integer(round(density * n_pairs))))
      top <- rgraphtool::shrink_pcor(r_list[[l]], lambda = lam_vec[l], top_k = k_keep)$top
      gu <- gidx[[l]][as.integer(top$from)]
      gv <- gidx[[l]][as.integer(top$to)]
      u <- pmin(gu, gv)
      v <- pmax(gu, gv)
      w <- as.numeric(top$pcor)
      zf <- fz(w)
    } else {
      u <- v <- integer(0)
      w <- zf <- numeric(0)
    }

    key_list[[l]] <- if (length(u) > 0L) paste(u, v, sep = "_") else character(0)
    zf_edge_list[[l]] <- zf
    edge_chunks[[l]] <- data.frame(
      from = u,
      to = v,
      from_gene = genes[u],
      to_gene = genes[v],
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

  # Pairwise Jaccard & Fisher-z correlation across layers, over the pairs
  # measured in both layers of each comparison
  pw_jacc <- matrix(1, nrow = C, ncol = C, dimnames = list(layer_names, layer_names))
  pw_zcor <- matrix(1, nrow = C, ncol = C, dimnames = list(layer_names, layer_names))
  measured_in <- function(key_l, l_other) {
    if (length(key_l) == 0L) return(logical(0))
    uv <- do.call(rbind, strsplit(key_l, "_", fixed = TRUE))
    present_genes[as.integer(uv[, 1L]), l_other] & present_genes[as.integer(uv[, 2L]), l_other]
  }
  for (a in seq_len(C - 1L)) {
    for (b in (a + 1L):C) {
      ka <- key_list[[a]]
      kb <- key_list[[b]]
      ma <- measured_in(ka, b)
      mb <- measured_in(kb, a)
      ka <- ka[ma]
      kb <- kb[mb]
      inter <- intersect(ka, kb)
      uni <- union(ka, kb)
      jc <- if (length(uni) > 0L) length(inter) / length(uni) else 1
      pw_jacc[a, b] <- pw_jacc[b, a] <- jc
      if (length(inter) >= 3L) {
        za <- zf_edge_list[[a]][ma][match(inter, ka)]
        zb <- zf_edge_list[[b]][mb][match(inter, kb)]
        cc <- if (stats::sd(za) > 0 && stats::sd(zb) > 0) stats::cor(za, zb) else NA_real_
      } else {
        cc <- NA_real_
      }
      pw_zcor[a, b] <- pw_zcor[b, a] <- cc
    }
  }

  # Union edges with per-layer presence, weight, and Fisher-z partial
  # correlation (NA in layers that do not measure both genes)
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
      pc_u <- pcor_at(l, cbind(u_from, u_to))
      z_mat[, l] <- fz(pc_u)
      if (any(hit)) {
        w_mat[hit, l] <- edge_chunks[[l]]$weight[m_idx[hit]]
      }
      if (used_methods[l] == "pcor_shrink" && any(!hit)) {
        w_mat[!hit, l] <- pc_u[!hit]
      }
      w_mat[is.na(pc_u), l] <- NA_real_
    }
    union_edges <- list(
      from = u_from,
      to = u_to,
      from_gene = genes[u_from],
      to_gene = genes[u_to],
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
    n_genes = vapply(gidx, length, integer(1)),
    n_samples = vapply(raw_mats, ncol, integer(1)),
    df_resid = as.integer(df_vec),
    method = used_methods,
    n_edges = vapply(edge_chunks, nrow, integer(1)),
    lambda = lam_vec,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      graph = g,
      genes = genes,
      n_genes = N,
      n_layers = C,
      layer_names = layer_names,
      genes_mode = genes_mode,
      gene_present = present_genes,
      gene_index = gidx,
      edges = edges_df,
      union_edges = union_edges,
      layer_stats = layer_stats,
      pairwise_jaccard = pw_jacc,
      pairwise_z_cor = pw_zcor,
      residuals = z_list,
      scaled_residuals = r_list,
      residual_matrices = e_list,
      density = density,
      shrinkage = shrinkage,
      raw_matrices = raw_mats
    ),
    class = "gensbm_layered_graph"
  )
}

# Genes measured in every one of `layers`, as positions in lg$genes.
.shared_gene_index <- function(lg, layers = seq_len(lg$n_layers)) {
  gp <- .layered_gene_present(lg)
  which(rowSums(gp[, layers, drop = FALSE]) == length(layers))
}

# Genes x layers presence matrix (all TRUE for graphs built before union mode).
.layered_gene_present <- function(lg) {
  if (!is.null(lg$gene_present)) return(lg$gene_present)
  matrix(TRUE, lg$n_genes, lg$n_layers, dimnames = list(lg$genes, lg$layer_names))
}

# Residual-row to gene mapping of layer l (identity before union mode).
.layer_gene_index <- function(lg, l) {
  if (!is.null(lg$gene_index)) lg$gene_index[[l]] else seq_len(lg$n_genes)
}

# The layered graph restricted to the genes measured in every one of `layers`
# (and to those layers). Each layer's partial correlations are re-estimated on
# the shared genes, so every layer conditions on the same gene set, and
# density-thresholded layers are re-thresholded there. Dynamics-based layers
# keep their edges among the shared genes. `map` gives the positions of the
# view's genes in lg$genes. When nothing is excluded, lg itself is returned.
.shared_view <- function(lg, layers = seq_len(lg$n_layers)) {
  layers <- as.integer(layers)
  shared <- .shared_gene_index(lg, layers)
  if (length(shared) == lg$n_genes && length(layers) == lg$n_layers &&
      all(layers == seq_len(lg$n_layers))) {
    lg$map <- seq_len(lg$n_genes)
    return(lg)
  }
  if (length(shared) < 4L) {
    stop("Fewer than 4 genes are measured in all of the compared layers", call. = FALSE)
  }
  rows <- lapply(layers, function(l) match(shared, .layer_gene_index(lg, l)))
  sub <- function(x) {
    stats::setNames(lapply(seq_along(layers), function(i) x[[layers[i]]][rows[[i]], , drop = FALSE]),
                    lg$layer_names[layers])
  }
  methods <- lg$layer_stats$method[layers]
  edges_fixed <- NULL
  if (!all(methods == "pcor_shrink")) {
    edges_fixed <- lapply(layers, function(l) {
      ed <- lg$edges[lg$edges$layer == l, , drop = FALSE]
      keep <- ed$from %in% shared & ed$to %in% shared
      data.frame(from = match(ed$from[keep], shared), to = match(ed$to[keep], shared),
                 weight = ed$weight[keep])
    })
  }
  lam <- if (identical(lg$shrinkage, "common")) lg$layer_stats$lambda[layers[1L]] else NULL
  view <- .assemble_layered_graph(
    genes = lg$genes[shared], layer_names = lg$layer_names[layers],
    gidx = rep(list(seq_along(shared)), length(layers)),
    z_list = sub(lg$residuals), r_list = sub(lg$scaled_residuals),
    e_list = sub(lg$residual_matrices), raw_mats = sub(lg$raw_matrices),
    df_vec = lg$layer_stats$df_resid[layers],
    method_all = if (is.null(edges_fixed)) "pcor_shrink" else methods[1L],
    density = lg$density, shrinkage = if (is.null(lg$shrinkage)) "common" else lg$shrinkage,
    dyn = list(), lambda = if (!is.null(lam) && is.finite(lam)) lam else NULL,
    edges_fixed = edges_fixed
  )
  if (!is.null(edges_fixed)) view$layer_stats$method <- methods
  view$map <- shared
  view
}

#' @noRd
#' @export
print.gensbm_layered_graph <- function(x, ...) {
  shared_txt <- if (identical(x$genes_mode, "union")) {
    sprintf(" (union; %d in all layers)", length(.shared_gene_index(x)))
  } else {
    ""
  }
  cat(sprintf(
    "<gensbm_layered_graph: %d genes%s, %d layers (%s), %d total edges (%d unique pairs)>\n",
    x$n_genes, shared_txt, x$n_layers, paste(x$layer_names, collapse = ", "),
    nrow(x$edges), length(x$union_edges$from)
  ))
  print(x$layer_stats, row.names = FALSE)
  invisible(x)
}

#' Compare layered models with shared or separate conditions
#'
#' Asks whether the conditions are described best by one block structure shared
#' by all of them (`edge_covariates`, `pp_edge_covariates`) or by a separate
#' one for each (`independent_layers`, `pp_independent_layers`), using
#' [rgraphtool::compare_layered_models()].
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
#' @param nested Whether layered SBMs should be hierarchical
#'   (`TRUE`, default) or flat (`FALSE`).
#' @param weighted Whether to include `"z_pcor"` edge weights
#'   (default `TRUE`).
#' @param types,params Edge covariate specification passed to `rgraphtool`.
#' @param degree_corrected,degree_prior Degree sequence options.
#' @param method Comparison criterion: `"map"` (description length) or
#'   `"posterior"` (marginal likelihood via `model_evidence()`).
#' @param evidence_method Evidence estimator when `method = "posterior"`.
#' @param cores Number of worker processes running the `nruns` starts in
#'   parallel (see [fit_expression_network()]).
#' @param nruns,nsamples,thin,burnin,mle,B_min,B_max,refine,nthreads Passed to
#'   [rgraphtool::compare_layered_models()]. `nruns` (default `5L`) is the
#'   number of independent minimizations per model; the conserved-vs-rewired
#'   call compares the best of each, and a single run can land in a poor
#'   local optimum that flips the call.
#' @param ... Further arguments passed to [build_layered_expression_graph()]
#'   when `network` is raw expression data.
#' @details The models are compared on the genes measured in every condition.
#'   For a graph built with `genes = "union"`, each condition's network is
#'   re-estimated on those shared genes first (see
#'   [build_layered_expression_graph()]); the fitted `states` then refer to
#'   `shared_genes`, not to all genes of the layered graph.
#' @return An object of class `"gensbm_condition_comparison"`, including
#'   `shared_genes`, the genes the models were fitted on.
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
                                       nruns = 5L,
                                       cores = NULL,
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

  # Conserved vs rewired is judged on the genes measured in every condition:
  # the edge-covariate model has no per-layer gene sets, so a gene missing
  # from a condition would otherwise count as evidence of rewiring.
  lg_cmp <- .shared_view(lg)
  if (rgraphtool::graph_num_edges(lg_cmp$graph) == 0L) {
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
    lg_cmp$graph,
    layers = "layer",
    models = models,
    nested = isTRUE(nested),
    degree_corrected = isTRUE(degree_corrected),
    degree_prior = degree_prior,
    method = method,
    evidence_method = evidence_method,
    nruns = as.integer(nruns),
    cores = .gensbm_cores(cores),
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
      shared_genes = lg_cmp$genes,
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

#' Fit one block model to the networks of several conditions
#'
#' Takes or builds a [build_layered_expression_graph()] and fits a layered
#' stochastic block model to it (`"general"`, `"modular"`, or `"auto"`). It can
#' also compare shared against separate conditions with
#' [compare_condition_networks()].
#'
#' @param expr A `"gensbm_layered_graph"` or expression data accepted by
#'   [build_layered_expression_graph()].
#' @param condition,col_data,design,assay,method,density,top_n,transform Passed
#'   to [build_layered_expression_graph()] when `expr` is not already a
#'   `"gensbm_layered_graph"`.
#' @param blocks Block model: `"auto"` (default, compares general
#'   and modular layered models), `"general"` (layered weighted SBM), or
#'   `"modular"` (layered weighted planted-partition).
#' @param layers_mode How the layers are coupled: `"auto"` (default, tests conserved vs.
#'   rewired via [compare_condition_networks()]), `"conserved"`
#'   (`independent = FALSE`), or `"independent"` (`independent = TRUE`).
#' @param nested Whether general layered SBMs are hierarchical
#'   (`TRUE`, default) or flat (`FALSE`).
#' @param comparison_method Criterion (`"map"` or `"posterior"`) when `blocks`
#'   or `layers_mode` is `"auto"`.
#' @param weighted,degree_corrected,degree_prior Model fitting options passed to
#'   `rgraphtool`.
#' @param nthreads Number of `rgraphtool` threads (`NULL` leaves the current setting unchanged).
#' @param min_module_size Minimum module size for per-layer
#'   [module_eigengenes()] calculation (default `2L`).
#' @param nruns Number of independent minimizations per fitted model (default
#'   `5L`); the best one is kept.
#' @param cores Number of worker processes running the `nruns` starts in
#'   parallel (see [fit_expression_network()]).
#' @param polish Optional post-fit SBM refinement via [polish_network()]:
#'   `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or `"restarts"`.
#' @param polish_args Optional named list of arguments forwarded to
#'   [polish_network()].
#' @param ... Further arguments passed to [build_layered_expression_graph()]
#'   or [compare_condition_networks()].
#' @return An object of class `"gensbm_layered_network"`.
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
                                           nruns = 5L, cores = NULL,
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
  union_mode <- length(.shared_gene_index(lg)) < lg$n_genes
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
      method = comparison_method, nruns = nruns, cores = cores, nthreads = nthreads
    )
    used_model <- cmp$best_model
    is_rw <- cmp$is_rewired
    if (!union_mode) {
      fit_state <- cmp$best_state
      entropy <- cmp$summary$description_length[1L]
    }
  } else {
    indep <- (layers_mode == "independent")
    used_model <- paste0(if (blocks == "modular") "pp_" else "",
                         if (indep) "independent_layers" else "edge_covariates")
    is_rw <- indep
  }
  if (is.null(cmp) || union_mode) {
    # The comparison ran on the shared genes; the partition is fitted on all
    # genes, with each layer's measured genes as its known vertex set.
    fit_state <- .fit_layered_model(
      lg, used_model, nested = nested, weighted = weighted,
      degree_corrected = degree_corrected, degree_prior = degree_prior,
      nruns = nruns, cores = cores, nthreads = nthreads
    )
    entropy <- fit_state$fit$description_length
  }

  block_vec <- as.integer(rgraphtool::state_blocks(fit_state, 0L))
  blocks_l1 <- if (rgraphtool::is_nested_state(fit_state) && length(fit_state$levels) >= 2L) {
    as.integer(rgraphtool::state_blocks(fit_state, 1L))
  } else {
    NULL
  }

  me_list <- .layered_eigengenes(lg, block_vec, min_module_size = min_module_size)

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

# Fit one named layered model on the full layered graph (best of `nruns`).
# Independent-layers fits get the genes x layers presence matrix when some
# genes are missing from some layers.
.fit_layered_model <- function(lg, model, nested, weighted, degree_corrected,
                               degree_prior, nruns = 5L, cores = NULL, nthreads = NULL) {
  indep <- model %in% c("independent_layers", "pp_independent_layers")
  pp <- startsWith(model, "pp_")
  w_arg <- if (isTRUE(weighted)) "z_pcor" else NULL
  t_arg <- if (isTRUE(weighted)) "real-normal" else NULL
  gp <- .layered_gene_present(lg)
  present <- NULL
  if (indep && !all(gp)) {
    # columns named by the graph's integer layer codes (layers with edges only)
    lay <- sort(unique(lg$edges$layer))
    present <- unname(gp[, lay, drop = FALSE])
    colnames(present) <- as.character(lay)
  }
  fit_fun <- function() {
    if (pp) {
      rgraphtool::minimize_pp_blockmodel_dl(
        lg$graph, uniform = FALSE, degree_corrected = isTRUE(degree_corrected),
        degree_prior = degree_prior, weights = w_arg, types = t_arg,
        layers = "layer", independent = indep, present = present
      )
    } else if (isTRUE(nested)) {
      rgraphtool::minimize_nested_layered_blockmodel_dl(
        lg$graph, layers = "layer", independent = indep,
        degree_corrected = isTRUE(degree_corrected), degree_prior = degree_prior,
        weights = w_arg, types = t_arg, nthreads = nthreads, present = present
      )
    } else {
      rgraphtool::minimize_layered_blockmodel_dl(
        lg$graph, layers = "layer", independent = indep,
        degree_corrected = isTRUE(degree_corrected), degree_prior = degree_prior,
        weights = w_arg, types = t_arg, nthreads = nthreads, present = present
      )
    }
  }
  .best_of_runs(nruns, fit_fun, cores = cores, graph = lg$graph)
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

#' Rewiring of each module between conditions
#'
#' For each module, computes the overlap of its internal edges between
#' conditions (Jaccard index), the agreement of the partial correlations of the
#' shared edges, and, per layer, the internal density, the mean weight and the
#' share of edges that stay inside the module.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param n_perm Number of condition-label permutations used to calibrate the
#'   two-layer Jaccard overlap (default `200L`; `0L` skips testing).
#' @param seed Optional integer seed for the permutations.
#' @details Overlap of density-thresholded graphs depends on sample size and
#'   module size even when nothing changes. For two `pcor_shrink` layers, each
#'   module's within-module edge Jaccard is therefore compared with a
#'   permutation null (condition labels reshuffled over the pooled residualized
#'   samples, each layer's thresholding replayed): `z_jaccard` is its
#'   standardized difference from the null mean (negative = less overlap than
#'   expected without rewiring), and `pvalue_rewired` / `padj_rewired` are
#'   one-sided.
#'
#'   For a graph built with `genes = "union"`, the overlap statistics use the
#'   genes measured in every layer, with each layer re-estimated on them (see
#'   [build_layered_expression_graph()]). `size_shared` is the number of such
#'   genes per module, `size` the full module size, and `n_measured_<layer>`
#'   the module genes measured in each layer. Modules with fewer than 2 shared
#'   genes are dropped.
#' @return A `data.frame` ordered from most rewired to most conserved (by
#'   `pvalue_rewired` when tested, otherwise lowest `mean_jaccard`, highest
#'   `max_delta_z`). Blocks with no within-block edges in any layer have
#'   `mean_jaccard = NA` (undefined) and sort last.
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
module_rewiring <- function(network, blocks = NULL, level = 0L,
                            n_perm = 200L, seed = NULL) {
  ctx <- .extract_layered_context(network, blocks = blocks, level = level)
  lg <- ctx$lg
  b_vec <- ctx$blocks
  shared <- .shared_gene_index(lg)
  if (length(shared) == lg$n_genes) {
    return(.module_rewiring_core(lg, b_vec, n_perm, seed))
  }
  # Rewiring is measured on the genes measured in every layer, re-estimated
  # there; module sizes and per-layer measured counts refer to all genes.
  sv <- .shared_view(lg)
  df <- .module_rewiring_core(sv, b_vec[sv$map], n_perm, seed)
  names(df)[names(df) == "size"] <- "size_shared"
  gp <- .layered_gene_present(lg)
  size_all <- tabulate(b_vec, nbins = max(b_vec))
  df <- cbind(df[, "block", drop = FALSE], size = size_all[df$block],
              df[, setdiff(names(df), "block"), drop = FALSE])
  for (l in seq_len(lg$n_layers)) {
    nm <- paste0("n_measured_", make.names(lg$layer_names[l]))
    df[[nm]] <- tabulate(b_vec[gp[, l]], nbins = max(b_vec))[df$block]
  }
  df
}

.module_rewiring_core <- function(lg, b_vec, n_perm, seed) {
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
  # Precompute, once, the union edges inside each block and per-layer counts
  # of internal and incident edges per block.
  same_u <- !is.na(u_blk) & u_blk == v_blk
  ue_by_blk <- split(which(same_u), factor(u_blk[same_u], levels = kept))
  n_int_mat <- n_inc_mat <- matrix(0L, length(kept), C)
  if (nrow(edges_df) > 0L) {
    bu_all <- b_vec[edges_df$from]
    bv_all <- b_vec[edges_df$to]
    for (l in seq_len(C)) {
      on_l <- edges_df$layer == l
      bu <- bu_all[on_l]
      bv <- bv_all[on_l]
      internal <- bu == bv
      n_int_mat[, l] <- tabulate(match(bu[internal], kept), nbins = length(kept))
      inc_u <- tabulate(match(bu, kept), nbins = length(kept))
      inc_v <- tabulate(match(bv[!internal], kept), nbins = length(kept))
      n_inc_mat[, l] <- inc_u + inc_v
    }
  }

  rows <- vector("list", length(kept))
  for (i in seq_along(kept)) {
    b <- kept[i]
    n_b <- as.integer(tab[[as.character(b)]])
    max_pairs <- n_b * (n_b - 1L) / 2
    in_ue <- ue_by_blk[[i]]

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
        n_inc <- n_inc_mat[i, l]
        in_frac[l] <- if (n_inc > 0L) n_int_mat[i, l] / n_inc else 0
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

  n_perm <- max(0L, as.integer(n_perm))
  testable <- n_perm > 0L && C == 2L && !is.null(lg$scaled_residuals) &&
    all(lg$layer_stats$method == "pcor_shrink")
  if (testable) {
    R_a <- lg$scaled_residuals[[1L]]
    R_b <- lg$scaled_residuals[[2L]]
    lam <- if (identical(lg$shrinkage, "common")) lg$layer_stats$lambda[1L] else NULL
    if (is.null(lam) || !is.finite(lam)) lam <- .pooled_shrinkage_lambda(list(R_a, R_b))
    k_a <- lg$layer_stats$n_edges[1L]
    k_b <- lg$layer_stats$n_edges[2L]
    N_g <- lg$n_genes
    blk_ids <- df$block
    within_keys <- function(tp) {
      same <- b_vec[tp$from] == b_vec[tp$to]
      list(key = ((tp$from - 1) * N_g + tp$to)[same], block = b_vec[tp$from][same])
    }
    jac_by_block <- function(ka, kb) {
      vapply(blk_ids, function(b) {
        a <- ka$key[ka$block == b]
        bb <- kb$key[kb$block == b]
        u <- length(union(a, bb))
        if (u == 0L) NA_real_ else length(intersect(a, bb)) / u
      }, numeric(1))
    }
    if (!is.null(seed)) set.seed(as.integer(seed))
    P <- cbind(R_a, R_b)
    n_a <- ncol(R_a)
    null_j <- matrix(NA_real_, length(blk_ids), n_perm)
    for (r in seq_len(n_perm)) {
      ia_p <- sample.int(ncol(P), n_a)
      ta <- rgraphtool::shrink_pcor(P[, ia_p, drop = FALSE], lambda = lam, top_k = k_a)$top
      tb <- rgraphtool::shrink_pcor(P[, -ia_p, drop = FALSE], lambda = lam, top_k = k_b)$top
      null_j[, r] <- jac_by_block(within_keys(ta), within_keys(tb))
    }
    mu <- apply(null_j, 1L, function(x) if (sum(is.finite(x)) >= 5L) mean(x, na.rm = TRUE) else NA_real_)
    sdv <- apply(null_j, 1L, function(x) if (sum(is.finite(x)) >= 5L) stats::sd(x, na.rm = TRUE) else NA_real_)
    df$null_mean_jaccard <- mu
    df$z_jaccard <- ifelse(is.finite(sdv) & sdv > 0, (df$mean_jaccard - mu) / sdv, NA_real_)
    df$pvalue_rewired <- stats::pnorm(df$z_jaccard)
    df$padj_rewired <- stats::p.adjust(df$pvalue_rewired, method = "BH")
    ord <- order(df$pvalue_rewired, df$mean_jaccard, -df$max_delta_z, df$block, na.last = TRUE)
  } else {
    ord <- order(df$mean_jaccard, -df$max_delta_z, df$block)
  }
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

#' Genes whose connectivity differs between two conditions
#'
#' Computes each gene's connectivity within its module and in total
#' ([hub_genes()]) in two layers, and ranks genes by the change within the
#' module, `delta_k_in = k_in_b - k_in_a`.
#'
#' Connectivity of density-thresholded graphs depends on sample size: a
#' smaller condition spends more of its edge budget on noise, so raw
#' `delta_k_in` leans towards the larger condition even when nothing changes.
#' When both layers are `pcor_shrink` graphs, the shift is therefore tested
#' against a permutation null that reshuffles condition labels over the
#' pooled residualized samples and replays each layer's thresholding:
#' `null_mean_k_in` is the expected shift under no change, and `z_k_in`,
#' `pvalue_k_in`, `padj_k_in` (and the `k_total` analogues) measure the
#' shift beyond it.
#'
#' For a graph built with `genes = "union"`, shifts are computed and tested on
#' the genes measured in both layers, with both layers re-estimated on them.
#' Genes measured in only one layer are appended with that layer's
#' connectivity (from its full graph), `NA` for the other layer and no test;
#' the `measured` column (`"both"`, `"a_only"`, `"b_only"`) tells them apart.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param layers Optional length-2 character or integer vector selecting the two
#'   layers to compare (defaults to the first two layers).
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param top_n Optional maximum number of top differential hubs to return.
#' @param n_perm Number of permutations for the null (default `200L`; `0L`
#'   skips testing).
#' @param seed Optional integer seed for the permutations.
#' @return A `data.frame` sorted by `pvalue_k_in` (when tested), then by
#'   `abs(delta_k_in)` and `abs(delta_k_total)` descending.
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
                              level = 0L, top_n = NULL,
                              n_perm = 200L, seed = NULL) {
  ctx <- .extract_layered_context(network, blocks = blocks, level = level)
  lg <- ctx$lg
  b_vec <- ctx$blocks
  idx <- .resolve_two_layers(lg, layers)
  if (length(.shared_gene_index(lg, idx)) == lg$n_genes) {
    df <- .differential_hubs_core(lg, idx[1L], idx[2L], b_vec, n_perm, seed)
  } else {
    # Shifts are tested on the genes measured in both layers (re-estimated
    # there); genes measured in only one layer get that layer's connectivity.
    sv <- .shared_view(lg, idx)
    df <- .differential_hubs_core(sv, 1L, 2L, b_vec[sv$map], n_perm, seed)
    df <- rbind(df, .one_sided_hubs(lg, idx[1L], idx[2L], b_vec, template = df))
  }
  rownames(df) <- NULL

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (top_n < 1L) stop("top_n must be >= 1", call. = FALSE)
    df <- df[seq_len(min(nrow(df), top_n)), , drop = FALSE]
    rownames(df) <- NULL
  }
  df
}

# Hub statistics of the genes measured in exactly one of layers ia, ib, from
# that layer's full graph; the other layer's columns and the shift are NA.
.one_sided_hubs <- function(lg, ia, ib, b_vec, template) {
  gp <- .layered_gene_present(lg)
  only_a <- which(gp[, ia] & !gp[, ib])
  only_b <- which(gp[, ib] & !gp[, ia])
  genes_v <- c(only_a, only_b)
  out <- template[rep(NA_integer_, length(genes_v)), , drop = FALSE]
  if (length(genes_v) == 0L) return(out)
  hub_of <- function(l) {
    ed <- lg$edges[lg$edges$layer == l, c("from", "to", "weight"), drop = FALSE]
    h <- hub_genes(ed, blocks = b_vec)
    h[match(paste0("G", seq_len(lg$n_genes)), h$gene), , drop = FALSE]
  }
  ha <- hub_of(ia)
  hb <- hub_of(ib)
  in_a <- seq_along(genes_v) <= length(only_a)
  out$gene <- lg$genes[genes_v]
  out$block <- b_vec[genes_v]
  for (stat in c("k_in", "k_total", "deg_in", "deg_total")) {
    out[[paste0(stat, "_a")]] <- ifelse(in_a, ha[[stat]][genes_v], NA_real_)
    out[[paste0(stat, "_b")]] <- ifelse(in_a, NA_real_, hb[[stat]][genes_v])
  }
  out$measured <- ifelse(in_a, "a_only", "b_only")
  out$layer_a <- lg$layer_names[ia]
  out$layer_b <- lg$layer_names[ib]
  k_one <- ifelse(in_a, out$k_in_a, out$k_in_b)
  out[order(-k_one, out$gene), , drop = FALSE]
}

.differential_hubs_core <- function(lg, ia, ib, b_vec, n_perm, seed) {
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
    measured = rep.int("both", lg$n_genes),
    layer_a = rep.int(la, lg$n_genes),
    layer_b = rep.int(lb, lg$n_genes),
    stringsAsFactors = FALSE
  )

  n_perm <- max(0L, as.integer(n_perm))
  R_a <- lg$scaled_residuals[[ia]]
  R_b <- lg$scaled_residuals[[ib]]
  testable <- n_perm > 0L && !is.null(R_a) && !is.null(R_b) &&
    all(lg$layer_stats$method[c(ia, ib)] == "pcor_shrink")
  if (testable) {
    lam <- if (identical(lg$shrinkage, "common")) lg$layer_stats$lambda[ia] else NULL
    if (is.null(lam) || !is.finite(lam)) lam <- .pooled_shrinkage_lambda(list(R_a, R_b))
    N <- lg$n_genes
    k_a <- lg$layer_stats$n_edges[ia]
    k_b <- lg$layer_stats$n_edges[ib]
    strengths_top <- function(R, k) {
      tp <- rgraphtool::shrink_pcor(R, lambda = lam, top_k = k)$top
      .vertex_strengths(tp$from, tp$to, abs(tp$pcor), b_vec, N)
    }
    if (!is.null(seed)) set.seed(as.integer(seed))
    P <- cbind(R_a, R_b)
    n_a <- ncol(R_a)
    s_in <- ss_in <- s_tot <- ss_tot <- numeric(N)
    for (r in seq_len(n_perm)) {
      ia_p <- sample.int(ncol(P), n_a)
      sa <- strengths_top(P[, ia_p, drop = FALSE], k_a)
      sb <- strengths_top(P[, -ia_p, drop = FALSE], k_b)
      d_in <- sb$k_in - sa$k_in
      d_tot <- sb$k_total - sa$k_total
      s_in <- s_in + d_in
      ss_in <- ss_in + d_in^2
      s_tot <- s_tot + d_tot
      ss_tot <- ss_tot + d_tot^2
    }
    mu_in <- s_in / n_perm
    mu_tot <- s_tot / n_perm
    sd_in <- sqrt(pmax(ss_in / n_perm - mu_in^2, 0))
    sd_tot <- sqrt(pmax(ss_tot / n_perm - mu_tot^2, 0))
    # light pooling of per-gene null SDs towards their average
    k0 <- 20
    sd_in <- sqrt((n_perm * sd_in^2 + k0 * mean(sd_in^2)) / (n_perm + k0))
    sd_tot <- sqrt((n_perm * sd_tot^2 + k0 * mean(sd_tot^2)) / (n_perm + k0))
    df$null_mean_k_in <- mu_in
    df$z_k_in <- ifelse(sd_in > 0, (df$delta_k_in - mu_in) / sd_in, 0)
    df$pvalue_k_in <- 2 * stats::pnorm(abs(df$z_k_in), lower.tail = FALSE)
    df$padj_k_in <- stats::p.adjust(df$pvalue_k_in, method = "BH")
    df$null_mean_k_total <- mu_tot
    df$z_k_total <- ifelse(sd_tot > 0, (df$delta_k_total - mu_tot) / sd_tot, 0)
    df$pvalue_k_total <- 2 * stats::pnorm(abs(df$z_k_total), lower.tail = FALSE)
    df$padj_k_total <- stats::p.adjust(df$pvalue_k_total, method = "BH")
    df <- df[order(df$pvalue_k_in, -abs(df$delta_k_in), -abs(df$delta_k_total), df$gene), ,
             drop = FALSE]
  } else {
    df <- df[order(-abs(df$delta_k_in), -abs(df$delta_k_total), df$gene), , drop = FALSE]
  }
  rownames(df) <- NULL

  df
}

#' Edges that differ between two conditions
#'
#' Tests every edge present in at least one of the two layers for a change in
#' partial correlation (on Fisher's \eqn{z} scale), adjusts the p-values
#' (Benjamini-Hochberg), and labels each edge `"gained"`, `"lost"`,
#' `"sign_flipped"`, `"rewired"`, or `"conserved"` (plus `"new"` and
#' `"dropped"` for edges of genes measured in only one layer).
#'
#' Shrinkage partial correlations do not follow the textbook Fisher-\eqn{z}
#' variance \eqn{1/(n-3)}: shrinkage pulls them towards zero by an amount that
#' depends on sample size. The null distribution of \eqn{\Delta z} is
#' therefore calibrated by permuting condition labels over the pooled
#' (per-condition residualized) samples and recomputing both partial
#' correlation matrices with the same shrinkage intensity. Each edge's null
#' variance is its permutation variance, lightly pooled towards the average
#' over edges. An edge is only called `"gained"`, `"lost"`, `"rewired"` or
#' `"sign_flipped"` when its change is significant; otherwise it is
#' `"conserved"`, whatever its presence in each layer's thresholded graph.
#' Union-graph edges were selected for being large in at least one layer,
#' which inflates their \eqn{\Delta z} (in simulations about 45% of null
#' edges present in only one layer had p < 0.05 against an unselected null).
#' With `pairs = "union"` (default) and density-thresholded `pcor_shrink`
#' layers, every permutation replays the same per-layer thresholding, and
#' each edge's \eqn{|\Delta z|} is compared with the permutation null of
#' \eqn{|\Delta z|} among pairs selected the same way (present in one layer
#' graph, or in both). `pairs = "pooled"` instead tests the strongest pairs
#' of the pooled partial correlation (as many as union edges), which is
#' independent of the difference under the null; it is blind to sign flips,
#' which cancel in the pooled estimate.
#'
#' For a graph built with `genes = "union"`, the shift tests use the genes
#' measured in both layers: both layers' partial correlations are
#' re-estimated on those genes (so they condition on the same gene set) and
#' the thresholding is replayed there. Edges of a gene measured in only one
#' layer have no counterpart to compare with. They are appended untested, as
#' `"new"` (an edge of layer b, with a gene missing from layer a) or
#' `"dropped"` (an edge of layer a, with a gene missing from layer b), with
#' `NA` p-values. The test family, and so the BH adjustment, covers the
#' shared-gene pairs only.
#'
#' @param network A `"gensbm_layered_network"` or `"gensbm_layered_graph"`.
#' @param layers Optional length-2 character or integer vector selecting the two
#'   layers to compare (defaults to the first two layers).
#' @param blocks Optional block vector or state when `network` is a
#'   `"gensbm_layered_graph"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param padj_threshold Cutoff on the adjusted p-value for calling an edge changed (default
#'   `0.05`).
#' @param n_perm Number of condition-label permutations used to calibrate the
#'   null (default `200L`). `0L` uses the analytic Fisher-\eqn{z} standard
#'   error, which is badly miscalibrated for shrinkage estimates and is kept
#'   only for speed and backward comparison.
#' @param seed Optional integer seed for the permutations.
#' @param pairs Which pairs to test: `"union"` (default) or `"pooled"` (see
#'   Details).
#' @return A `data.frame` sorted by `padj` ascending and `abs(delta_z)`
#'   descending, with `null_sd` (the permutation null SD of `delta_z`) and
#'   `measured` (`"both"`, or `"a_only"` / `"b_only"` for untested edges of
#'   genes measured in one layer only).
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
                               level = 0L, padj_threshold = 0.05,
                               n_perm = 200L, seed = NULL,
                               pairs = c("union", "pooled")) {
  pairs <- match.arg(pairs)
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
  if (length(.shared_gene_index(lg, idx)) == lg$n_genes) {
    return(.differential_edges_core(lg, idx[1L], idx[2L], b_vec, padj_threshold,
                                    n_perm, seed, pairs))
  }
  # Shift tests on the genes measured in both layers, both re-estimated there;
  # edges of genes measured in only one of them are reported, not tested.
  sv <- .shared_view(lg, idx)
  df <- .differential_edges_core(sv, 1L, 2L, if (is.null(b_vec)) NULL else b_vec[sv$map],
                                 padj_threshold, n_perm, seed, pairs)
  df$from <- sv$map[df$from]
  df$to <- sv$map[df$to]
  out <- rbind(df, .unmeasured_edges(lg, idx[1L], idx[2L], b_vec, template = df))
  rownames(out) <- NULL
  out
}

# Edges of one layer whose pair is not measured in the other layer: "new"
# (in layer b, a gene missing from a) and "dropped" (in a, a gene missing from b).
.unmeasured_edges <- function(lg, ia, ib, b_vec, template) {
  gp <- .layered_gene_present(lg)
  ed <- lg$edges
  eb <- ed[ed$layer == ib, , drop = FALSE]
  ea <- ed[ed$layer == ia, , drop = FALSE]
  eb <- eb[!(gp[eb$from, ia] & gp[eb$to, ia]), , drop = FALSE]
  ea <- ea[!(gp[ea$from, ib] & gp[ea$to, ib]), , drop = FALSE]
  n_b <- nrow(eb)
  n <- n_b + nrow(ea)
  out <- template[rep(NA_integer_, n), , drop = FALSE]
  if (n == 0L) return(out)
  in_b <- seq_len(n) <= n_b
  both <- rbind(eb, ea)
  out$from <- both$from
  out$to <- both$to
  out$from_gene <- lg$genes[both$from]
  out$to_gene <- lg$genes[both$to]
  out$present_a <- !in_b
  out$present_b <- in_b
  out$weight_a <- ifelse(in_b, NA_real_, both$weight)
  out$weight_b <- ifelse(in_b, both$weight, NA_real_)
  out$z_a <- ifelse(in_b, NA_real_, both$z_pcor)
  out$z_b <- ifelse(in_b, both$z_pcor, NA_real_)
  out$status <- ifelse(in_b, "new", "dropped")
  out$measured <- ifelse(in_b, "b_only", "a_only")
  out$same_block <- if (!is.null(b_vec)) b_vec[both$from] == b_vec[both$to] else NA
  out$layer_a <- lg$layer_names[ia]
  out$layer_b <- lg$layer_names[ib]
  out
}

.differential_edges_core <- function(lg, ia, ib, b_vec, padj_threshold, n_perm, seed,
                                     pairs) {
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
      null_sd = numeric(0),
      z_stat = numeric(0), pvalue = numeric(0), padj = numeric(0),
      status = character(0), measured = character(0), same_block = logical(0),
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
      null_sd = numeric(0),
      z_stat = numeric(0), pvalue = numeric(0), padj = numeric(0),
      status = character(0), measured = character(0), same_block = logical(0),
      layer_a = character(0), layer_b = character(0),
      stringsAsFactors = FALSE
    ))
  }

  n_perm <- max(0L, as.integer(n_perm))
  R_a <- lg$scaled_residuals[[ia]]
  R_b <- lg$scaled_residuals[[ib]]
  use_perm <- n_perm > 0L && !is.null(R_a) && !is.null(R_b)
  if (n_perm > 0L && !use_perm) {
    warning("Layered graph has no stored residuals (built with an older gensbm); ",
            "using the analytic Fisher-z SE, which is miscalibrated for shrinkage estimates.",
            call. = FALSE)
  }
  if (!use_perm) pairs <- "union"

  n_test <- sum(keep)
  key_union <- paste(ue$from[keep], ue$to[keep])
  if (use_perm) {
    lam <- if (identical(lg$shrinkage, "common")) lg$layer_stats$lambda[ia] else NULL
    if (is.null(lam) || !is.finite(lam)) lam <- .pooled_shrinkage_lambda(list(R_a, R_b))
    P <- cbind(R_a, R_b)
    if (pairs == "pooled") {
      # Select the pairs to test on the pooled partial correlation, which is
      # (asymptotically) independent of the between-condition difference
      # under the null; selecting on either layer's own estimate inflates
      # delta_z for pairs that were large there by chance.
      top <- rgraphtool::shrink_pcor(P, lambda = lam, top_k = n_test)$top
      u_keep <- as.integer(top$from)
      v_keep <- as.integer(top$to)
    } else {
      u_keep <- ue$from[keep]
      v_keep <- ue$to[keep]
    }
    fz <- function(x) atanh(pmin(pmax(x, -0.999), 0.999))
    idx_t <- cbind(u_keep, v_keep)
    w_a <- rgraphtool::shrink_pcor(R_a, lambda = lam, pairs = idx_t)$pairs
    w_b <- rgraphtool::shrink_pcor(R_b, lambda = lam, pairs = idx_t)$pairs
    za <- fz(w_a)
    zb <- fz(w_b)
    dz <- zb - za

    # Union pairs are selected by each layer's own threshold; replay that
    # selection in every permutation when both layers are density-thresholded
    # pcor graphs, so the null carries the same selection effect.
    k_a <- lg$layer_stats$n_edges[ia]
    k_b <- lg$layer_stats$n_edges[ib]
    replay <- pairs == "union" &&
      all(lg$layer_stats$method[c(ia, ib)] == "pcor_shrink")
    if (pairs == "union" && !replay) {
      warning("Union-edge test cannot replay dynamics-based edge selection; ",
              "p-values ignore the selection of tested edges. Consider pairs = 'pooled'.",
              call. = FALSE)
    }
    if (!is.null(seed)) set.seed(as.integer(seed))
    n_a <- ncol(R_a)
    ss <- numeric(length(dz))
    null_one <- null_both <- numeric(0)
    cap <- 2e6
    N_g <- lg$n_genes
    pair_key <- function(i, j) (pmin(i, j) - 1) * N_g + pmax(i, j)
    n_t <- nrow(idx_t)
    for (r in seq_len(n_perm)) {
      ia_p <- sample.int(ncol(P), n_a)
      P_a <- P[, ia_p, drop = FALSE]
      P_b <- P[, -ia_p, drop = FALSE]
      if (!replay) {
        va <- rgraphtool::shrink_pcor(P_a, lambda = lam, pairs = idx_t)$pairs
        vb <- rgraphtool::shrink_pcor(P_b, lambda = lam, pairs = idx_t)$pairs
        ss <- ss + (fz(vb) - fz(va))^2
        next
      }
      # Three factorizations per permutation: b's top-k first, then a's top-k
      # together with a's values at b's selected pairs, then b's values at
      # the pairs only a selected.
      sb_r <- rgraphtool::shrink_pcor(P_b, lambda = lam, pairs = idx_t, top_k = k_b)
      top_b <- sb_r$top
      sa_r <- rgraphtool::shrink_pcor(P_a, lambda = lam, top_k = k_a,
                                      pairs = rbind(idx_t, cbind(top_b$from, top_b$to)))
      va_t <- sa_r$pairs[seq_len(n_t)]
      va_at_b <- sa_r$pairs[-seq_len(n_t)]
      ss <- ss + (fz(sb_r$pairs) - fz(va_t))^2
      ka <- pair_key(sa_r$top$from, sa_r$top$to)
      kb <- pair_key(top_b$from, top_b$to)
      only_a <- !(ka %in% kb)
      only_b <- !(kb %in% ka)
      vb_ex <- if (any(only_a)) {
        rgraphtool::shrink_pcor(P_b, lambda = lam,
                                pairs = cbind(sa_r$top$from[only_a], sa_r$top$to[only_a]))$pairs
      } else {
        numeric(0)
      }
      d_one <- abs(c(fz(vb_ex) - fz(sa_r$top$pcor[only_a]),
                     fz(top_b$pcor[only_b]) - fz(va_at_b[only_b])))
      d_both <- abs(fz(top_b$pcor[!only_b]) - fz(va_at_b[!only_b]))
      if (length(null_one) < cap) null_one <- c(null_one, d_one)
      if (length(null_both) < cap) null_both <- c(null_both, d_both)
    }
    v_edge <- ss / n_perm
    v_glob <- mean(v_edge)
    k0 <- 20
    null_sd <- sqrt((n_perm * v_edge + k0 * v_glob) / (n_perm + k0))
  } else {
    u_keep <- ue$from[keep]
    v_keep <- ue$to[keep]
    df_a <- lg$layer_stats$df_resid[ia]
    df_b <- lg$layer_stats$df_resid[ib]
    za <- ue$z[keep, ia]
    zb <- ue$z[keep, ib]
    w_a <- ue$weight[keep, ia]
    w_b <- ue$weight[keep, ib]
    dz <- zb - za
    null_sd <- rep(sqrt(1 / max(1, df_a - 3) + 1 / max(1, df_b - 3)), length(dz))
  }
  z_stat <- dz / null_sd
  pval <- 2 * stats::pnorm(abs(z_stat), lower.tail = FALSE)

  # Presence in each layer's thresholded graph (pairs selected on the pooled
  # estimate need not be in either).
  m_u <- match(paste(u_keep, v_keep), key_union)
  pa <- !is.na(m_u) & pres_a[keep][ifelse(is.na(m_u), 1L, m_u)]
  pb <- !is.na(m_u) & pres_b[keep][ifelse(is.na(m_u), 1L, m_u)]

  if (use_perm && replay) {
    # Selection-aware empirical p-values: compare |delta_z| with the
    # permutation null of |delta_z| among pairs selected the same way
    # (present in one layer graph vs in both).
    emp_p <- function(obs, null) {
      if (length(null) == 0L) return(rep(NA_real_, length(obs)))
      srt <- sort(null)
      n_ge <- length(srt) - findInterval(obs, srt, left.open = TRUE)
      (1 + n_ge) / (1 + length(srt))
    }
    one <- xor(pa, pb)
    pval[one] <- emp_p(abs(dz[one]), null_one)
    pval[!one] <- emp_p(abs(dz[!one]), null_both)
    pooled_sd <- function(x) if (length(x) > 1L) sqrt(mean(x^2)) else NA_real_
    null_sd[one] <- pooled_sd(null_one)
    null_sd[!one] <- pooled_sd(null_both)
    z_stat <- dz / null_sd
  }
  padj <- stats::p.adjust(pval, method = "BH")
  sig <- !is.na(padj) & padj <= padj_threshold
  status <- rep.int("conserved", length(dz))
  stronger_b <- abs(zb) > abs(za)
  status[sig & ((!pa & pb) | (!pa & !pb & stronger_b))] <- "gained"
  status[sig & ((pa & !pb) | (!pa & !pb & !stronger_b))] <- "lost"
  both_sig <- sig & pa & pb
  flipped <- both_sig & ((za * zb) < 0)
  status[flipped] <- "sign_flipped"
  status[both_sig & !flipped] <- "rewired"

  same_blk <- if (!is.null(b_vec)) (b_vec[u_keep] == b_vec[v_keep]) else rep(NA, length(u_keep))

  df <- data.frame(
    from = u_keep,
    to = v_keep,
    from_gene = lg$genes[u_keep],
    to_gene = lg$genes[v_keep],
    present_a = pa,
    present_b = pb,
    weight_a = w_a,
    weight_b = w_b,
    z_a = za,
    z_b = zb,
    delta_z = dz,
    null_sd = null_sd,
    z_stat = z_stat,
    pvalue = pval,
    padj = padj,
    status = status,
    measured = rep.int("both", length(u_keep)),
    same_block = same_blk,
    layer_a = rep.int(la, length(u_keep)),
    layer_b = rep.int(lb, length(u_keep)),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$padj, -abs(df$delta_z)), , drop = FALSE]
  rownames(df) <- NULL
  df
}
