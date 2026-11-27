#' Select the recommended co-expression network inference regime
#'
#' Chooses the empirical inference method based on residual degrees of freedom
#' (`df_resid`): `"pcor_shrink"` for very small cohorts (`df_resid < 80`),
#' `"shrink_cov"` for transitional sample sizes (`80 <= df_resid < 120`),
#' and `"mdl_cov"` for moderate-to-large cohorts (`df_resid >= 120`).
#'
#' @param n_genes Number of genes (`N`).
#' @param df_resid Effective sample size / residual degrees of freedom
#'   (`M_eff`).
#' @return A list with `method`, `df_resid`, `n_genes`, and `rationale`.
#' @export
#' @examples
#' select_network_method(n_genes = 500, df_resid = 40)
#' select_network_method(n_genes = 500, df_resid = 95)
#' select_network_method(n_genes = 500, df_resid = 250)
select_network_method <- function(n_genes, df_resid) {
  n_genes <- as.integer(n_genes)
  df_resid <- as.integer(df_resid)
  if (is.na(n_genes) || n_genes < 2L || is.na(df_resid) || df_resid < 2L) {
    stop("n_genes and df_resid must be integers >= 2", call. = FALSE)
  }

  if (df_resid < 80L) {
    method <- "pcor_shrink"
    rationale <- "df_resid < 80: quantized/Laplace MDL tends to collapse to 0 edges; shrunk partial correlations + weighted SBM/PP preserves module recovery."
  } else if (df_resid < 120L) {
    method <- "shrink_cov"
    rationale <- "80 <= df_resid < 120: Ledoit-Wolf shrunk covariance + continuous Laplace PseudoNormal balances N >> M stability and precision."
  } else {
    method <- "mdl_cov"
    rationale <- "df_resid >= 120: unshrunk empirical covariance PseudoNormal + quantized MDL and merge-split SBM recovers sparse edges and hierarchical blocks."
  }

  list(
    method = method,
    df_resid = df_resid,
    n_genes = n_genes,
    rationale = rationale
  )
}

.run_dynamics_fit <- function(Z, kind, nested, xdelta, xl1, refresh_every,
                              merge_split, niter, nsamples) {
  if (kind == "mdl_cov") {
    st <- rgraphtool::pseudo_normal_block_state(
      Z, positive = TRUE, nested = isTRUE(nested),
      xdelta = xdelta, tdelta = c(xdelta, xdelta)
    )
    rgraphtool::reconstruct_dynamics(
      st, niter = as.integer(niter), nsamples = as.integer(nsamples),
      sbm = TRUE, xdist = TRUE, tdist = TRUE,
      xl1 = if (is.null(xl1)) 1.0 else xl1, tl1 = c(0.1, 0.1),
      refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
    )
  } else {
    sh <- rgraphtool::shrinkage_covariance(Z, target = "diagonal")
    st <- rgraphtool::pseudo_normal_block_state(
      cov = sh$cov, n_eff = sh$n_obs,
      positive = TRUE, nested = isTRUE(nested),
      xdelta = xdelta, tdelta = c(xdelta, xdelta)
    )
    rgraphtool::reconstruct_dynamics(
      st, niter = as.integer(niter), nsamples = as.integer(nsamples),
      sbm = TRUE, xdist = FALSE, tdist = FALSE,
      xl1 = if (is.null(xl1)) 0.25 else xl1, tl1 = 0.1,
      refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
    )
  }
}

#' Fit a regime-aware gene co-expression network and SBM hierarchy
#'
#' High-level entry point wrapping covariate orthogonalization, two-stage
#' automatic model selection (Stage 1 graph estimator with 0-edge collapse
#' guardrail when `method = "auto"` and `fallback = TRUE`; Stage 2 community
#' structure selection across general SBMs, assortative planted-partition
#' modules, and the `B = 1` null model), and module eigengene extraction.
#'
#' @param expr Numeric `N x M` expression matrix (genes x samples), a
#'   `SummarizedExperiment` (including `DESeqTransform`), or a `DGEList`.
#' @param col_data Optional `data.frame` of sample metadata when `design` is a
#'   formula. Extracted automatically from Bioconductor containers when omitted.
#' @param design Optional nuisance formula or `M x p` design matrix to project
#'   out via [project_fixed_effects()] before inference.
#' @param assay Optional assay name or index when `expr` is a
#'   `SummarizedExperiment`.
#' @param method Inference backend: `"auto"` (default, chooses via
#'   [select_network_method()] with automatic collapse guardrail if `fallback`
#'   is `TRUE`), `"mdl_cov"`, `"shrink_cov"`, or `"pcor_shrink"`.
#' @param blocks Community block structure: `"auto"` (default, compares general
#'   SBMs, assortative planted-partition modules, and the `B = 1` null model
#'   when `method = "pcor_shrink"`, or uses the coupled nested SBM for
#'   covariance-based `PseudoNormal`), `"general"` (full block-affinity SBM,
#'   hierarchical when `nested = TRUE`), or `"modular"` (strictly assortative
#'   planted-partition co-expression modules via [compare_expression_models()]).
#' @param nested Logical; whether `"general"` SBMs should be hierarchical
#'   (`TRUE`, default) or flat (`FALSE`).
#' @param fallback Logical; when `method = "auto"`, automatically fall back from
#'   `"mdl_cov"` to `"shrink_cov"` to `"pcor_shrink"` if reconstruction
#'   collapses to `0` edges (default `TRUE`).
#' @param degree_corrected Logical; whether to use degree-corrected block models
#'   (default `TRUE`).
#' @param degree_prior Degree sequence prior (`"distributed"` or `"uniform"`).
#' @param weight_model Edge-weight likelihood mode when `method = "pcor_shrink"`:
#'   `"magnitude"` (default, positive `abs(atanh(pcor))` with
#'   `"real-exponential"` to avoid bimodal sign-splitting artifacts on
#'   two-sided `abs(pcor)`-thresholded graphs), `"signed"` (signed `atanh(pcor)`
#'   with `"real-normal"`), or `"unweighted"` (topology only).
#' @param density Target upper-triangle edge density when `method = "pcor_shrink"`
#'   (default `0.02`).
#' @param transform Row scaling/transformation applied to input residuals:
#'   `"zscore"` (default), `"nonparanormal"`, or `"none"`.
#' @param xdelta Quantization precision for edge weights in `PseudoNormal`
#'   (default `1e-3`).
#' @param xl1 Optional L1 weight penalty (`NULL` uses `1.0` for `"mdl_cov"`
#'   and `0.25` for `"shrink_cov"`).
#' @param refresh_every Active-set candidate refresh cadence in Phase 1
#'   (default `3L`).
#' @param merge_split Whether to enable `DynBlockPrior::merge_split_sweep()`
#'   during dynamics reconstruction (default `TRUE`).
#' @param niter Number of greedy reconstruction iterations (default `25L`).
#' @param nsamples Number of Phase 2 posterior samples (default `0L`).
#' @param nthreads Optional number of OpenMP/C++ threads (`NULL` leaves the
#'   current `rgraphtool` setting unchanged).
#' @param min_module_size Minimum module size passed to [module_eigengenes()]
#'   (default `2L`).
#' @param polish Optional post-fit SBM refinement via [polish_network()]:
#'   `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or `"restarts"`.
#' @param polish_args Optional named list of arguments forwarded to
#'   [polish_network()].
#' @return An S3 object of class `"gensbm_network"` containing `method`,
#'   `block_structure`, `model`, `df_resid`, `n_genes`, `genes`, `edges`,
#'   `blocks`, `blocks_l1`, `graph`, `state`, `entropy`, `is_modular`,
#'   `model_comparison`, `fallback_from`, `weight_attr`, `weight_type`,
#'   `eigengenes`, and `projection`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 25L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(cbind(1:9, 2:10), cbind(11:19, 12:20)))
#' expr <- rgraphtool::simulate_normal_dynamics(
#'   g_true, weights = 0.5, sigma = 0.7, n_samples = M, burnin = 80L,
#'   mode = "equilibrium"
#' )
#' rownames(expr) <- paste0("Gene", seq_len(N))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.15)
#' net
fit_expression_network <- function(expr, col_data = NULL, design = NULL,
                                   assay = NULL,
                                   method = c("auto", "mdl_cov", "shrink_cov", "pcor_shrink"),
                                   blocks = c("auto", "general", "modular"),
                                   nested = TRUE,
                                   fallback = TRUE,
                                   degree_corrected = TRUE,
                                   degree_prior = c("distributed", "uniform"),
                                   weight_model = c("magnitude", "signed", "unweighted"),
                                   density = 0.02,
                                   transform = c("zscore", "nonparanormal", "none"),
                                   xdelta = 1e-3, xl1 = NULL,
                                   refresh_every = 3L, merge_split = TRUE,
                                   niter = 25L, nsamples = 0L,
                                   nthreads = NULL, min_module_size = 2L,
                                   polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
                                   polish_args = list()) {
  method <- match.arg(method)
  blocks <- match.arg(blocks)
  degree_prior <- match.arg(degree_prior)
  weight_model <- match.arg(weight_model)
  transform <- match.arg(transform)
  polish <- match.arg(polish)

  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  N <- nrow(mat)
  genes <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(N))
  rownames(mat) <- genes

  proj <- NULL
  if (!is.null(design)) {
    proj <- project_fixed_effects(mat, design = design, col_data = col_data,
                                  transform = transform)
    Z <- proj$residuals
  } else {
    Z <- .transform_rows(mat, transform = transform)
  }
  df_resid <- ncol(Z)

  method_requested <- method
  fallback_from <- NULL
  if (method == "auto") {
    method <- select_network_method(N, df_resid)$method
  }

  rec <- NULL
  if (method %in% c("mdl_cov", "shrink_cov")) {
    if (!is.null(nthreads)) {
      old_nt <- rgraphtool::rgraphtool_num_threads()
      rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
      on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
    }

    dyn_nested <- if (blocks == "general") isTRUE(nested) else TRUE
    rec <- .run_dynamics_fit(
      Z, kind = method, nested = dyn_nested, xdelta = xdelta, xl1 = xl1,
      refresh_every = refresh_every, merge_split = merge_split,
      niter = niter, nsamples = nsamples
    )

    if (method_requested == "auto" && isTRUE(fallback)) {
      if (method == "mdl_cov" && nrow(rec$edges) == 0L) {
        message("gensbm: 'mdl_cov' returned 0 edges at df_resid = ", df_resid,
                "; falling back to 'shrink_cov'.")
        fallback_from <- c(fallback_from, "mdl_cov")
        method <- "shrink_cov"
        rec <- .run_dynamics_fit(
          Z, kind = "shrink_cov", nested = dyn_nested, xdelta = xdelta, xl1 = NULL,
          refresh_every = refresh_every, merge_split = merge_split,
          niter = niter, nsamples = nsamples
        )
      }
      if (method == "shrink_cov" && nrow(rec$edges) == 0L) {
        message("gensbm: 'shrink_cov' returned 0 edges at df_resid = ", df_resid,
                "; falling back to 'pcor_shrink'.")
        fallback_from <- c(fallback_from, "shrink_cov")
        method <- "pcor_shrink"
        rec <- NULL
      }
    }
  }

  model_comparison <- NULL
  w_prop <- NULL
  w_type <- NULL
  if (method %in% c("mdl_cov", "shrink_cov")) {
    edges_raw <- rec$edges
    edges <- data.frame(
      from = as.integer(edges_raw$from),
      to = as.integer(edges_raw$to),
      from_gene = genes[as.integer(edges_raw$from)],
      to_gene = genes[as.integer(edges_raw$to)],
      weight = as.numeric(edges_raw$weight),
      stringsAsFactors = FALSE
    )
    g <- rec$graph

    if (blocks == "modular" && nrow(edges) > 0L) {
      w_aligned <- .align_edge_weights_to_graph(
        g, edges$from, edges$to, edges$weight
      )
      w_type <- "real-normal"
      model_comparison <- compare_expression_models(
        g,
        models = c("pp", "pp_uniform", "null"),
        weights = w_aligned, types = w_type,
        degree_corrected = degree_corrected, degree_prior = degree_prior,
        method = "map", nthreads = nthreads
      )
      fit_state <- model_comparison$best_state
      used_model <- model_comparison$best_model
      is_modular <- model_comparison$is_modular
      entropy <- model_comparison$summary$description_length[1L]
      block_vec <- if (used_model == "null") rep.int(1L, N) else as.integer(fit_state$blocks)
      blocks_l1 <- NULL
    } else {
      block_vec <- .project_bs_level(rec$state$bs, level = 0L)
      blocks_l1 <- if (length(rec$state$bs) >= 2L) {
        .project_bs_level(rec$state$bs, level = 1L)
      } else {
        NULL
      }
      fit_state <- rec$state
      entropy <- rec$entropy
      used_model <- if (isTRUE(dyn_nested)) "sbm_nested" else "sbm_flat"
      is_modular <- (nrow(edges) > 0L) && (length(unique(block_vec)) > 1L)
      w_type <- "real-normal"
    }
  } else {
    if (requireNamespace("corpcor", quietly = TRUE)) {
      pcor_mat <- unclass(corpcor::pcor.shrink(t(Z), verbose = FALSE))
    } else {
      cov_sh <- rgraphtool::shrinkage_covariance(Z, target = "diagonal")$cov
      prec <- solve(cov_sh)
      d_inv <- 1 / sqrt(pmax(diag(prec), 1e-12))
      pcor_mat <- -prec * tcrossprod(d_inv)
    }
    diag(pcor_mat) <- 0
    ut <- which(upper.tri(pcor_mat))
    vals <- pcor_mat[ut]
    k_keep <- max(1L, min(length(vals), as.integer(round(density * length(vals)))))
    ord <- order(abs(vals), decreasing = TRUE)[seq_len(k_keep)]
    keep_idx <- ut[ord]
    rc <- arrayInd(keep_idx, dim(pcor_mat))
    w <- as.numeric(vals[ord])
    zf <- atanh(pmin(pmax(w, -0.999), 0.999))
    abs_zf <- abs(zf)

    g <- rgraphtool::graph_create(N, directed = FALSE)
    rgraphtool::graph_add_edges(
      g, rc, properties = list(weight = w, z_pcor = zf, abs_z_pcor = abs_zf)
    )

    use_weighted <- weight_model != "unweighted"
    w_prop <- switch(
      weight_model,
      magnitude = "abs_z_pcor",
      signed = "z_pcor",
      unweighted = NULL
    )
    w_type <- switch(
      weight_model,
      magnitude = "real-exponential",
      signed = "real-normal",
      unweighted = NULL
    )

    if (blocks %in% c("auto", "modular")) {
      cand_models <- if (blocks == "auto") {
        c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null")
      } else {
        c("pp", "pp_uniform", "null")
      }
      model_comparison <- compare_expression_models(
        g,
        models = cand_models,
        weights = w_prop, types = w_type, weighted = use_weighted,
        degree_corrected = degree_corrected, degree_prior = degree_prior,
        method = "map", nthreads = nthreads
      )
      fit_state <- model_comparison$best_state
      used_model <- model_comparison$best_model
      is_modular <- model_comparison$is_modular
      entropy <- model_comparison$summary$description_length[1L]
      if (used_model == "sbm_nested") {
        block_vec <- as.integer(rgraphtool::nested_project(fit_state, level = 0L))
        blocks_l1 <- if (length(fit_state$levels) >= 2L) {
          as.integer(rgraphtool::nested_project(fit_state, level = 1L))
        } else {
          NULL
        }
      } else if (used_model == "null") {
        block_vec <- rep.int(1L, N)
        blocks_l1 <- NULL
      } else {
        block_vec <- as.integer(fit_state$blocks)
        blocks_l1 <- NULL
      }
    } else {
      if (isTRUE(nested)) {
        if (use_weighted) {
          fit_state <- rgraphtool::minimize_nested_weighted_blockmodel_dl(
            g, weights = w_prop, types = w_type,
            degree_corrected = degree_corrected, degree_prior = degree_prior,
            nthreads = nthreads
          )
        } else {
          fit_state <- rgraphtool::minimize_nested_blockmodel_dl(
            g, degree_corrected = degree_corrected, degree_prior = degree_prior,
            nthreads = nthreads
          )
        }
        block_vec <- as.integer(rgraphtool::nested_project(fit_state, level = 0L))
        blocks_l1 <- if (length(fit_state$levels) >= 2L) {
          as.integer(rgraphtool::nested_project(fit_state, level = 1L))
        } else {
          NULL
        }
        entropy <- fit_state$fit$description_length
        used_model <- "sbm_nested"
      } else {
        if (use_weighted) {
          fit_state <- rgraphtool::minimize_weighted_blockmodel_dl(
            g, weights = w_prop, types = w_type,
            degree_corrected = degree_corrected, degree_prior = degree_prior,
            nthreads = nthreads
          )
        } else {
          fit_state <- rgraphtool::minimize_blockmodel_dl(
            g, degree_corrected = degree_corrected, degree_prior = degree_prior,
            nthreads = nthreads
          )
        }
        block_vec <- as.integer(fit_state$blocks)
        blocks_l1 <- NULL
        entropy <- fit_state$fit$description_length
        used_model <- "sbm_flat"
      }
      null_w <- if (use_weighted) {
        as.numeric(rgraphtool::graph_edge_property(g, w_prop))
      } else {
        NULL
      }
      null_dl <- .null_block_state(
        g, weights = null_w,
        types = if (use_weighted) w_type else "real-normal",
        degree_corrected = degree_corrected, degree_prior = degree_prior
      )$dl
      is_modular <- (length(unique(block_vec)) > 1L) && (entropy < null_dl)
    }

    edges <- data.frame(
      from = as.integer(rc[, 1L]),
      to = as.integer(rc[, 2L]),
      from_gene = genes[as.integer(rc[, 1L])],
      to_gene = genes[as.integer(rc[, 2L])],
      weight = w,
      z_pcor = zf,
      stringsAsFactors = FALSE
    )
  }

  me <- module_eigengenes(mat, block_vec, min_size = min_module_size)

  out <- structure(
    list(
      method = method,
      block_structure = blocks,
      model = used_model,
      df_resid = df_resid,
      n_genes = N,
      genes = genes,
      edges = edges,
      blocks = block_vec,
      blocks_l1 = blocks_l1,
      graph = g,
      state = fit_state,
      entropy = entropy,
      is_modular = is_modular,
      model_comparison = model_comparison,
      fallback_from = fallback_from,
      weight_attr = w_prop,
      weight_type = w_type,
      bs_samples = if (!is.null(rec)) rec$bs_samples else NULL,
      eigengenes = me,
      projection = proj
    ),
    class = "gensbm_network"
  )
  if (polish != "none") {
    out <- do.call(
      polish_network,
      c(list(network = out, method = polish, expr = mat,
             min_module_size = min_module_size, nthreads = nthreads),
        polish_args)
    )
  }
  out
}

#' @noRd
#' @export
print.gensbm_network <- function(x, ...) {
  b0 <- length(unique(x$blocks))
  b1_txt <- if (!is.null(x$blocks_l1)) {
    sprintf(", B1 = %d", length(unique(x$blocks_l1)))
  } else {
    ""
  }
  null_txt <- if (!isTRUE(x$is_modular)) " [null: no modular structure]" else ""
  fb_txt <- if (!is.null(x$fallback_from)) {
    sprintf(" [fallback from %s]", paste(x$fallback_from, collapse = " -> "))
  } else {
    ""
  }
  pol_txt <- if (!is.null(x$polish)) {
    sprintf(" [polished: %s, dS = %.2f]", x$polish$method, x$polish$dS)
  } else {
    ""
  }
  cat(sprintf(
    "<gensbm_network (%s, %s): %d genes, %d edges, B0 = %d%s, df_resid = %d, DL = %.2f%s%s%s>\n",
    x$method, x$model, x$n_genes, nrow(x$edges), b0, b1_txt,
    x$df_resid, x$entropy, null_txt, fb_txt, pol_txt
  ))
  invisible(x)
}
