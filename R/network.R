#' Select the recommended co-expression network inference regime
#'
#' Chooses the empirical inference method based on residual degrees of freedom
#' (`df_resid`): `"pcor_shrink"` for very small cohorts (`df_resid < 80`),
#' `"shrink_gram"` for transitional sample sizes (`80 <= df_resid < 120`),
#' and `"mdl_gram"` for moderate-to-large cohorts (`df_resid >= 120`).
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
    method <- "shrink_gram"
    rationale <- "80 <= df_resid < 120: Ledoit-Wolf shrunk covariance + continuous Laplace Gram PseudoNormal balances N >> M stability and precision."
  } else {
    method <- "mdl_gram"
    rationale <- "df_resid >= 120: unshrunk sufficient-statistic Gram PseudoNormal + quantized MDL and merge-split SBM recovers sparse edges and hierarchical blocks."
  }

  list(
    method = method,
    df_resid = df_resid,
    n_genes = n_genes,
    rationale = rationale
  )
}

#' Fit a regime-aware gene co-expression network and SBM hierarchy
#'
#' High-level entry point wrapping covariate orthogonalization, regime-aware
#' network estimation (`"pcor_shrink"`, `"shrink_gram"`, or `"mdl_gram"`),
#' stochastic block model (SBM) or planted-partition (PP) community detection,
#' and module eigengene extraction.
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
#'   [select_network_method()]), `"mdl_gram"`, `"shrink_gram"`, or
#'   `"pcor_shrink"`.
#' @param model Community model used when `method = "pcor_shrink"`:
#'   `"nested_sbm"` (default), `"sbm"`, or `"pp"` (planted partition).
#' @param density Target upper-triangle edge density when `method = "pcor_shrink"`
#'   (default `0.02`).
#' @param transform Row scaling/transformation applied to input residuals:
#'   `"zscore"` (default), `"nonparanormal"`, or `"none"`.
#' @param xdelta Quantization precision for edge weights in `PseudoNormal`
#'   (default `1e-3`).
#' @param xl1 Optional L1 weight penalty (`NULL` uses `1.0` for `"mdl_gram"`
#'   and `0.25` for `"shrink_gram"`).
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
#' @return An S3 object of class `"gensbm_network"` containing `method`, `model`,
#'   `df_resid`, `n_genes`, `genes`, `edges`, `blocks`, `blocks_l1`, `graph`,
#'   `state`, `entropy`, `eigengenes`, and `projection`.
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
                                   method = c("auto", "mdl_gram", "shrink_gram", "pcor_shrink"),
                                   model = c("nested_sbm", "sbm", "pp"),
                                   density = 0.02,
                                   transform = c("zscore", "nonparanormal", "none"),
                                   xdelta = 1e-3, xl1 = NULL,
                                   refresh_every = 3L, merge_split = TRUE,
                                   niter = 25L, nsamples = 0L,
                                   nthreads = NULL, min_module_size = 2L) {
  method <- match.arg(method)
  model <- match.arg(model)
  transform <- match.arg(transform)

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

  if (method == "auto") {
    method <- select_network_method(N, df_resid)$method
  }

  if (method %in% c("mdl_gram", "shrink_gram")) {
    if (!is.null(nthreads)) {
      old_nt <- rgraphtool::rgraphtool_num_threads()
      rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
      on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
    }
    if (method == "mdl_gram") {
      st <- rgraphtool::pseudo_normal_block_state(
        Z, positive = TRUE, nested = TRUE,
        xdelta = xdelta, tdelta = c(xdelta, xdelta)
      )
      rec <- rgraphtool::reconstruct_dynamics(
        st, niter = as.integer(niter), nsamples = as.integer(nsamples),
        sbm = TRUE, xdist = TRUE, tdist = TRUE,
        xl1 = if (is.null(xl1)) 1.0 else xl1, tl1 = c(0.1, 0.1),
        refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
      )
    } else {
      sh <- rgraphtool::shrinkage_covariance(Z, target = "diagonal")
      st <- rgraphtool::pseudo_normal_block_state(
        cov = sh$cov, n_eff = sh$n_obs,
        positive = TRUE, nested = TRUE,
        xdelta = xdelta, tdelta = c(xdelta, xdelta)
      )
      rec <- rgraphtool::reconstruct_dynamics(
        st, niter = as.integer(niter), nsamples = as.integer(nsamples),
        sbm = TRUE, xdist = FALSE, tdist = FALSE,
        xl1 = if (is.null(xl1)) 0.25 else xl1, tl1 = 0.1,
        refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
      )
    }

    blocks <- .project_bs_level(rec$state$bs, level = 0L)
    blocks_l1 <- if (length(rec$state$bs) >= 2L) {
      .project_bs_level(rec$state$bs, level = 1L)
    } else {
      NULL
    }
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
    fit_state <- rec$state
    entropy <- rec$entropy
    used_model <- "nested_sbm"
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

    g <- rgraphtool::graph_create(N, directed = FALSE)
    rgraphtool::graph_add_edges(g, rc, properties = list(weight = w, z_pcor = zf))

    if (model == "nested_sbm") {
      fit_state <- rgraphtool::minimize_nested_weighted_blockmodel_dl(
        g, weights = "z_pcor", types = "real-normal",
        degree_corrected = TRUE, nthreads = nthreads
      )
      blocks <- as.integer(rgraphtool::nested_project(fit_state, level = 0L))
      blocks_l1 <- if (length(fit_state$levels) >= 2L) {
        as.integer(rgraphtool::nested_project(fit_state, level = 1L))
      } else {
        NULL
      }
      entropy <- fit_state$fit$description_length
    } else if (model == "sbm") {
      fit_state <- rgraphtool::minimize_weighted_blockmodel_dl(
        g, weights = "z_pcor", types = "real-normal",
        degree_corrected = TRUE, nthreads = nthreads
      )
      blocks <- as.integer(fit_state$blocks)
      blocks_l1 <- NULL
      entropy <- fit_state$fit$description_length
    } else {
      fit_state <- rgraphtool::minimize_pp_blockmodel_dl(
        g, weights = "z_pcor", types = "real-normal",
        degree_corrected = TRUE
      )
      blocks <- as.integer(fit_state$blocks)
      blocks_l1 <- NULL
      entropy <- fit_state$fit$description_length
    }

    edges <- data.frame(
      from = as.integer(rc[, 1L]),
      to = as.integer(rc[, 2L]),
      from_gene = genes[as.integer(rc[, 1L])],
      to_gene = genes[as.integer(rc[, 2L])],
      weight = w,
      stringsAsFactors = FALSE
    )
    used_model <- model
  }

  me <- module_eigengenes(mat, blocks, min_size = min_module_size)

  structure(
    list(
      method = method,
      model = used_model,
      df_resid = df_resid,
      n_genes = N,
      genes = genes,
      edges = edges,
      blocks = blocks,
      blocks_l1 = blocks_l1,
      graph = g,
      state = fit_state,
      entropy = entropy,
      eigengenes = me,
      projection = proj
    ),
    class = "gensbm_network"
  )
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
  cat(sprintf(
    "<gensbm_network (%s, %s): %d genes, %d edges, B0 = %d%s, df_resid = %d, DL = %.2f>\n",
    x$method, x$model, x$n_genes, nrow(x$edges), b0, b1_txt, x$df_resid, x$entropy
  ))
  invisible(x)
}
