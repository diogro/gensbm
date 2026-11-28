# Within-condition Bayesian model selection and weight-model comparison.

.align_edge_weights_to_graph <- function(g, from, to, weights) {
  ed <- rgraphtool::graph_edges(g)
  if (nrow(ed) == 0L) {
    return(numeric(0))
  }
  g_key <- paste(
    pmin(as.integer(ed[, 1L]), as.integer(ed[, 2L])),
    pmax(as.integer(ed[, 1L]), as.integer(ed[, 2L])),
    sep = ":"
  )
  e_key <- paste(
    pmin(as.integer(from), as.integer(to)),
    pmax(as.integer(from), as.integer(to)),
    sep = ":"
  )
  idx <- match(g_key, e_key)
  if (anyNA(idx)) {
    stop("Edge weight table does not match graph edges", call. = FALSE)
  }
  as.numeric(weights)[idx]
}

.extract_graph_and_weights <- function(network, weights = NULL, types = NULL,
                                       weighted = TRUE) {
  if (inherits(network, "gensbm_network")) {
    g <- network$graph
  } else if (inherits(network, "rgraphtool_graph")) {
    g <- network
  } else {
    stop("network must be a gensbm_network or rgraphtool_graph object", call. = FALSE)
  }

  if (!isTRUE(weighted)) {
    return(list(graph = g, weights = NULL, types = NULL, weighted = FALSE))
  }

  # A network fitted with a topology-only weight model is compared unweighted
  # unless the caller explicitly supplies weights.
  if (is.null(weights) && inherits(network, "gensbm_network") &&
      network$weight_model %in% c("unweighted", "topology")) {
    return(list(graph = g, weights = NULL, types = NULL, weighted = FALSE))
  }

  props <- rgraphtool::graph_edge_properties(g)
  resolved_type <- types
  params_out <- NULL

  if (is.character(weights) && length(weights) > 1L) {
    # several covariates (e.g. |z| and sign): an edges x K matrix in graph order
    w <- do.call(cbind, lapply(weights, function(p) as.numeric(rgraphtool::graph_edge_property(g, p))))
    if (is.null(resolved_type)) {
      stop("types must be given for several weight properties", call. = FALSE)
    }
    return(list(graph = g, weights = w, types = resolved_type, weighted = TRUE, params = NULL))
  }

  if (is.null(weights)) {
    if (inherits(network, "gensbm_network") &&
        length(network$weight_attr) > 1L &&
        all(network$weight_attr %in% props)) {
      w <- do.call(cbind, lapply(network$weight_attr,
                                 function(p) as.numeric(rgraphtool::graph_edge_property(g, p))))
      return(list(graph = g, weights = w,
                  types = if (is.null(resolved_type)) network$weight_type else resolved_type,
                  weighted = TRUE, params = network$weight_params))
    } else if (inherits(network, "gensbm_network") &&
        !is.null(network$weight_attr) &&
        network$weight_attr %in% props) {
      w <- as.numeric(rgraphtool::graph_edge_property(g, network$weight_attr))
      params_out <- network$weight_params
      if (is.null(resolved_type)) {
        resolved_type <- if (!is.null(network$weight_type)) {
          network$weight_type
        } else if (identical(network$weight_attr, "abs_z_pcor")) {
          "real-exponential"
        } else {
          "real-normal"
        }
      }
    } else if ("abs_z_pcor" %in% props) {
      w <- as.numeric(rgraphtool::graph_edge_property(g, "abs_z_pcor"))
      if (is.null(resolved_type)) resolved_type <- "real-exponential"
    } else if ("z_pcor" %in% props) {
      w <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
      if (is.null(resolved_type)) resolved_type <- "real-normal"
    } else if ("weight" %in% props) {
      w <- as.numeric(rgraphtool::graph_edge_property(g, "weight"))
      if (is.null(resolved_type)) resolved_type <- "real-normal"
    } else if (inherits(network, "gensbm_network") &&
               !is.null(network$edges$weight) &&
               nrow(network$edges) == rgraphtool::graph_num_edges(g)) {
      w <- .align_edge_weights_to_graph(
        g, network$edges$from, network$edges$to, network$edges$weight
      )
      if (is.null(resolved_type)) resolved_type <- "real-normal"
    } else {
      w <- NULL
    }
  } else if (is.character(weights) && length(weights) == 1L) {
    w <- as.numeric(rgraphtool::graph_edge_property(g, weights))
    if (is.null(resolved_type)) {
      resolved_type <- if (identical(weights, "abs_z_pcor")) {
        "real-exponential"
      } else {
        "real-normal"
      }
    }
  } else {
    w <- as.numeric(weights)
    if (inherits(network, "gensbm_network")) {
      # Numeric vectors are read in `network$edges` row order (the table users
      # see); rgraphtool stores edges in canonical (source, target) order.
      if (length(w) != nrow(network$edges)) {
        stop("Numeric `weights` must have one value per row of network$edges (",
             nrow(network$edges), "), got ", length(w), call. = FALSE)
      }
      w <- .align_edge_weights_to_graph(
        g, network$edges$from, network$edges$to, w
      )
    } else if (length(w) != rgraphtool::graph_num_edges(g)) {
      stop("Numeric `weights` must have one value per graph edge, in ",
           "rgraphtool::graph_edges() order", call. = FALSE)
    }
    if (is.null(resolved_type)) resolved_type <- "real-normal"
  }

  list(
    graph = g,
    weights = w,
    types = resolved_type,
    weighted = !is.null(w) && length(w) > 0L,
    params = params_out
  )
}

.null_block_state <- function(graph, weights = NULL, types = "real-normal",
                              params = "microcanonical",
                              degree_corrected = TRUE,
                              degree_prior = "distributed") {
  N <- rgraphtool::graph_num_vertices(graph)
  b_null <- rep.int(1L, N)
  if (!is.null(weights)) {
    st <- rgraphtool::weighted_block_state(
      graph, weights = weights, types = types, params = params,
      blocks = b_null, degree_corrected = degree_corrected,
      degree_prior = degree_prior
    )
    dl <- rgraphtool::weighted_description_length(st)
  } else {
    st <- rgraphtool::block_state(
      graph, blocks = b_null, degree_corrected = degree_corrected
    )
    dl <- rgraphtool::block_description_length(st, degree_prior = degree_prior)
  }
  list(state = st, dl = dl)
}

#' Compare stochastic block model classes and the B = 1 null model
#'
#' Compares hierarchical (`"sbm_nested"`), flat (`"sbm_flat"`), planted-partition
#' (`"pp"`, `"pp_uniform"`), and homogeneous single-block (`"null"`, $B = 1$)
#' models on an inferred co-expression network via minimum description length
#' (`method = "map"`) or Bayesian marginal likelihood (`method = "posterior"`).
#'
#' @param network A `gensbm_network` object returned by
#'   [fit_expression_network()], or an `rgraphtool_graph`.
#' @param models Character vector of candidate models from
#'   `c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null")`.
#' @param weights Optional numeric edge-weight vector or edge property name.
#'   When `NULL` and `weighted = TRUE`, prefers `network$weight_attr` (or
#'   `"abs_z_pcor"`, `"z_pcor"`, `"weight"` in that order); a network fitted
#'   with `weight_model = "unweighted"` is compared unweighted. A numeric
#'   vector is read in `network$edges` row order for a `gensbm_network`, and
#'   in [rgraphtool::graph_edges()] order for an `rgraphtool_graph`.
#' @param types Optional edge covariate likelihood type passed to `rgraphtool`.
#'   When `NULL` (default), inferred from the selected weight attribute
#'   (`"real-exponential"` for `"abs_z_pcor"`, otherwise `"real-normal"`).
#' @param params Edge covariate parameter mode (default `"microcanonical"`).
#' @param weighted Logical; whether to include edge weights (default `TRUE`).
#' @param degree_corrected Logical; whether to use degree-corrected SBMs
#'   (default `TRUE`).
#' @param degree_prior Degree sequence prior (`"distributed"` or `"uniform"`).
#' @param method Comparison criterion: `"map"` (description length) or
#'   `"posterior"` (marginal likelihood via `rgraphtool::model_evidence()`).
#' @param evidence_method Evidence estimator when `method = "posterior"`
#'   (`"variational"` or `"importance"`).
#' @param nruns Number of greedy restarts per model class (default `5L`); the
#'   best run is kept.
#' @param cores Number of worker processes running the `nruns` starts in
#'   parallel (see [fit_expression_network()]).
#' @param nsamples Posterior MCMC samples when `method = "posterior"`.
#' @param thin Thinning interval when `method = "posterior"`.
#' @param burnin Burn-in sweeps when `method = "posterior"`.
#' @param mle Whether to initialize posterior sampling at MLE when
#'   `method = "posterior"`.
#' @param B_min,B_max Minimum and maximum number of blocks for non-null models.
#' @param refine Logical; whether to run local merge-split refinement.
#' @param nthreads Optional number of OpenMP/C++ threads (`NULL` leaves the
#'   current `rgraphtool` setting unchanged).
#' @return An S3 object of class `"gensbm_model_comparison"` containing `summary`,
#'   `best_model`, `best_state`, `states`, `log_bayes_factors`, `is_modular`,
#'   `log_bf_vs_null`, `weighted`, `types`, `degree_corrected`, `degree_prior`,
#'   `method`, and `evidence_method`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 24L
#' M <- 36L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(
#'   g_true,
#'   rbind(t(combn(1:8, 2L)), t(combn(9:16, 2L)), t(combn(17:24, 2L)))
#' )
#' expr <- rgraphtool::simulate_normal_dynamics(
#'   g_true, weights = 0.35, sigma = 0.7, n_samples = M, burnin = 80L,
#'   mode = "equilibrium"
#' )
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' cmp <- compare_expression_models(net)
#' cmp
compare_expression_models <- function(network,
                                      models = c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null"),
                                      weights = NULL,
                                      types = NULL,
                                      params = "microcanonical",
                                      weighted = TRUE,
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
                                      nthreads = NULL) {
  degree_prior <- match.arg(degree_prior)
  method <- match.arg(method)
  evidence_method <- match.arg(evidence_method)

  valid_models <- c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null")
  if (!is.character(models) || length(models) == 0L || anyNA(models) ||
      any(!models %in% valid_models)) {
    stop("models must be a non-empty subset of: ",
         paste(valid_models, collapse = ", "), call. = FALSE)
  }
  models <- unique(models)

  if (!is.null(nthreads)) {
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }

  ext <- .extract_graph_and_weights(
    network, weights = weights, types = types, weighted = weighted
  )
  g <- ext$graph
  w_vec <- ext$weights
  types_use <- ext$types
  use_weighted <- isTRUE(ext$weighted)
  # covariate parameters stored on the network (e.g. the sign's binomial N = 1)
  if (identical(params, "microcanonical") && !is.null(ext$params)) params <- ext$params

  if (rgraphtool::graph_num_edges(g) == 0L) {
    null_res <- .null_block_state(
      g, weights = NULL,
      types = if (!is.null(types_use)) types_use else "real-normal",
      params = params,
      degree_corrected = degree_corrected, degree_prior = degree_prior
    )
    tab <- data.frame(
      model = "null",
      B = 1L,
      description_length = 0,
      posterior_entropy = if (method == "posterior") 0 else NA_real_,
      neg_log_evidence = 0,
      delta = 0,
      posterior_weight = 1,
      log_bf_vs_null = 0,
      stringsAsFactors = FALSE
    )
    lbf <- matrix(0, nrow = 1L, ncol = 1L, dimnames = list("null", "null"))
    return(structure(
      list(
        summary = tab,
        best_model = "null",
        best_state = null_res$state,
        states = list(null = null_res$state),
        log_bayes_factors = lbf,
        is_modular = FALSE,
        log_bf_vs_null = 0,
        weighted = FALSE,
        types = NULL,
        degree_corrected = degree_corrected,
        degree_prior = degree_prior,
        method = method,
        evidence_method = if (method == "posterior") evidence_method else NULL
      ),
      class = "gensbm_model_comparison"
    ))
  }

  non_null <- setdiff(models, "null")
  states <- list()
  rows <- list()

  if (length(non_null) > 0L) {
    if (use_weighted) {
      cmp <- rgraphtool::compare_assortative_models(
        g, models = non_null, degree_corrected = degree_corrected,
        degree_prior = degree_prior, weights = w_vec, types = types_use,
        params = params, method = method, evidence_method = evidence_method,
        nruns = as.integer(nruns), cores = .gensbm_cores(cores),
        nsamples = as.integer(nsamples),
        thin = as.integer(thin), burnin = burnin, mle = isTRUE(mle),
        B_min = B_min, B_max = B_max, refine = isTRUE(refine)
      )
    } else {
      cmp <- rgraphtool::compare_assortative_models(
        g, models = non_null, degree_corrected = degree_corrected,
        degree_prior = degree_prior, method = method,
        evidence_method = evidence_method, nruns = as.integer(nruns),
        cores = .gensbm_cores(cores),
        nsamples = as.integer(nsamples), thin = as.integer(thin),
        burnin = burnin, mle = isTRUE(mle),
        B_min = B_min, B_max = B_max, refine = isTRUE(refine)
      )
    }
    states <- cmp$states
    rows[[length(rows) + 1L]] <- cmp$summary[, c(
      "model", "B", "description_length", "posterior_entropy", "neg_log_evidence"
    ), drop = FALSE]
  }

  if ("null" %in% models) {
    null_res <- .null_block_state(
      g, weights = if (use_weighted) w_vec else NULL,
      types = if (!is.null(types_use)) types_use else "real-normal",
      params = params,
      degree_corrected = degree_corrected, degree_prior = degree_prior
    )
    states[["null"]] <- null_res$state
    rows[[length(rows) + 1L]] <- data.frame(
      model = "null",
      B = 1L,
      description_length = null_res$dl,
      posterior_entropy = if (method == "posterior") 0 else NA_real_,
      neg_log_evidence = null_res$dl,
      stringsAsFactors = FALSE
    )
  }

  tab <- do.call(rbind, rows)
  ord <- order(round(tab$neg_log_evidence, 12), round(tab$description_length, 12),
               tab$B, tab$model != "null")
  tab <- tab[ord, , drop = FALSE]
  rownames(tab) <- NULL

  scores <- tab$neg_log_evidence
  tab$delta <- scores - min(scores)
  lw <- -tab$delta
  max_lw <- max(lw)
  tab$posterior_weight <- exp(lw - (max_lw + log(sum(exp(lw - max_lw)))))

  k <- nrow(tab)
  lbf <- matrix(0, nrow = k, ncol = k, dimnames = list(tab$model, tab$model))
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      lbf[i, j] <- scores[j] - scores[i]
    }
  }

  if ("null" %in% tab$model) {
    null_score <- tab$neg_log_evidence[tab$model == "null"][1L]
    tab$log_bf_vs_null <- null_score - tab$neg_log_evidence
    scalar_lbf_null <- null_score - min(tab$neg_log_evidence)
  } else {
    tab$log_bf_vs_null <- NA_real_
    scalar_lbf_null <- NA_real_
  }

  best_model <- tab$model[1L]
  is_modular <- !identical(best_model, "null") &&
    (tab$B[1L] > 1L) &&
    (is.na(scalar_lbf_null) || scalar_lbf_null > 0)

  structure(
    list(
      summary = tab,
      best_model = best_model,
      best_state = states[[best_model]],
      states = states[tab$model],
      log_bayes_factors = lbf,
      is_modular = is_modular,
      log_bf_vs_null = scalar_lbf_null,
      weighted = use_weighted,
      types = if (use_weighted) types_use else NULL,
      degree_corrected = degree_corrected,
      degree_prior = degree_prior,
      method = method,
      evidence_method = if (method == "posterior") evidence_method else NULL
    ),
    class = "gensbm_model_comparison"
  )
}

#' @noRd
#' @export
print.gensbm_model_comparison <- function(x, ...) {
  wtxt <- if (isTRUE(x$weighted)) {
    sprintf(", weighted (%s)", paste(x$types, collapse = ", "))
  } else {
    ", unweighted"
  }
  cat(sprintf(
    "<gensbm_model_comparison (%s, %s%s)>\n",
    if (x$degree_corrected) "DC" else "NDC",
    if (x$method == "posterior") paste0("posterior/", x$evidence_method) else "MAP",
    wtxt
  ))
  cols <- if (x$method == "posterior") {
    c("model", "B", "description_length", "posterior_entropy",
      "neg_log_evidence", "delta", "posterior_weight", "log_bf_vs_null")
  } else {
    c("model", "B", "description_length", "delta", "posterior_weight", "log_bf_vs_null")
  }
  out <- x$summary[, intersect(cols, names(x$summary)), drop = FALSE]
  for (col in intersect(c("description_length", "posterior_entropy",
                          "neg_log_evidence", "delta", "log_bf_vs_null"), names(out))) {
    out[[col]] <- round(out[[col]], 3)
  }
  out$posterior_weight <- signif(out$posterior_weight, 3)
  print(out, row.names = FALSE)
  verdict <- if (isTRUE(x$is_modular)) {
    sprintf("Best model: %s (modular structure supported over B = 1 null)", x$best_model)
  } else {
    sprintf("Best model: %s (no modular structure supported over B = 1 null)", x$best_model)
  }
  cat(verdict, "\n", sep = "")
  invisible(x)
}

#' Compare edge-weight likelihood models on a co-expression graph
#'
#' Wraps [rgraphtool::compare_weight_models()] on a `gensbm_network` or weighted
#' `rgraphtool_graph` to test which continuous or transformed edge-weight
#' distribution best explains observed co-expression edge weights.
#'
#' @param network A `gensbm_network` object or weighted `rgraphtool_graph`.
#' @param weights Optional numeric edge-weight vector or edge property name
#'   (defaults to `"z_pcor"` or `"weight"`).
#' @param candidates Optional candidate weight specs passed to
#'   [rgraphtool::compare_weight_models()].
#' @param nested Logical; whether to compare nested (`TRUE`, default) or flat
#'   weighted SBMs.
#' @param degree_corrected Logical; whether to use degree-corrected SBMs.
#' @param degree_prior Degree sequence prior (`"distributed"` or `"uniform"`).
#' @param method Comparison criterion (`"map"` or `"posterior"`).
#' @param evidence_method Evidence estimator when `method = "posterior"`.
#' @param nruns Number of greedy restarts per candidate (default `5L`).
#' @param cores Number of worker processes running the `nruns` starts in
#'   parallel (see [fit_expression_network()]).
#' @param nsamples,thin,burnin,mle Posterior evidence sampling parameters.
#' @param B_min,B_max Minimum and maximum number of blocks.
#' @param refine Logical; whether to run local merge-split refinement.
#' @return An `"rgraphtool_weight_model_comparison"` object.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 30L
#' g_true <- rgraphtool::graph_create(N, directed = FALSE)
#' rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
#' expr <- rgraphtool::simulate_normal_dynamics(
#'   g_true, weights = 0.35, sigma = 0.7, n_samples = M, burnin = 80L,
#'   mode = "equilibrium"
#' )
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' wcmp <- compare_expression_weights(net, candidates = c("real-normal"))
#' wcmp
compare_expression_weights <- function(network,
                                       weights = NULL,
                                       candidates = NULL,
                                       nested = TRUE,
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
                                       refine = TRUE) {
  degree_prior <- match.arg(degree_prior)
  method <- match.arg(method)
  evidence_method <- match.arg(evidence_method)

  # one covariate at a time: for a network fitted with weight_model = "sign"
  # (|z| and sign), compare distributions of the magnitude |z|
  if (is.null(weights) && inherits(network, "gensbm_network") &&
      length(network$weight_attr) > 1L) {
    weights <- network$weight_attr[1L]
  }
  # a network whose partition ignored the weights still has them: compare the
  # distributions of its signed weights z
  if (is.null(weights) && inherits(network, "gensbm_network") &&
      identical(network$weight_model, "topology") && !is.null(network$graph) &&
      "z_pcor" %in% rgraphtool::graph_edge_properties(network$graph)) {
    weights <- "z_pcor"
  }
  ext <- .extract_graph_and_weights(network, weights = weights, weighted = TRUE)
  if (rgraphtool::graph_num_edges(ext$graph) == 0L || !isTRUE(ext$weighted)) {
    stop("compare_expression_weights() requires a non-empty weighted graph", call. = FALSE)
  }

  rgraphtool::compare_weight_models(
    ext$graph,
    weights = ext$weights,
    candidates = candidates,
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
    refine = isTRUE(refine)
  )
}
