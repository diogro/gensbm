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
    rationale <- "80 <= df_resid < 120: PseudoNormal with continuous Laplace (L1) weight priors, more conservative than the quantized MDL prior (fewer, high-precision edges)."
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

# Run a stochastic SBM minimization `nruns` times and keep the state with the
# smallest description length (single runs can stop in poor local optima).
.best_of_runs <- function(nruns, fit_fun, cores = NULL, graph = NULL) {
  fits <- rgraphtool::parallel_starts(max(1L, as.integer(nruns)), function(run) fit_fun(),
                                      cores = .gensbm_cores(cores), graph = graph)
  dl <- vapply(fits, function(st) st$fit$description_length, numeric(1))
  fits[[which.min(dl)]]
}

# `cores` for independent starts: NULL falls back to getOption("gensbm.cores"),
# then to rgraphtool's own option (getOption("rgraphtool.cores", 1L)).
.gensbm_cores <- function(cores = NULL) {
  if (is.null(cores)) cores <- getOption("gensbm.cores", NULL)
  cores
}

# Low-df guard for pcor_shrink: above this many genes per residual df the
# modularity call is checked against matched noise (pure noise looked modular
# from ~25 genes per df on; 10 leaves a margin), with this many replicates.
.low_df_ratio <- 10
.low_df_null_reps <- 3L

# Description-length gains (single block minus chosen partition) of the
# pcor_shrink pipeline on pure noise with N genes and df residual df, shrunk
# with the data's own intensity `lambda` (noise alone estimates lambda = 1 when
# genes far outnumber df, which empties the graph and makes the null vacuous).
# The caller's random stream is left untouched.
.noise_null_gaps <- function(N, df, reps, density, lambda, weight_model, weight_scale, blocks,
                             nested, degree_corrected, degree_prior, nthreads) {
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit(if (has_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()), add = TRUE)
  df <- as.integer(df)
  vapply(seq_len(reps), function(k) {
    set.seed(9001L + k)
    X <- matrix(stats::rnorm(N * (df + 1L)), N, df + 1L,
                dimnames = list(paste0("noise", seq_len(N)), NULL))
    nn <- suppressWarnings(suppressMessages(fit_expression_network(
      X, method = "pcor_shrink", density = density, weight_model = weight_model,
      weight_scale = weight_scale, blocks = blocks, nested = nested,
      degree_corrected = degree_corrected, degree_prior = degree_prior,
      nruns = 2L, nthreads = nthreads, null_reps = 0L, pcor_lambda = lambda)))
    g <- nn$dl_gap_vs_null
    if (is.finite(g)) g else 0
  }, numeric(1))
}

# Composite-likelihood weight on mdl_cov's pseudo-likelihood (see
# .run_dynamics_fit()).
.mdl_pl_weight <- 0.5

# Largest N for which mdl_cov uses the exact Gram (sufficient-statistic)
# backend with a known zero mean; matches rgraphtool's own Gram threshold.
.gram_max_genes <- 4000L

# `res` is a .residualize() result (or a plain matrix, treated as zero-mean
# observations in columns).
.run_dynamics_fit <- function(res, kind, nested, xdelta, xl1, refresh_every,
                              merge_split, niter, nsamples) {
  if (is.matrix(res)) res <- list(Z = res, R = res, df = ncol(res))
  Z <- res$Z
  N <- nrow(Z)
  # Both kinds fit PseudoNormal to the exact zero-mean residuals: the Gram
  # matrix with the residual df (basis-free) for up to .gram_max_genes genes,
  # else the residual coordinates with the per-gene mean pinned at 0.
  # mdl_cov halves the pseudo-likelihood (composite-likelihood weight): the
  # pseudo-likelihood counts each edge's evidence twice, and with the cheap
  # quantized weight prior that admitted ~7.5% of null pairs at any M.
  # shrink_cov's continuous prior charges every edge in full, so it keeps the
  # full weight (halving it there loses most true edges).
  pl_w <- if (kind == "mdl_cov") .mdl_pl_weight else 1
  st <- if (N <= .gram_max_genes) {
    rgraphtool::pseudo_normal_block_state(
      cov = tcrossprod(Z) / res$df, n_eff = res$df, mean = numeric(N),
      positive = TRUE, nested = isTRUE(nested),
      xdelta = xdelta, tdelta = c(xdelta, xdelta), pl_weight = pl_w
    )
  } else {
    rgraphtool::pseudo_normal_block_state(
      Z, positive = TRUE, nested = isTRUE(nested),
      theta = c(0, 0), theta_range = list(c(-200, 200), c(0, 0)),
      xdelta = xdelta, tdelta = c(xdelta, xdelta), pl_weight = pl_w
    )
  }
  if (kind == "mdl_cov") {
    # quantized MDL priors on edge weights and node parameters
    rgraphtool::reconstruct_dynamics(
      st, niter = as.integer(niter), nsamples = as.integer(nsamples),
      sbm = TRUE, xdist = TRUE, tdist = TRUE,
      xl1 = if (is.null(xl1)) 1.0 else xl1, tl1 = c(0.1, 0.1),
      refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
    )
  } else {
    # Continuous Laplace (L1) shrinkage of the edge weights. The covariance is
    # not shrunk first: PseudoNormal treats it as the exact second moment of
    # df samples, so Ledoit-Wolf shrinkage (intensity 0.4-0.9 at these sample
    # sizes) shrank every partial correlation and the fit returned 0 edges.
    rgraphtool::reconstruct_dynamics(
      st, niter = as.integer(niter), nsamples = as.integer(nsamples),
      sbm = TRUE, xdist = FALSE, tdist = FALSE,
      xl1 = if (is.null(xl1)) 0.25 else xl1, tl1 = 0.1,
      refresh_every = as.integer(refresh_every), merge_split = isTRUE(merge_split)
    )
  }
}

# Block structure of a pcor_shrink graph under one edge-weight model (see
# R/weight-models.R). `entropy` is the fitted state's own description length;
# `dl_total` adds the constant that makes all weight models encode the same
# data, for comparing them.
.fit_pcor_structure <- function(g, wm, blocks, nested, degree_corrected, degree_prior,
                                nruns, cores, nthreads, weight_scale = "excess") {
  N <- rgraphtool::graph_num_vertices(g)
  spec <- .weight_model_spec(wm, weight_scale)
  use_weighted <- !is.null(spec$weights)
  w_prop <- spec$weights
  w_type <- spec$types
  w_params <- spec$params
  # weighted minimizers take a property name or an edges x K matrix
  w_arg <- if (length(w_prop) > 1L) {
    do.call(cbind, lapply(w_prop, function(p) as.numeric(rgraphtool::graph_edge_property(g, p))))
  } else {
    w_prop
  }
  model_comparison <- NULL
  blocks_l1 <- NULL

  if (blocks %in% c("auto", "modular")) {
    cand_models <- if (blocks == "auto") {
      c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null")
    } else {
      c("pp", "pp_uniform", "null")
    }
    model_comparison <- compare_expression_models(
      g,
      models = cand_models,
      weights = w_prop, types = w_type, params = w_params, weighted = use_weighted,
      degree_corrected = degree_corrected, degree_prior = degree_prior,
      method = "map", nruns = nruns, cores = cores, nthreads = nthreads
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
        fit_state <- .best_of_runs(nruns, cores = cores, graph = g, fit_fun = function() rgraphtool::minimize_nested_weighted_blockmodel_dl(
          g, weights = w_arg, types = w_type, params = w_params,
          degree_corrected = degree_corrected, degree_prior = degree_prior,
          nthreads = nthreads
        ))
      } else {
        fit_state <- .best_of_runs(nruns, cores = cores, graph = g, fit_fun = function() rgraphtool::minimize_nested_blockmodel_dl(
          g, degree_corrected = degree_corrected, degree_prior = degree_prior,
          nthreads = nthreads
        ))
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
        fit_state <- .best_of_runs(nruns, cores = cores, graph = g, fit_fun = function() rgraphtool::minimize_weighted_blockmodel_dl(
          g, weights = w_arg, types = w_type, params = w_params,
          degree_corrected = degree_corrected, degree_prior = degree_prior,
          nthreads = nthreads
        ))
      } else {
        fit_state <- .best_of_runs(nruns, cores = cores, graph = g, fit_fun = function() rgraphtool::minimize_blockmodel_dl(
          g, degree_corrected = degree_corrected, degree_prior = degree_prior,
          nthreads = nthreads
        ))
      }
      block_vec <- as.integer(fit_state$blocks)
      blocks_l1 <- NULL
      entropy <- fit_state$fit$description_length
      used_model <- "sbm_flat"
    }
    null_dl <- .null_block_state(
      g, weights = if (use_weighted) {
        if (length(w_prop) > 1L) w_arg else as.numeric(rgraphtool::graph_edge_property(g, w_prop))
      } else {
        NULL
      },
      types = if (use_weighted) w_type else "real-normal", params = w_params,
      degree_corrected = degree_corrected, degree_prior = degree_prior
    )$dl
    is_modular <- (length(unique(block_vec)) > 1L) && (entropy < null_dl)
  }
  # description-length gain of the chosen partition over a single block
  gap <- if (!is.null(model_comparison)) {
    sm <- model_comparison$summary
    if ("null" %in% sm$model) sm$description_length[sm$model == "null"][1L] - entropy else NA_real_
  } else {
    null_dl - entropy
  }
  list(fit_state = fit_state, used_model = used_model, is_modular = is_modular, gap = gap,
       entropy = entropy, block_vec = block_vec, blocks_l1 = blocks_l1,
       model_comparison = model_comparison, w_prop = w_prop, w_type = w_type,
       w_params = w_params,
       dl_total = entropy + .weight_model_offset(wm, g, degree_corrected, degree_prior, weight_scale))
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
#'   is `TRUE`), `"mdl_cov"`, `"shrink_cov"`, or `"pcor_shrink"`. Both
#'   `"mdl_cov"` and `"shrink_cov"` reconstruct a PseudoNormal network from the
#'   exact residual second moments. `"mdl_cov"` puts quantized MDL priors on
#'   the edge weights and halves the pseudo-likelihood, the composite-
#'   likelihood correction for counting each edge's evidence in both endpoint
#'   conditionals. `"shrink_cov"` puts continuous Laplace (L1) priors on the
#'   weights at full pseudo-likelihood weight, which gives fewer edges at
#'   higher precision. `"pcor_shrink"`
#'   thresholds shrinkage partial correlations at `density`.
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
#' @param weight_model How edge weights (`z = atanh(pcor)`) enter the block
#'   model when `method = "pcor_shrink"`. Each option is a hypothesis about
#'   what the weights say about blocks, and all four encode the same data, so
#'   their description lengths are comparable:
#'   - `"auto"` (default) fits all four and keeps the shortest description
#'     length; the comparison is returned as `weight_model_comparison`.
#'   - `"topology"`: blocks shape only which edges exist; the weights follow one
#'     global distribution. `"unweighted"` is an alias.
#'   - `"magnitude"`: the magnitude `|z|` depends on blocks (one normal per
#'     block pair); signs are edge-level and coded once for the whole graph,
#'     e.g. a module mixing activating and repressing partners.
#'   - `"sign"`: `|z|` and the sign probability both depend on blocks, e.g.
#'     anti-correlated module pairs from broad shifts between modules.
#'   - `"signed"`: one normal on `z` per block pair. A thresholded graph keeps
#'     only large `|z|`, so `z` is bimodal and one normal per block pair
#'     rewards splitting blocks by sign. It was the default before gensbm
#'     0.11 and fitted worst in our comparisons (see NEWS).
#' @param weight_scale What the weight models describe when
#'   `method = "pcor_shrink"` (see `R/weight-models.R`):
#'   - `"excess"` (default): `"magnitude"` and `"sign"` model the excess
#'     `|z| - t` over the selection threshold `t` as exponential, which fits a
#'     thresholded tail; `"signed"` models `z` as normal.
#'   - `"rank"`: normal scores of the weights' ranks. No false splits on noise,
#'     but it also loses the scale of `z` and with it most weight-only block
#'     structure.
#'   - `"raw"`: a normal on `z` or `|z|`. The thresholded, skewed weights fit a
#'     normal badly and splitting blocks pays as a mixture: pure noise split
#'     into 2 blocks at any sample size. Kept for comparison.
#' @param null_reps Low-df guard for `method = "pcor_shrink"`: the number of
#'   matched pure-noise datasets (same genes, residual df and density) whose
#'   description-length gain over a single block the network must beat to be
#'   called modular: the gain must exceed both their maximum and their mean +
#'   3 sd. `NULL` (default) uses 3 when there are more than 10 genes per
#'   residual degree of freedom and 0 otherwise: with many genes per df the
#'   correlation graph of pure noise already looks modular (500 genes on 10 df
#'   gave 20-30 blocks). `0` turns it off. The noise gains and threshold are
#'   returned in `null_calibration`.
#' @param pcor_lambda Optional fixed shrinkage intensity in `[0, 1]` for
#'   `method = "pcor_shrink"` (`NULL` estimates it). The low-df guard uses it to
#'   shrink matched noise as hard as the data.
#' @param density Target upper-triangle edge density when `method = "pcor_shrink"`
#'   (default `0.02`).
#' @param transform Residual scaling/transformation (see
#'   [project_fixed_effects()]): `"zscore"` (default), `"nonparanormal"`, or
#'   `"none"`. Without a `design`, an intercept-only design is projected out,
#'   so one residual degree of freedom is spent on each gene's mean.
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
#' @param nruns Number of independent SBM minimizations per model (default
#'   `5L`); the fit with the smallest description length is kept. Single runs
#'   can stop in poor local optima: on `example_expression` with
#'   `weight_model = "signed"`, one seed in six gave 3 modules with block
#'   assortativity 0.14 instead of 4 modules at 0.98. Applies to the SBM fits
#'   on `pcor_shrink` graphs and to the modular comparison of dynamics graphs.
#' @param cores Number of worker processes running the `nruns` starts in
#'   parallel (forked; `NULL` uses `getOption("gensbm.cores")`, then
#'   `getOption("rgraphtool.cores", 1L)`). Results do not depend on `cores`;
#'   total CPU use is `cores` x `nthreads`. Unavailable on Windows.
#' @param eigengenes Expression used for module eigengenes: `"residuals"`
#'   (default) uses the sample-space residuals after projecting out `design`,
#'   so eigengenes carry no nuisance (e.g. batch) signal; `"raw"` uses the
#'   input matrix.
#' @param polish Optional post-fit SBM refinement via [polish_network()]:
#'   `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or `"restarts"`.
#' @param polish_args Optional named list of arguments forwarded to
#'   [polish_network()].
#' @return An S3 object of class `"gensbm_network"` containing `method`,
#'   `block_structure`, `model`, `df_resid`, `n_genes`, `genes`, `edges`,
#'   `blocks`, `blocks_l1`, `graph`, `state`, `entropy`, `is_modular`,
#'   `model_comparison`, `fallback_from`, `weight_attr`, `weight_type`,
#'   `dl_gap_vs_null` (description-length gain over a single block),
#'   `null_calibration` (the matched-noise gains, when the low-df guard ran),
#'   `shrink_lambda` (the pcor shrinkage intensity),
#'   `weight_params`, `weight_scale`, `weight_model` (the model used; under `"auto"` the one
#'   chosen), `weight_model_comparison` (description lengths of the weight
#'   models, comparable across them), `eigengenes`, `eigengene_input`, and
#'   `projection`.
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
                                   weight_model = c("auto", "signed", "magnitude", "sign",
                                                    "topology", "unweighted"),
                                   weight_scale = c("excess", "rank", "raw"),
                                   density = 0.02,
                                   transform = c("zscore", "nonparanormal", "none"),
                                   xdelta = 1e-3, xl1 = NULL,
                                   refresh_every = 3L, merge_split = TRUE,
                                   niter = 25L, nsamples = 0L,
                                   nthreads = NULL, min_module_size = 2L,
                                   eigengenes = c("residuals", "raw"),
                                   nruns = 5L,
                                   cores = NULL,
                                   polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
                                   polish_args = list(),
                                   null_reps = NULL,
                                   pcor_lambda = NULL) {
  method <- match.arg(method)
  eigengenes <- match.arg(eigengenes)
  blocks <- match.arg(blocks)
  degree_prior <- match.arg(degree_prior)
  weight_model <- match.arg(weight_model)
  weight_model_arg <- weight_model
  weight_scale <- match.arg(weight_scale)
  if (weight_model == "unweighted") weight_model <- "topology"  # same partition
  transform <- match.arg(transform)
  polish <- match.arg(polish)

  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  N <- nrow(mat)
  genes <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(N))
  rownames(mat) <- genes
  .warn_if_count_like(mat, "fit_expression_network")

  if (isTRUE(inp$projected) && is.null(design)) {
    # Already-residualized coordinates (gensbm_dataset "projected" assay):
    # columns are orthonormal-basis coordinates with known zero mean.
    if (transform == "nonparanormal") {
      warning("transform = 'nonparanormal' is not defined on projected coordinates; using 'zscore'",
              call. = FALSE)
      transform <- "zscore"
    }
    Zp <- if (transform == "none") mat else .scale_rows_known_mean(mat, ncol(mat))
    res <- list(Z = Zp, R = Zp, E = mat, df = ncol(mat), proj = NULL)
  } else {
    res <- .residualize(mat, design = design, col_data = col_data,
                        transform = transform)
  }
  proj <- res$proj
  Z <- res$Z
  .check_zero_variance_rows(res$E, genes)
  df_resid <- res$df

  method_requested <- method
  fallback_from <- NULL
  if (method == "auto") {
    method <- select_network_method(N, df_resid)$method
  }

  rec <- NULL
  if (!is.null(nthreads)) {
    # Applies to the dynamics reconstruction and the shrink_pcor() top-k scan.
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }
  if (method %in% c("mdl_cov", "shrink_cov")) {

    dyn_nested <- if (blocks == "general") isTRUE(nested) else TRUE
    rec <- .run_dynamics_fit(
      res, kind = method, nested = dyn_nested, xdelta = xdelta, xl1 = xl1,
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
          res, kind = "shrink_cov", nested = dyn_nested, xdelta = xdelta, xl1 = NULL,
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
  weight_model_comparison <- NULL
  dl_gap_vs_null <- NA_real_
  null_calibration <- NULL
  shrink_lambda <- NA_real_
  w_params <- "microcanonical"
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
    if (nrow(edges) > 0L &&
        !("weight" %in% rgraphtool::graph_edge_properties(g))) {
      rgraphtool::graph_set_edge_property(
        g, "weight",
        .align_edge_weights_to_graph(g, edges$from, edges$to, edges$weight)
      )
    }
    if (nrow(edges) > 0L) w_prop <- "weight"

    if (blocks == "modular" && nrow(edges) > 0L) {
      w_aligned <- as.numeric(rgraphtool::graph_edge_property(g, "weight"))
      w_type <- "real-normal"
      model_comparison <- compare_expression_models(
        g,
        models = c("pp", "pp_uniform", "null"),
        weights = w_aligned, types = w_type,
        degree_corrected = degree_corrected, degree_prior = degree_prior,
        method = "map", nruns = nruns, cores = cores, nthreads = nthreads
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
    # Strongest `density` fraction of pairs, streamed without an N x N matrix.
    n_pairs <- N * (N - 1) / 2
    k_keep <- max(1L, min(n_pairs, as.integer(round(density * n_pairs))))
    sp <- rgraphtool::shrink_pcor(res$R, top_k = k_keep, lambda = pcor_lambda)
    shrink_lambda <- sp$lambda
    top <- sp$top
    # With shrinkage intensity 1 (no estimable correlation signal) every
    # partial correlation is 0, and a top-k of zeros is an arbitrary tie order
    # (the first genes became hubs joined to every other gene). Exact zeros are
    # never edges.
    top <- top[abs(top$pcor) > 1e-12, , drop = FALSE]
    if (nrow(top) == 0L) {
      warning("pcor_shrink: every partial correlation is 0 (shrinkage intensity 1); ",
              "the data hold no estimable correlation signal, so the network has no edges",
              call. = FALSE)
    }
    rc <- cbind(top$from, top$to)
    w <- as.numeric(top$pcor)
    zf <- atanh(pmin(pmax(w, -0.999), 0.999))
    abs_zf <- abs(zf)
    sc <- .weight_scores(zf)

    g <- rgraphtool::graph_create(N, directed = FALSE)
    rgraphtool::graph_add_edges(
      g, rc, properties = list(weight = w, z_pcor = zf, abs_z_pcor = abs_zf,
                               sign_pos = as.numeric(zf > 0),
                               z_score = sc$z_score, abs_z_score = sc$abs_z_score,
                               excess_z = if (length(abs_zf)) abs_zf - min(abs_zf) else numeric(0))
    )

    wm_set <- if (weight_model == "auto") .WEIGHT_MODELS else weight_model
    if (nrow(top) == 0L) wm_set <- "topology"
    wfits <- lapply(stats::setNames(wm_set, wm_set), function(wm) .fit_pcor_structure(
      g, wm, blocks = blocks, nested = nested, degree_corrected = degree_corrected,
      degree_prior = degree_prior, nruns = nruns, cores = cores, nthreads = nthreads,
      weight_scale = weight_scale))
    dl_tot <- vapply(wfits, `[[`, numeric(1), "dl_total")
    weight_model_comparison <- data.frame(
      weight_model = wm_set,
      model = vapply(wfits, `[[`, character(1), "used_model"),
      B = vapply(wfits, function(f) length(unique(f$block_vec)), integer(1)),
      description_length = unname(dl_tot),
      delta = unname(dl_tot - min(dl_tot)),
      stringsAsFactors = FALSE
    )
    weight_model_comparison <- weight_model_comparison[order(weight_model_comparison$delta), , drop = FALSE]
    rownames(weight_model_comparison) <- NULL
    chosen <- wfits[[which.min(dl_tot)]]
    if (weight_model == "auto") weight_model <- wm_set[which.min(dl_tot)]
    fit_state <- chosen$fit_state
    used_model <- chosen$used_model
    is_modular <- chosen$is_modular
    entropy <- chosen$entropy
    block_vec <- chosen$block_vec
    blocks_l1 <- chosen$blocks_l1
    model_comparison <- chosen$model_comparison
    w_prop <- chosen$w_prop
    w_type <- chosen$w_type
    w_params <- chosen$w_params
    dl_gap_vs_null <- chosen$gap

    edges <- data.frame(
      from = as.integer(rc[, 1L]),
      to = as.integer(rc[, 2L]),
      from_gene = genes[as.integer(rc[, 1L])],
      to_gene = genes[as.integer(rc[, 2L])],
      weight = w,
      z_pcor = zf,
      stringsAsFactors = FALSE
    )

    # Low-df guard. With many genes per residual df, each gene's residuals
    # live in a low-dimensional space and the top-correlation graph of pure
    # noise is a geometric graph full of triangles: the SBM tiled it with up to
    # 30 blocks (500 genes, df = 10), and pure noise was "modular" whenever
    # genes / df_resid reached ~25. Here the same pipeline is fitted to
    # matched noise (same genes, df and density), and modularity must beat
    # every noise replicate's description-length gain.
    n_null <- if (is.null(null_reps)) {
      if (N / max(1, res$df) > .low_df_ratio && isTRUE(is_modular)) .low_df_null_reps else 0L
    } else {
      as.integer(null_reps)
    }
    if (n_null > 0L) {
      null_gaps <- .noise_null_gaps(N, res$df, n_null, density = density, lambda = shrink_lambda,
                                    weight_model = weight_model_arg, weight_scale = weight_scale,
                                    blocks = blocks, nested = nested,
                                    degree_corrected = degree_corrected, degree_prior = degree_prior,
                                    nthreads = nthreads)
      # beat every replicate and the replicates' mean + 3 sd: "the largest of
      # 3" alone lets about 1 noise fit in 4 through
      null_threshold <- max(null_gaps, mean(null_gaps) + 3 * stats::sd(null_gaps))
      null_calibration <- data.frame(rep = seq_len(n_null), dl_gap_vs_null = null_gaps)
      attr(null_calibration, "threshold") <- null_threshold
      if (isTRUE(is_modular) && !(is.finite(dl_gap_vs_null) && dl_gap_vs_null > null_threshold)) {
        is_modular <- FALSE
        warning(sprintf(paste0(
          "pcor_shrink: %d genes on %d residual df. The block structure gains %.1f nats over a ",
          "single block, but matched pure noise gains up to %.1f (threshold: noise maximum and ",
          "mean + 3 sd), so is_modular = FALSE. With this many genes per degree of freedom the ",
          "correlation graph of noise already looks modular; more samples or fewer genes are ",
          "needed to tell real modules from it."),
          N, as.integer(res$df), dl_gap_vs_null, null_threshold), call. = FALSE)
      }
    }
  }

  me <- module_eigengenes(if (eigengenes == "residuals") res$E else mat,
                          block_vec, min_size = min_module_size)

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
      weight_params = w_params,
      weight_model = if (method == "pcor_shrink") weight_model else "signed",
      weight_scale = if (method == "pcor_shrink") weight_scale else NA_character_,
      weight_model_comparison = weight_model_comparison,
      dl_gap_vs_null = dl_gap_vs_null,
      null_calibration = null_calibration,
      shrink_lambda = shrink_lambda,
      bs_samples = if (!is.null(rec)) rec$bs_samples else NULL,
      eigengenes = me,
      eigengene_input = eigengenes,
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
  # what the modularity call rests on: the gain over one block, and when the
  # low-df guard ran, what matched noise gains
  if (!is.null(x$dl_gap_vs_null) && is.finite(x$dl_gap_vs_null)) {
    nc <- x$null_calibration
    if (!is.null(nc)) {
      cat(sprintf("  blocks gain %.1f nats over one block; matched noise (%d genes, %d df) gains up to %.1f -> %s\n",
                  x$dl_gap_vs_null, x$n_genes, as.integer(x$df_resid), attr(nc, "threshold"),
                  if (isTRUE(x$is_modular)) "beats noise" else "not distinguishable from noise"))
    } else {
      cat(sprintf("  blocks gain %.1f nats over one block\n", x$dl_gap_vs_null))
    }
  }
  invisible(x)
}
