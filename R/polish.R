# SBM partition polishing (equilibration, annealing, MCMC sweeps, multi-start restarts).

.state_description_length <- function(state) {
  if (inherits(state, "rgraphtool_nested_weighted_block_state")) {
    return(rgraphtool::nested_weighted_description_length(state))
  }
  if (inherits(state, "rgraphtool_weighted_block_state")) {
    return(rgraphtool::weighted_description_length(state))
  }
  if (inherits(state, "rgraphtool_nested_layered_block_state")) {
    return(rgraphtool::nested_layered_description_length(state))
  }
  if (inherits(state, "rgraphtool_layered_block_state")) {
    return(rgraphtool::layered_description_length(state))
  }
  if (inherits(state, "rgraphtool_pp_block_state")) {
    return(rgraphtool::pp_description_length(state))
  }
  if (inherits(state, "rgraphtool_nested_block_state")) {
    return(rgraphtool::nested_description_length(state))
  }
  if (inherits(state, "rgraphtool_block_state")) {
    return(rgraphtool::block_description_length(state))
  }
  if (inherits(state, "rgraphtool_dynamics_block_state")) {
    return(rgraphtool::dynamics_description_length(state))
  }
  stop("Unsupported rgraphtool block state class for polishing", call. = FALSE)
}

.compact_bs_levels <- function(bs) {
  u_prev <- sort(unique(as.integer(bs[[1L]])))
  lv <- list(match(as.integer(bs[[1L]]), u_prev))
  if (length(bs) >= 2L && length(u_prev) > 1L) {
    for (l in seq.int(2L, length(bs))) {
      raw_l <- as.integer(bs[[l]])[u_prev]
      u_cur <- sort(unique(raw_l))
      lv[[length(lv) + 1L]] <- match(raw_l, u_cur)
      u_prev <- u_cur
      if (length(u_cur) <= 1L) break
    }
  }
  if (max(lv[[length(lv)]]) > 1L) {
    lv[[length(lv) + 1L]] <- rep.int(1L, max(lv[[length(lv)]]))
  }
  lv
}

.dynamics_to_weighted_state <- function(network) {
  g <- network$graph
  props <- rgraphtool::graph_edge_properties(g)
  w <- if ("weight" %in% props) {
    as.numeric(rgraphtool::graph_edge_property(g, "weight"))
  } else if ("weight" %in% names(network$edges) &&
             nrow(network$edges) == rgraphtool::graph_num_edges(g)) {
    .align_edge_weights_to_graph(
      g, network$edges$from, network$edges$to, network$edges$weight
    )
  } else {
    NULL
  }

  bs <- network$state$bs
  if (identical(network$model, "sbm_flat") || length(bs) == 1L) {
    b0 <- .project_bs_level(bs, level = 0L)
    if (is.null(w)) {
      return(rgraphtool::block_state(g, blocks = b0))
    }
    return(rgraphtool::weighted_block_state(
      g, weights = w, types = "real-normal", params = "microcanonical", blocks = b0
    ))
  }

  lv <- .compact_bs_levels(bs)
  if (is.null(w)) {
    return(rgraphtool::nested_block_state(g, levels = lv))
  }
  rgraphtool::nested_weighted_block_state(
    g, weights = w, types = "real-normal", params = "microcanonical", levels = lv
  )
}

.extract_polished_blocks <- function(state) {
  if (inherits(state, "rgraphtool_nested_block_state") ||
      inherits(state, "rgraphtool_nested_weighted_block_state") ||
      inherits(state, "rgraphtool_nested_layered_block_state") ||
      inherits(state, "rgraphtool_nested_ranked_block_state")) {
    b0 <- as.integer(rgraphtool::nested_project(state, level = 0L))
    b1 <- if (length(state$levels) >= 2L) {
      as.integer(rgraphtool::nested_project(state, level = 1L))
    } else {
      NULL
    }
    return(list(blocks = b0, blocks_l1 = b1))
  }
  if (inherits(state, "rgraphtool_dynamics_block_state")) {
    b0 <- .project_bs_level(state$bs, level = 0L)
    b1 <- if (length(state$bs) >= 2L) .project_bs_level(state$bs, level = 1L) else NULL
    return(list(blocks = b0, blocks_l1 = b1))
  }
  list(blocks = as.integer(rgraphtool::block_membership(state)), blocks_l1 = NULL)
}

.normalize_polish_history <- function(hist_raw) {
  if (is.null(hist_raw) || length(hist_raw) == 0L) return(NULL)
  if (is.data.frame(hist_raw)) {
    if (!("nattempts" %in% names(hist_raw))) hist_raw$nattempts <- NA_real_
    if (!("nmoves" %in% names(hist_raw))) hist_raw$nmoves <- NA_real_
    if (!("beta" %in% names(hist_raw))) hist_raw$beta <- NA_real_
    return(hist_raw[, c("nattempts", "nmoves", "entropy", "beta"), drop = FALSE])
  }
  if (is.numeric(hist_raw) && is.null(dim(hist_raw))) {
    return(data.frame(
      nattempts = rep(NA_real_, length(hist_raw)),
      nmoves = rep(NA_real_, length(hist_raw)),
      entropy = as.numeric(hist_raw),
      beta = rep(NA_real_, length(hist_raw)),
      stringsAsFactors = FALSE
    ))
  }
  as.data.frame(hist_raw, stringsAsFactors = FALSE)
}

.run_single_polish_pass <- function(state, method, beta, beta_range, niter,
                                    wait, nbreaks, max_niter, multiflip,
                                    quench, quench_niter, history,
                                    mcmc_args, verbose) {
  cur <- state
  hist_df <- NULL
  tot_iter <- 0L
  tot_moves <- 0L
  tot_att <- 0L

  if (method == "mcmc") {
    sw <- do.call(rgraphtool::mcmc_sweep, c(list(
      state = cur, beta = beta, niter = niter, multiflip = multiflip
    ), mcmc_args))
    cur <- sw$state
    tot_iter <- tot_iter + as.integer(sw$niter)
    tot_moves <- tot_moves + as.integer(sw$nmoves)
    tot_att <- tot_att + as.integer(sw$nattempts)
  } else if (method == "equilibrate") {
    eq <- rgraphtool::mcmc_equilibrate(
      cur, wait = wait, nbreaks = nbreaks, max_niter = max_niter,
      multiflip = multiflip, mcmc_args = mcmc_args,
      history = history, verbose = verbose
    )
    cur <- eq$state
    tot_iter <- tot_iter + as.integer(eq$niter)
    tot_moves <- tot_moves + as.integer(eq$nmoves)
    tot_att <- tot_att + as.integer(eq$nattempts)
    hist_df <- .normalize_polish_history(eq$history)
  } else if (method == "anneal") {
    an <- rgraphtool::mcmc_anneal(
      cur, beta_range = beta_range, niter = niter, history = history,
      mcmc_equilibrate_args = list(
        wait = wait, nbreaks = nbreaks, max_niter = max_niter,
        multiflip = multiflip, mcmc_args = mcmc_args
      ),
      verbose = verbose
    )
    cur <- an$state
    tot_iter <- tot_iter + as.integer(an$niter)
    tot_moves <- tot_moves + as.integer(an$nmoves)
    tot_att <- tot_att + as.integer(an$nattempts)
    hist_df <- .normalize_polish_history(an$history)
  }

  if (isTRUE(quench)) {
    q_sw <- do.call(rgraphtool::mcmc_sweep, c(list(
      state = cur, beta = Inf, niter = quench_niter, multiflip = multiflip
    ), mcmc_args))
    cur <- q_sw$state
    tot_iter <- tot_iter + as.integer(q_sw$niter)
    tot_moves <- tot_moves + as.integer(q_sw$nmoves)
    tot_att <- tot_att + as.integer(q_sw$nattempts)
    if (isTRUE(history) && !is.null(hist_df)) {
      q_row <- data.frame(
        nattempts = q_sw$nattempts, nmoves = q_sw$nmoves,
        entropy = q_sw$entropy, beta = Inf
      )
      hist_df <- rbind(hist_df, q_row)
    }
  }

  dl_cur <- .state_description_length(cur)
  list(state = cur, dl = dl_cur, niter = tot_iter, nmoves = tot_moves,
       nattempts = tot_att, history = hist_df)
}

#' Polish SBM block partitions with MCMC equilibration, simulated annealing, or restarts
#'
#' Refines the fitted stochastic block model partition on complex or rugged
#' co-expression landscapes where fast greedy heuristics can settle in local
#' optima. Wraps [rgraphtool::mcmc_equilibrate()], [rgraphtool::mcmc_anneal()],
#' [rgraphtool::mcmc_sweep()], and multi-start restarts (plus optional
#' zero-temperature merge-split quenching `beta = Inf`), keeping the minimum
#' description-length partition when `keep_best = TRUE`.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param method Polishing strategy: `"equilibrate"` (default, Markov-chain
#'   equilibration via [rgraphtool::mcmc_equilibrate()]), `"anneal"` (simulated
#'   annealing cooling over `beta_range` via [rgraphtool::mcmc_anneal()]),
#'   `"mcmc"` (fixed-temperature multiflip sweeps via [rgraphtool::mcmc_sweep()]),
#'   or `"restarts"` (multiple perturbed simulated-annealing / equilibration runs).
#' @param beta Inverse temperature for `method = "mcmc"` (or finite-T dynamics
#'   sweeps when `joint = TRUE`, default `1`).
#' @param beta_range Length-2 positive vector `c(beta_start, beta_end)` for
#'   `method = "anneal"` and `"restarts"` (default `c(1, 10)`).
#' @param niter Number of sweeps per pass (`method = "mcmc"` / `"anneal"`, or
#'   coupled `reconstruct_dynamics()` iterations when `joint = TRUE`, default
#'   `50L`).
#' @param wait Equilibration patience sweeps passed to
#'   [rgraphtool::mcmc_equilibrate()] (default `100L`).
#' @param nbreaks Number of plateau breaks for equilibration convergence
#'   (default `2L`).
#' @param max_niter Hard cap on sweeps inside equilibration (default `500L`).
#' @param multiflip Logical; whether to use merge-split multiflip MCMC proposals
#'   (default `TRUE`).
#' @param quench Logical; whether to finish each pass with a zero-temperature
#'   greedy quench (`beta = Inf`, default `TRUE`).
#' @param quench_niter Number of greedy quench sweeps when `quench = TRUE`
#'   (default `15L`).
#' @param keep_best Logical; keep the lower description-length partition between
#'   pre-polish and post-polish states (default `TRUE`).
#' @param nruns Number of multi-start runs when `method = "restarts"` (default
#'   `3L`).
#' @param cores Number of worker processes running the `restarts` in
#'   parallel (see [fit_expression_network()]).
#' @param joint Logical; for `"mdl_cov"` / `"shrink_cov"` dynamics states,
#'   whether to re-run coupled network+block reconstruction via
#'   [rgraphtool::reconstruct_dynamics()] (`TRUE`) or polish blocks on the
#'   extracted weighted graph (`FALSE`, default).
#' @param history Logical; whether to record per-sweep entropy/temperature traces
#'   for [plot_polish_history()] (default `FALSE`).
#' @param mcmc_args Named list of extra arguments forwarded to
#'   [rgraphtool::mcmc_sweep()].
#' @param expr Optional expression matrix/object matching `network` used to
#'   refresh `network$eigengenes` after polishing single-condition networks.
#' @param min_module_size Minimum module size passed to [module_eigengenes()]
#'   when refreshing eigengenes (default `2L`).
#' @param nthreads Optional number of OpenMP/C++ threads.
#' @param verbose Logical; print C++ equilibration/annealing progress.
#' @return The updated `"gensbm_network"` or `"gensbm_layered_network"` object
#'   with refreshed `blocks`, `blocks_l1`, `state`, `entropy`, `is_modular`, and
#'   a `polish` summary list. Stored posterior samples (`bs_samples`) are
#'   cleared, so [sample_module_posterior()] draws fresh samples. For a dynamics
#'   network polished with `joint = FALSE`, `entropy` keeps the joint dynamics
#'   description length and the SBM description lengths are reported in
#'   `polish$dl_before` / `polish$dl_after`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- matrix(0, N, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' diag(Om) <- rowSums(abs(Om)) + 0.2
#' expr <- t(matrix(rnorm(36 * N), 36, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.2)
#' net_p <- polish_network(net, method = "anneal", niter = 10L, wait = 15L,
#'                         max_niter = 40L, history = TRUE)
#' net_p
polish_network <- function(network,
                           method = c("equilibrate", "anneal", "mcmc", "restarts"),
                           beta = 1,
                           beta_range = c(1, 10),
                           niter = 50L,
                           wait = 100L,
                           nbreaks = 2L,
                           max_niter = 500L,
                           multiflip = TRUE,
                           quench = TRUE,
                           quench_niter = 15L,
                           keep_best = TRUE,
                           nruns = 3L,
                           cores = NULL,
                           joint = FALSE,
                           history = FALSE,
                           mcmc_args = list(),
                           expr = NULL,
                           min_module_size = 2L,
                           nthreads = NULL,
                           verbose = FALSE) {
  .assert_gensbm_network_obj(network)
  method <- match.arg(method)
  niter <- max(1L, as.integer(niter))
  quench_niter <- max(1L, as.integer(quench_niter))
  nruns <- max(1L, as.integer(nruns))

  if (!is.null(nthreads)) {
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }

  if (rgraphtool::graph_num_edges(network$graph) == 0L) {
    network$polish <- list(
      method = method, dl_before = network$entropy, dl_after = network$entropy,
      dS = 0, improved = FALSE, niter = 0L, nmoves = 0L, nattempts = 0L,
      B0_before = length(unique(network$blocks)),
      B0_after = length(unique(network$blocks)),
      quenched = FALSE, joint = FALSE, history = NULL
    )
    return(network)
  }

  b0_before <- length(unique(network$blocks))
  is_dyn <- inherits(network$state, "rgraphtool_dynamics_block_state")

  if (is_dyn && isTRUE(joint)) {
    dl_before <- as.numeric(network$entropy)
    best_rec <- list(state = network$state, entropy = dl_before, edges = NULL,
                     graph = network$graph, bs_samples = network$bs_samples)
    total_iter <- 0L
    runs_do <- if (method == "restarts") nruns else 1L
    beta_sched <- if (method == "anneal") {
      seq(beta_range[1L], beta_range[2L], length.out = 3L)
    } else if (method == "mcmc") {
      beta
    } else {
      c(1, 3)
    }

    for (r in seq_len(runs_do)) {
      cur_dyn <- network$state
      if (r > 1L) {
        cur_dyn <- rgraphtool::reconstruct_dynamics(
          cur_dyn, niter = max(2L, floor(niter / 3L)), nsamples = 0L,
          beta = 0.25, sbm = TRUE, merge_split = multiflip
        )$state
      }
      for (bt in beta_sched) {
        rec_step <- rgraphtool::reconstruct_dynamics(
          cur_dyn, niter = max(2L, ceiling(niter / length(beta_sched))),
          nsamples = 0L, beta = bt, sbm = TRUE, merge_split = multiflip
        )
        cur_dyn <- rec_step$state
        total_iter <- total_iter + max(2L, ceiling(niter / length(beta_sched)))
      }
      if (isTRUE(quench)) {
        rec_q <- rgraphtool::reconstruct_dynamics(
          cur_dyn, niter = quench_niter, nsamples = 0L,
          beta = Inf, sbm = TRUE, merge_split = multiflip
        )
        total_iter <- total_iter + quench_niter
      } else {
        rec_q <- rec_step
      }
      if (!isTRUE(keep_best) || rec_q$entropy < best_rec$entropy) {
        best_rec <- rec_q
      }
    }

    dl_after <- as.numeric(best_rec$entropy)
    blk <- .extract_polished_blocks(best_rec$state)
    network$state <- best_rec$state
    network$blocks <- blk$blocks
    network$blocks_l1 <- blk$blocks_l1
    network$entropy <- dl_after
    if (!is.null(best_rec$edges)) {
      ed_r <- best_rec$edges
      network$edges <- data.frame(
        from = as.integer(ed_r$from),
        to = as.integer(ed_r$to),
        from_gene = network$genes[as.integer(ed_r$from)],
        to_gene = network$genes[as.integer(ed_r$to)],
        weight = as.numeric(ed_r$weight),
        stringsAsFactors = FALSE
      )
      network$graph <- best_rec$graph
      if (nrow(network$edges) > 0L &&
          !("weight" %in% rgraphtool::graph_edge_properties(network$graph))) {
        rgraphtool::graph_set_edge_property(
          network$graph, "weight",
          .align_edge_weights_to_graph(network$graph, network$edges$from,
                                       network$edges$to, network$edges$weight)
        )
      }
    }
    # Posterior samples drawn before polishing describe the old partition.
    network$bs_samples <- NULL
    network$is_modular <- (nrow(network$edges) > 0L) && (length(unique(blk$blocks)) > 1L)
    if (!is.null(expr) && inherits(network, "gensbm_network")) {
      mat_e <- .eigengene_input_matrix(network, .extract_expr_input(expr)$expr)
      network$eigengenes <- module_eigengenes(mat_e, blk$blocks, min_size = min_module_size)
    }
    network$polish <- list(
      method = method, dl_before = dl_before, dl_after = dl_after,
      dS = dl_after - dl_before, improved = dl_after < (dl_before - 1e-8),
      niter = total_iter, nmoves = NA_integer_, nattempts = NA_integer_,
      B0_before = b0_before, B0_after = length(unique(blk$blocks)),
      quenched = isTRUE(quench), joint = TRUE, history = NULL
    )
    return(network)
  }

  work_state <- if (is_dyn) .dynamics_to_weighted_state(network) else network$state
  dl_before <- .state_description_length(work_state)
  best_state <- work_state
  best_dl <- dl_before
  best_hist <- NULL
  tot_iter <- 0L
  tot_moves <- 0L
  tot_att <- 0L

  if (method == "restarts") {
    all_hist <- list()
    run_res <- rgraphtool::parallel_starts(nruns, function(r) {
      start_st <- if (r == 1L) {
        work_state
      } else {
        rgraphtool::mcmc_sweep(work_state, beta = 0.25, niter = 10L,
                               multiflip = TRUE)$state
      }
      .run_single_polish_pass(
        start_st, method = "anneal", beta = beta, beta_range = beta_range,
        niter = niter, wait = wait, nbreaks = nbreaks, max_niter = max_niter,
        multiflip = multiflip, quench = quench, quench_niter = quench_niter,
        history = history, mcmc_args = mcmc_args, verbose = verbose
      )
    }, cores = .gensbm_cores(cores), graph = work_state$graph)
    for (r in seq_len(nruns)) {
      res_r <- run_res[[r]]
      tot_iter <- tot_iter + res_r$niter
      tot_moves <- tot_moves + res_r$nmoves
      tot_att <- tot_att + res_r$nattempts
      if (!is.null(res_r$history)) {
        res_r$history$run <- r
        all_hist[[length(all_hist) + 1L]] <- res_r$history
      }
      if (!isTRUE(keep_best) || res_r$dl < best_dl) {
        best_dl <- res_r$dl
        best_state <- res_r$state
      }
    }
    if (length(all_hist) > 0L) best_hist <- do.call(rbind, all_hist)
  } else {
    res <- .run_single_polish_pass(
      work_state, method = method, beta = beta, beta_range = beta_range,
      niter = niter, wait = wait, nbreaks = nbreaks, max_niter = max_niter,
      multiflip = multiflip, quench = quench, quench_niter = quench_niter,
      history = history, mcmc_args = mcmc_args, verbose = verbose
    )
    tot_iter <- res$niter
    tot_moves <- res$nmoves
    tot_att <- res$nattempts
    best_hist <- res$history
    if (!isTRUE(keep_best) || res$dl < best_dl) {
      best_dl <- res$dl
      best_state <- res$state
    }
  }

  blk <- .extract_polished_blocks(best_state)
  network$state <- best_state
  network$blocks <- blk$blocks
  network$blocks_l1 <- blk$blocks_l1
  # For a dynamics fit polished on its extracted graph (joint = FALSE), best_dl
  # is a weighted-SBM DL on a different scale from the joint dynamics DL stored
  # in `entropy`; keep `entropy` and report the SBM DLs in `network$polish`.
  if (!is_dyn) network$entropy <- best_dl
  # Posterior samples drawn before polishing describe the old partition.
  network$bs_samples <- NULL
  if (inherits(network, "gensbm_network")) {
    if (identical(network$model, "null") && length(unique(blk$blocks)) > 1L &&
        best_dl < dl_before - 1e-8) {
      network$model <- "sbm_flat"
    }
    network$is_modular <- (nrow(network$edges) > 0L) && (length(unique(blk$blocks)) > 1L)
    if (!is.null(expr)) {
      mat_e <- .eigengene_input_matrix(network, .extract_expr_input(expr)$expr)
      network$eigengenes <- module_eigengenes(mat_e, blk$blocks, min_size = min_module_size)
    }
  } else if (inherits(network, "gensbm_layered_network")) {
    lg <- network$layered_graph
    me_list <- vector("list", lg$n_layers)
    names(me_list) <- lg$layer_names
    for (l in seq_len(lg$n_layers)) {
      me_list[[l]] <- module_eigengenes(
        .layer_eigengene_matrix(lg, l), blk$blocks, min_size = min_module_size
      )
    }
    network$eigengenes <- me_list
  }

  network$polish <- list(
    method = method,
    dl_before = dl_before,
    dl_after = best_dl,
    dS = best_dl - dl_before,
    improved = best_dl < (dl_before - 1e-8),
    niter = tot_iter,
    nmoves = tot_moves,
    nattempts = tot_att,
    B0_before = b0_before,
    B0_after = length(unique(blk$blocks)),
    quenched = isTRUE(quench),
    joint = FALSE,
    history = best_hist
  )
  network
}

#' Plot SBM polishing trajectory (description length and inverse temperature)
#'
#' Visualizes the per-sweep description length (and inverse temperature `beta`
#' schedule when available, e.g. under `method = "anneal"`) recorded by
#' [polish_network()] when run with `history = TRUE`.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` polished
#'   with `history = TRUE`.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- matrix(0, N, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' diag(Om) <- rowSums(abs(Om)) + 0.2
#' expr <- t(matrix(rnorm(36 * N), 36, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.2,
#'                               polish = "anneal",
#'                               polish_args = list(niter = 8L, wait = 10L,
#'                                                  max_niter = 30L, history = TRUE))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_polish_history(net)
#' }
plot_polish_history <- function(network, title = NULL) {
  .assert_gensbm_network_obj(network)
  .require_ggplot2("plot_polish_history")
  if (is.null(network$polish) || is.null(network$polish$history) ||
      nrow(network$polish$history) == 0L) {
    stop("No polishing history recorded; re-run polish_network(..., history = TRUE)",
         call. = FALSE)
  }

  h <- network$polish$history
  h$iter <- seq_len(nrow(h))
  panels <- list(data.frame(
    iter = h$iter,
    value = h$entropy,
    metric = "Description length (nats)",
    stringsAsFactors = FALSE
  ))
  fin_beta <- h$beta[is.finite(h$beta)]
  if (length(unique(fin_beta)) > 1L) {
    hb <- h[is.finite(h$beta), , drop = FALSE]
    panels[[2L]] <- data.frame(
      iter = hb$iter,
      value = hb$beta,
      metric = "Inverse temperature (beta)",
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, panels)
  df$metric <- factor(df$metric, levels = unique(df$metric))

  if (is.null(title)) {
    title <- sprintf("SBM Polishing Trajectory (%s, dS = %.2f)",
                     network$polish$method, network$polish$dS)
  }

  iter <- value <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = iter, y = value)) +
    ggplot2::geom_line(colour = "#2E7D6F", linewidth = 0.8) +
    ggplot2::labs(title = title, x = "MCMC sweep", y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
  if (length(panels) > 1L) {
    p <- p + ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 1L)
  }
  p
}
