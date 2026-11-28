# Bayesian MCMC posterior module sampling, consensus, and gene certainty.

# Relabel `lab` (integer vector) to agree with `ref` by greedy maximum
# overlap. Returns the map from old labels (as character) to new labels.
.label_map_to_reference <- function(lab, ref) {
  ul <- sort(unique(lab))
  ur <- sort(unique(ref))
  ov <- unclass(table(factor(lab, levels = ul), factor(ref, levels = ur)))
  map <- stats::setNames(rep(NA_integer_, length(ul)), ul)
  while (any(ov > 0)) {
    w <- which(ov == max(ov), arr.ind = TRUE)[1L, ]
    map[w[1L]] <- ur[w[2L]]
    ov[w[1L], ] <- -1
    ov[, w[2L]] <- -1
  }
  nxt <- max(c(ur, 0L)) + 1L
  for (k in which(is.na(map))) {
    map[k] <- nxt
    nxt <- nxt + 1L
  }
  map
}

#' Sample posterior module partitions and quantify gene membership certainty
#'
#' Draws or reuses MCMC posterior block partitions for a fitted `"gensbm_network"`
#' or `"gensbm_layered_network"`, aligns and clusters competing posterior modes
#' via [rgraphtool::mode_cluster_state()], and computes per-gene posterior
#' module probabilities, Shannon entropy, and core vs. bridge classification.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param nsamples Number of thinned posterior partition samples to collect
#'   (default `100L`).
#' @param thin Thinning interval between posterior samples (default `5L`).
#' @param burnin Number of burn-in sweeps before collecting samples
#'   (default `50L`).
#' @param level Hierarchy level (`0L` = finest) at which to compute per-gene
#'   marginal probabilities and consensus modules.
#' @param certainty_threshold Minimum posterior probability `max_prob` for a
#'   gene to be labeled `"core"` rather than `"bridge"` (default `0.8`).
#' @param multiflip Logical; whether to use merge-split / multiflip MCMC moves
#'   when calling [rgraphtool::sample_posterior()] (default `TRUE`).
#' @param nthreads Optional number of OpenMP/C++ threads.
#' @details Per-gene marginals, `max_prob` and `role` are conditional on the
#'   dominant partition mode (the mode with the largest posterior weight);
#'   genes that switch modules *between* modes can look certain within it.
#'   Check `is_multimodal` / `mode_table` before reading `role` as global
#'   certainty. Consensus labels (and the marginal columns and
#'   `second_block`) are matched to `network$blocks` at `level` by maximum
#'   gene overlap, so block `k` refers to the same module as in the fitted
#'   network, its eigengene `ME<k>` and [hub_genes()]; posterior blocks with
#'   no counterpart get new labels above the network's.
#' @return An S3 object of class `"gensbm_posterior"` containing `consensus`,
#'   `marginals`, `gene_certainty`, `modes`, `primary_mode`, `mode_summary`,
#'   `n_modes`, `mode_weights`, `is_multimodal`, `uncertainty`,
#'   `posterior_entropy`, `nsamples`, `level`, `certainty_threshold`, and
#'   `network`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 50L
#' Om <- matrix(0, N, N)
#' for (g in list(1:10, 11:20)) {
#'   pairs <- t(combn(g, 2L))
#'   for (r in seq_len(nrow(pairs))) {
#'     Om[pairs[r, 1L], pairs[r, 2L]] <- Om[pairs[r, 2L], pairs[r, 1L]] <- -0.14
#'   }
#' }
#' diag(Om) <- rowSums(abs(Om)) + 0.15
#' expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' post <- sample_module_posterior(net, nsamples = 20L, thin = 2L, burnin = 10L)
#' post
sample_module_posterior <- function(network, nsamples = 100L, thin = 5L,
                                    burnin = 50L, level = 0L,
                                    certainty_threshold = 0.8,
                                    multiflip = TRUE, nthreads = NULL) {
  if (!inherits(network, "gensbm_network") &&
      !inherits(network, "gensbm_layered_network")) {
    stop("network must be a gensbm_network or gensbm_layered_network object",
         call. = FALSE)
  }
  nsamples <- as.integer(nsamples)
  thin <- as.integer(thin)
  burnin <- as.integer(burnin)
  level <- as.integer(level)
  if (is.na(nsamples) || nsamples < 2L || is.na(thin) || thin < 1L ||
      is.na(burnin) || burnin < 0L || is.na(level) || level < 0L) {
    stop("nsamples (>= 2), thin (>= 1), burnin (>= 0), and level (>= 0) must be valid integers",
         call. = FALSE)
  }
  if (!is.numeric(certainty_threshold) || length(certainty_threshold) != 1L ||
      certainty_threshold <= 0 || certainty_threshold > 1) {
    stop("certainty_threshold must be in (0, 1]", call. = FALSE)
  }

  if (!is.null(nthreads)) {
    old_nt <- rgraphtool::rgraphtool_num_threads()
    rgraphtool::rgraphtool_set_num_threads(as.integer(nthreads))
    on.exit(rgraphtool::rgraphtool_set_num_threads(old_nt), add = TRUE)
  }

  N <- network$n_genes
  genes <- network$genes

  # Degenerate 0-edge or fixed null B = 1 state
  if (nrow(network$edges) == 0L || identical(network$model, "null")) {
    marg <- matrix(1, nrow = N, ncol = 1L, dimnames = list(genes, "B1"))
    cons <- rep.int(1L, N)
    gc_df <- data.frame(
      gene = genes,
      consensus_block = cons,
      max_prob = rep(1, N),
      entropy = rep(0, N),
      second_block = rep(NA_integer_, N),
      second_prob = rep(0, N),
      role = rep.int("core", N),
      stringsAsFactors = FALSE
    )
    mtbl <- data.frame(
      mode = 1L, M = 1L, weight = 1, B = 1L,
      uncertainty = 0, posterior_entropy = 0,
      description_length = network$entropy,
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        consensus = cons,
        marginals = marg,
        gene_certainty = gc_df,
        modes = NULL,
        primary_mode = NULL,
        mode_summary = mtbl,
        n_modes = 1L,
        mode_weights = 1,
        is_multimodal = FALSE,
        uncertainty = 0,
        posterior_entropy = 0,
        nsamples = 1L,
        level = level,
        certainty_threshold = certainty_threshold,
        network = network
      ),
      class = "gensbm_posterior"
    ))
  }

  if (inherits(network, "gensbm_network") &&
      !is.null(network$bs_samples) &&
      length(network$bs_samples) >= 2L) {
    raw_samples <- network$bs_samples
    is_nested <- is.list(raw_samples[[1L]])
  } else if (inherits(network$state, "rgraphtool_dynamics_block_state")) {
    rec_p <- rgraphtool::reconstruct_dynamics(
      network$state, niter = 0L, nsamples = nsamples,
      burnin = burnin, thin = thin, sbm = TRUE
    )
    raw_samples <- rec_p$bs_samples
    is_nested <- is.list(raw_samples[[1L]])
  } else {
    sp <- rgraphtool::sample_posterior(
      network$state, nsamples = nsamples, thin = thin,
      burnin = burnin, multiflip = isTRUE(multiflip)
    )
    raw_samples <- sp$samples
    is_nested <- isTRUE(sp$nested)
  }

  if (isTRUE(is_nested) && level > 0L) {
    cluster_samples <- lapply(raw_samples, function(s) {
      lv <- min(level, length(s) - 1L)
      .project_bs_level(s, level = lv)
    })
    cluster_nested <- FALSE
  } else {
    cluster_samples <- raw_samples
    cluster_nested <- isTRUE(is_nested)
  }

  mc <- rgraphtool::mode_cluster_state(cluster_samples, nested = cluster_nested)
  best_idx <- which.max(mc$weights)
  best_mode <- mc$modes[[best_idx]]

  marg <- rgraphtool::mode_marginals(best_mode, probability = TRUE, level = 0L)
  if (is.null(colnames(marg))) {
    colnames(marg) <- paste0("B", seq_len(ncol(marg)))
  }
  rownames(marg) <- genes

  cons_raw <- rgraphtool::mode_consensus(best_mode)
  cons <- if (is.list(cons_raw)) as.integer(cons_raw[[1L]]) else as.integer(cons_raw)

  B_cols <- ncol(marg)
  max_prob <- numeric(N)
  ent <- numeric(N)
  sec_blk <- rep(NA_integer_, N)
  sec_prob <- numeric(N)

  for (i in seq_len(N)) {
    p <- as.numeric(marg[i, ])
    ord <- order(p, decreasing = TRUE)
    max_prob[i] <- p[ord[1L]]
    if (B_cols >= 2L) {
      sec_blk[i] <- ord[2L]
      sec_prob[i] <- p[ord[2L]]
    }
    p_nz <- p[p > 0]
    ent[i] <- if (length(p_nz) > 0L) -sum(p_nz * log(p_nz)) else 0
  }

  # Align labels with the fitted network's blocks at this level.
  ref_blocks <- tryCatch(.resolve_block_vector(network, level = level),
                         error = function(e) NULL)
  if (!is.null(ref_blocks) && length(ref_blocks) == N) {
    lmap <- .label_map_to_reference(cons, ref_blocks)
    cons <- unname(lmap[as.character(cons)])
    col_new <- unname(lmap[as.character(seq_len(B_cols))])
    if (anyNA(col_new)) {
      free <- setdiff(seq_len(max(c(col_new, ref_blocks), na.rm = TRUE) + B_cols), col_new)
      col_new[is.na(col_new)] <- free[seq_len(sum(is.na(col_new)))]
    }
    colnames(marg) <- paste0("B", col_new)
    sec_blk <- ifelse(is.na(sec_blk), NA_integer_, col_new[sec_blk])
  }

  role <- ifelse(max_prob >= certainty_threshold, "core", "bridge")
  gc_df <- data.frame(
    gene = genes,
    consensus_block = cons,
    max_prob = max_prob,
    entropy = ent,
    second_block = sec_blk,
    second_prob = sec_prob,
    role = role,
    stringsAsFactors = FALSE
  )

  mtbl <- rgraphtool::mode_summary(mc)
  is_mm <- (mc$K > 1L) && (max(mc$weights) < 0.95)
  unc <- rgraphtool::mode_uncertainty(best_mode)
  pent <- rgraphtool::mode_entropy(mc)

  structure(
    list(
      consensus = cons,
      marginals = marg,
      gene_certainty = gc_df,
      modes = mc,
      primary_mode = best_mode,
      mode_summary = mtbl,
      n_modes = mc$K,
      mode_weights = mc$weights,
      is_multimodal = is_mm,
      uncertainty = unc,
      posterior_entropy = pent,
      nsamples = length(cluster_samples),
      level = level,
      certainty_threshold = certainty_threshold,
      network = network
    ),
    class = "gensbm_posterior"
  )
}

#' @noRd
#' @export
print.gensbm_posterior <- function(x, ...) {
  n_core <- sum(x$gene_certainty$role == "core")
  n_bridge <- sum(x$gene_certainty$role == "bridge")
  cat(sprintf(
    "<gensbm_posterior: %d samples, K = %d mode%s%s, B = %d, core = %d, bridge = %d, mean certainty = %.3f>\n",
    x$nsamples, x$n_modes, if (x$n_modes == 1L) "" else "s",
    if (isTRUE(x$is_multimodal)) " [multimodal]" else "",
    length(unique(x$consensus)), n_core, n_bridge,
    mean(x$gene_certainty$max_prob)
  ))
  print(x$mode_summary, row.names = FALSE)
  invisible(x)
}
