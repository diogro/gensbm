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

# A fresh minimization of the same model as `network$state` (same graph,
# weights, degree correction and prior), as an independent posterior chain
# start. NULL for state types it cannot refit (planted partition, dynamics,
# layered): those use a single chain.
.fresh_posterior_start <- function(network) {
  st <- network$state
  g <- network$graph
  if (is.null(st) || is.null(g)) return(NULL)
  dc <- if (is.null(st$degree_corrected)) TRUE else isTRUE(st$degree_corrected)
  dp <- if (is.null(st$degree_prior)) "distributed" else st$degree_prior
  if (inherits(st, "rgraphtool_nested_weighted_block_state")) {
    rgraphtool::minimize_nested_weighted_blockmodel_dl(
      g, weights = st$weights, types = st$types, params = st$params,
      degree_corrected = dc, degree_prior = dp)
  } else if (inherits(st, "rgraphtool_weighted_block_state")) {
    rgraphtool::minimize_weighted_blockmodel_dl(
      g, weights = st$weights, types = st$types, params = st$params,
      degree_corrected = dc, degree_prior = dp)
  } else if (inherits(st, "rgraphtool_nested_block_state")) {
    rgraphtool::minimize_nested_blockmodel_dl(g, degree_corrected = dc, degree_prior = dp)
  } else if (inherits(st, "rgraphtool_block_state")) {
    rgraphtool::minimize_blockmodel_dl(g, degree_corrected = dc, degree_prior = dp)
  } else {
    NULL
  }
}

.partition_nmi <- function(x, y) {
  t <- table(x, y) / length(x)
  px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA_real_)
  nz <- t > 0
  2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy)
}

# Flat consensus labels of a partition mode (level 0 of a nested mode).
.mode_consensus_flat <- function(mode) {
  cr <- rgraphtool::mode_consensus(mode)
  as.integer(if (is.list(cr)) cr[[1L]] else cr)
}

#' Sample partitions from the posterior and measure each gene's certainty
#'
#' Samples block partitions by MCMC for a fitted `"gensbm_network"` or
#' `"gensbm_layered_network"` (or reuses stored samples), groups them into
#' posterior modes with [rgraphtool::mode_cluster_state()], and computes each
#' gene's module probabilities, their entropy, and whether the gene is in the
#' core of a module or between modules.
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
#'   gene to be labelled `"core"` rather than `"bridge"` (default `0.8`).
#' @param multiflip Whether to use merge-split / multiflip MCMC moves
#'   when calling [rgraphtool::sample_posterior()] (default `TRUE`).
#' @param nthreads Number of `rgraphtool` threads (`NULL` leaves the current setting unchanged).
#' @param chains Number of MCMC chains (default `4L`). Chain 1 starts from the
#'   fitted partition, the others from independent fresh fits of the same
#'   model, and all samples are pooled before modes are identified. A single
#'   chain rarely leaves the mode it starts in, so one chain hides
#'   multimodality: on real cohorts, 4 chains found 2-4 modes that no chain
#'   moved between. Planted-partition, dynamics and layered fits use 1 chain.
#' @param cores Optional number of forked processes for the chains (see
#'   [rgraphtool::parallel_starts()]).
#' @details
#' **Modes.** Partitions of real co-expression networks often have several
#' posterior modes with similar description lengths: different groupings of
#' the same genes that the data support about equally. `mode_table` lists
#' them with their sample share, the chains that reached them, mean
#' description length, within-mode entropy `S`, and an approximate evidence
#' `log_evidence = -mean_dl + S`. `S` is an upper bound, and differences of a
#' few tens of nats decide the evidence weights, so read them as a ranking,
#' not as probabilities. `chains_mix` is `FALSE` when no chain visited more
#' than one mode; sample shares then reflect where the chains started.
#'
#' **What holds across modes.** Rather than trusting one mode, check what
#' every mode agrees on. `module_robustness` gives, for each module of the
#' primary mode, its best Jaccard overlap with a block of each other mode
#' (`robustness` is the mean; modes with under 5% of the samples are left
#' out as transient): modules near 1 are found whatever the mode;
#' low values mark modules that exist in one reading of the data only.
#' `gene_certainty$cross_mode_stability` is the fraction of other modes in
#' which a gene stays with the bulk of its module. `mode_agreement` holds the
#' NMI between the modes' consensus partitions.
#'
#' Per-gene marginals, `max_prob` and `role` are conditional on the primary
#' mode (the largest approximate evidence); genes that switch modules
#' *between* modes can look certain within it. Read `role` together with
#' `cross_mode_stability`. Consensus labels (and the marginal columns and
#'   `second_block`) are matched to `network$blocks` at `level` by maximum
#'   gene overlap, so block `k` refers to the same module as in the fitted
#'   network, its eigengene `ME<k>` and [hub_genes()]; posterior blocks with
#'   no counterpart get new labels above the network's.
#' @return An object of class `"gensbm_posterior"` containing `consensus`,
#'   `marginals`, `gene_certainty`, `modes`, `primary_mode`, `mode_summary`,
#'   `mode_table`, `mode_agreement`, `module_robustness`, `chain_modes`,
#'   `chains`, `chains_mix`, `n_modes`, `mode_weights`, `is_multimodal`,
#'   `uncertainty`, `posterior_entropy`, `nsamples`, `level`,
#'   `certainty_threshold`, and `network`.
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
                                    multiflip = TRUE, nthreads = NULL,
                                    chains = 4L, cores = NULL) {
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
      cross_mode_stability = rep(1, N),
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

  chain_id <- NULL
  sample_dl <- NULL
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
    chains <- max(1L, as.integer(chains))
    starts <- list(network$state)
    if (chains > 1L) {
      fresh <- tryCatch(
        rgraphtool::parallel_starts(chains - 1L, function(i) .fresh_posterior_start(network),
                                    cores = .gensbm_cores(cores), graph = network$graph),
        error = function(e) NULL)
      if (is.null(fresh) || any(vapply(fresh, is.null, logical(1)))) {
        message("sample_module_posterior: this fit type cannot be restarted; using 1 chain")
      } else {
        starts <- c(starts, fresh)
      }
    }
    sps <- rgraphtool::parallel_starts(length(starts), function(i) rgraphtool::sample_posterior(
      starts[[i]], nsamples = nsamples, thin = thin, burnin = burnin, multiflip = isTRUE(multiflip)),
      cores = .gensbm_cores(cores), graph = network$graph)
    raw_samples <- unlist(lapply(sps, `[[`, "samples"), recursive = FALSE)
    chain_id <- rep(seq_along(sps), times = vapply(sps, function(z) length(z$samples), integer(1)))
    sample_dl <- unlist(lapply(sps, function(z) as.numeric(z$entropies)))
    is_nested <- isTRUE(sps[[1L]]$nested)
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
  if (is.null(chain_id)) chain_id <- rep.int(1L, length(cluster_samples))
  K <- length(mc$modes)
  mode_of <- as.integer(mc$clusters)
  mstat <- rgraphtool::mode_summary(mc)
  share <- tabulate(mode_of, nbins = K) / length(mode_of)
  n_chains_mode <- vapply(seq_len(K), function(k) length(unique(chain_id[mode_of == k])), integer(1))
  mean_dl <- if (!is.null(sample_dl) && length(sample_dl) == length(mode_of)) {
    vapply(seq_len(K), function(k) mean(sample_dl[mode_of == k]), numeric(1))
  } else {
    rep(NA_real_, K)
  }
  log_ev <- -mean_dl + mstat$posterior_entropy
  ev_w <- if (all(is.finite(log_ev))) exp(log_ev - max(log_ev)) / sum(exp(log_ev - max(log_ev))) else share
  mode_table <- data.frame(mode = seq_len(K), n_samples = tabulate(mode_of, nbins = K),
                           sample_share = share, chains = n_chains_mode, B = mstat$B,
                           mean_dl = mean_dl, entropy = mstat$posterior_entropy,
                           log_evidence = log_ev, evidence_weight = ev_w,
                           uncertainty = mstat$uncertainty)
  chain_modes <- table(chain = chain_id, mode = mode_of)
  n_ch <- length(unique(chain_id))
  chains_mix <- n_ch > 1L && any(rowSums(unclass(chain_modes) > 0) > 1L)
  # primary mode: largest approximate evidence (sample share without DLs)
  best_idx <- which.max(ev_w)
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

  # What holds across modes: each primary-mode module's best Jaccard with a
  # block of every other mode, and per gene the fraction of other modes in
  # which it stays with the bulk of its module (its module's core genes, or
  # all members when none is core).
  cons_modes <- lapply(mc$modes, .mode_consensus_flat)
  cons_primary <- cons_modes[[best_idx]]
  # modes with under 5% of the samples are transient, not readings of the data
  others <- setdiff(which(share >= 0.05), best_idx)
  mode_agreement <- matrix(NA_real_, K, K, dimnames = list(seq_len(K), seq_len(K)))
  for (a in seq_len(K)) for (b in seq_len(K)) mode_agreement[a, b] <- .partition_nmi(cons_modes[[a]], cons_modes[[b]])
  mods <- sort(unique(cons_primary))
  stay <- matrix(NA_real_, N, length(others))
  rob <- matrix(NA_real_, length(mods), length(others))
  for (j in seq_along(others)) {
    ck <- cons_modes[[others[j]]]
    for (mi in seq_along(mods)) {
      mem <- which(cons_primary == mods[mi])
      core_mem <- mem[role[mem] == "core"]
      if (!length(core_mem)) core_mem <- mem
      target <- as.integer(names(which.max(table(ck[core_mem]))))
      stay[mem, j] <- as.numeric(ck[mem] == target)
      rob[mi, j] <- max(vapply(unique(ck), function(bk) {
        other <- which(ck == bk)
        length(intersect(mem, other)) / length(union(mem, other))
      }, numeric(1)))
    }
  }
  gc_df$cross_mode_stability <- if (length(others)) rowMeans(stay) else rep(1, N)
  # module labels as in `consensus` (aligned to the network's blocks)
  mod_lab <- vapply(mods, function(m) cons[which(cons_primary == m)[1L]], integer(1))
  module_robustness <- data.frame(
    module = mod_lab, size = as.integer(table(factor(cons_primary, levels = mods))),
    robustness = if (length(others)) rowMeans(rob) else rep(1, length(mods)),
    min_jaccard = if (length(others)) apply(rob, 1, min) else rep(1, length(mods)))
  module_robustness <- module_robustness[order(-module_robustness$robustness), , drop = FALSE]
  rownames(module_robustness) <- NULL

  mtbl <- rgraphtool::mode_summary(mc)
  is_mm <- (K > 1L) && (max(share) < 0.95)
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
      mode_table = mode_table,
      mode_agreement = mode_agreement,
      module_robustness = module_robustness,
      chain_modes = chain_modes,
      chains = n_ch,
      chains_mix = chains_mix,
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
  if (!is.null(x$mode_table)) {
    print(x$mode_table, row.names = FALSE, digits = 4)
    if (x$n_modes > 1L) {
      if (!isTRUE(x$chains_mix)) {
        cat(sprintf("  %d chains, none moved between modes: sample shares reflect the starts, and evidence weights are approximate.\n",
                    x$chains))
      }
      mr <- x$module_robustness
      cat(sprintf("  modules found in every substantial mode (mean Jaccard >= 0.8): %d of %d; genes stable across modes (>= 0.8): %d of %d\n",
                  sum(mr$robustness >= 0.8), nrow(mr), sum(x$gene_certainty$cross_mode_stability >= 0.8),
                  nrow(x$gene_certainty)))
    }
  } else {
    print(x$mode_summary, row.names = FALSE)
  }
  invisible(x)
}
