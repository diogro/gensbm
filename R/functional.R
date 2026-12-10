# Functional modules from correlations: the nested block-factor model
# (rgraphtool::sample_block_factor) on expression residuals.

# Best Jaccard of each reference group with a group of every other
# partition, averaged over the other partitions.
.jaccard_robustness <- function(ref_groups, others) {
  vapply(ref_groups, function(mem) {
    mean(vapply(others, function(q) {
      tab <- table(q[mem])
      sizes <- tabulate(q, max(q))[as.integer(names(tab))]
      max(as.numeric(tab) / (length(mem) + sizes - as.numeric(tab)))
    }, numeric(1)))
  }, numeric(1))
}

# Per-chain diagnostics of a block-factor posterior over the kept sweeps:
# the mean log posterior (up to a constant shared by the chains), its rise
# from the first to the second half, its standard deviation within each
# half, the number of blocks, and the overlap of the chain's level-1
# consensus with the pooled one. Chains that sample the same distribution
# share `log_posterior` up to `sd` and have no `rise`.
.chain_diagnostics <- function(post, burnin, cons, pooled) {
  rows <- lapply(seq_along(post$chains), function(k) {
    ch <- post$chains[[k]]
    keep <- ch$trace[, "sweep"] > burnin
    lp <- rowSums(ch$log_prob)[keep]
    half <- seq_along(lp) <= length(lp) %/% 2L
    data.frame(
      chain = k, log_posterior = mean(lp),
      rise = if (length(lp) >= 4L) mean(lp[!half]) - mean(lp[half]) else NA_real_,
      sd = if (length(lp) >= 4L) sqrt((stats::var(lp[half]) + stats::var(lp[!half])) / 2) else NA_real_,
      blocks = mean(ch$trace[keep, "B1"]),
      agreement = rgraphtool::partition_overlap(cons[[k]][[1L]], pooled),
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$log_posterior <- out$log_posterior - max(out$log_posterior)
  out
}

# Whether the chains were still climbing: the mean rise of the log posterior
# between the halves of the kept sweeps exceeds its spread within a half.
.chains_still_rising <- function(tab) {
  ok <- is.finite(tab$rise) & is.finite(tab$sd)
  any(ok) && mean(tab$rise[ok]) > mean(tab$sd[ok])
}

# Make a list of per-level label vectors nested: every level-h group takes
# the majority level-(h+1) label of its genes.
.nest_labels <- function(labs) {
  if (length(labs) < 2L) return(labs)
  for (h in seq_along(labs)[-1L]) {
    below <- labs[[h - 1L]]
    up <- labs[[h]]
    maj <- tapply(up, below, function(v) as.integer(names(which.max(table(v)))))
    v <- as.integer(maj[as.character(below)])
    labs[[h]] <- match(v, unique(v))
  }
  labs
}

#' Functional modules from correlations (nested block-factor model)
#'
#' Finds modules of co-varying genes, and programs of co-varying modules,
#' directly from the correlations of expression residuals. No network is
#' built and nothing is thresholded.
#'
#' The model is a tree of hidden drivers. Every gene in a module is a noisy
#' copy of the module's driver, with its own strength (a loading between -1
#' and 1). Every module driver is in turn a noisy copy of a program's driver,
#' and so on up the levels. Two genes correlate by the product of the
#' strengths along the path between them. Loadings are averaged over, and
#' the number of modules and programs is sampled from the posterior
#' ([rgraphtool::sample_block_factor()]).
#'
#' Use this for the *functional* question: which genes co-vary, whatever the
#' cause (a shared regulator, a pathway, cell-type composition).
#' [fit_expression_network()] answers the *regulatory* question of direct
#' links between genes. Partial correlations remove the shared driver that
#' defines a co-expression module, so modules of this kind are largely
#' invisible to it.
#'
#' What the result says:
#' - A gene that shares no driver with any other gene is left unassigned
#'   (`module` is `NA`). On pure noise every gene is.
#' - Posterior chains of this model rarely move between modes, and they
#'   settle at different values of the log posterior (`chain_diagnostics`).
#'   The reported modules are therefore the consensus over the kept samples
#'   of all chains together, which is more reproducible between runs than
#'   the consensus of any one chain. It summarizes the chains; it is not an
#'   average over the posterior, because the chains do not mix.
#' - Robustness is measured against the chains: a module is robust when the
#'   chains' own consensus partitions hold a group with Jaccard overlap of
#'   at least `min_robustness` on average. Report robust modules, not one
#'   partition.
#' - Agreement between chains cannot tell discrete modules from a continuum
#'   that every chain cuts the same way.
#' - A level with fewer than five groups to score has no robustness
#'   summary: one group changing would move it by tens of points.
#'
#' @inheritParams fit_expression_network
#' @param levels Levels of the hierarchy above the genes (default 3:
#'   modules, programs, and one level above).
#' @param positive If `TRUE`, gene loadings are positive, so anti-correlated
#'   genes fall in different modules, joined by a program. The default
#'   keeps a free sign: anti-correlated genes may share a module.
#' @param chains Independent chains (default 8). Robustness is measured
#'   between them, so use at least 4.
#' @param sweeps,burnin,thin Sweeps kept per chain after `burnin` (default:
#'   as many as `sweeps`); every `thin`-th is stored.
#' @param cores Forked workers for the chains.
#' @param min_module_size Smallest module reported and scored (default 5).
#' @param min_robustness Robustness at which a module counts as robust
#'   (default 0.8).
#' @param null_check Run short chains on matched noise (same genes and
#'   residual df) and report the share of genes it groups. `NULL` (default)
#'   does so when there are more than 10 genes per residual df, where noise
#'   forms pairs of genes; `TRUE` or `FALSE` forces it.
#' @param keep_posterior Keep the `block_factor_posterior` in the result.
#' @param keep_residuals If `TRUE` (default), keep the residuals (`residuals`,
#'   genes x samples), which `plot(type = "correlation")` needs. Set `FALSE`
#'   to save memory.
#' @return An object of class `gensbm_functional_modules`:
#' \describe{
#'   \item{`genes`}{A data frame, one row per gene: `gene`, `module`
#'     (level 1; `NA` when the gene shares no driver or its module is
#'     smaller than `min_module_size`), `module_robust`, one column per
#'     higher level (`level2`, ...; `NA` when the gene's module stands
#'     alone at that level), `loading`, the gene's loading on the latent
#'     factor of its module (the posterior mean over the kept sweeps of all
#'     chains, counting a sweep in which the gene is outside the module as
#'     zero), and `kme`, the correlation of the gene with its module
#'     eigengene. The sign of `loading` is relative within a module and is
#'     oriented to agree with `kme`.}
#'   \item{`factor_loadings`}{The output of
#'     [rgraphtool::block_factor_loadings()] for the reported modules:
#'     `loading`, `loading_sq` (posterior mean of the squared loading, the
#'     share of the gene's variance that the module's factor explains) and
#'     `membership`.}
#'   \item{`levels`}{A list of data frames, one per level: `group`, `size`
#'     (genes), `children` (groups of the level below), `robustness` and
#'     `robust`. Above level 1 only groups with at least two children are
#'     listed.}
#'   \item{`summary`}{One row per level: groups, robust groups, and the
#'     share of genes in robust groups (`NA` with fewer than five groups).}
#'   \item{`modules`}{Named integer vector of level-1 labels for every gene
#'     (singletons included), usable as `blocks` elsewhere.}
#'   \item{`eigengenes`}{[module_eigengenes()] of the reported modules.}
#'   \item{`residuals`}{The scaled residuals the model was fitted to (genes x
#'     samples), with `keep_residuals = TRUE`.}
#'   \item{`shared`}{Share of genes that share a driver, averaged over the
#'     kept sweeps; `noise_shared` is the same on matched noise.}
#'   \item{`chain_diagnostics`}{One row per chain, over the kept sweeps:
#'     `log_posterior` (mean, relative to the best chain), `rise` (its mean
#'     in the second half minus the first), `sd` (its spread within a
#'     half), `blocks` and `agreement` (overlap of the chain's own consensus
#'     with the reported modules). Chains that sample the same distribution
#'     differ in `log_posterior` by about `sd` and have no `rise`. Printing
#'     the fit says so when the mean `rise` exceeds the mean `sd`: the
#'     chains were still improving, and more sweeps would change the
#'     modules.}
#'   \item{`chain_agreement`}{Mean pairwise overlap of the chains' level-1
#'     consensus partitions.}
#' }
#' @seealso [fit_expression_network()] for the regulatory network.
#' @examples
#' set.seed(1)
#' M <- 60
#' drivers <- matrix(rnorm(3 * M), 3, M)
#' b <- rep(1:3, each = 15)
#' expr <- 0.8 * drivers[b, ] + 0.6 * matrix(rnorm(45 * M), 45, M)
#' rownames(expr) <- paste0("g", 1:45)
#' fm <- fit_functional_modules(expr, chains = 4, sweeps = 50)
#' fm
#' table(fm$genes$module, b)
#' @export
fit_functional_modules <- function(expr, col_data = NULL, design = NULL, assay = NULL,
                                   transform = c("zscore", "nonparanormal", "none"),
                                   levels = 3L, positive = FALSE,
                                   chains = 8L, sweeps = 1000L, burnin = sweeps, thin = 10L,
                                   cores = NULL, min_module_size = 5L, min_robustness = 0.8,
                                   null_check = NULL, keep_posterior = TRUE,
                                   keep_residuals = TRUE) {
  transform <- match.arg(transform)
  chains <- as.integer(chains); levels <- as.integer(levels)
  if (chains < 2L) stop("chains must be at least 2: robustness is measured between chains", call. = FALSE)
  if (levels < 1L) stop("levels must be at least 1", call. = FALSE)
  if (sweeps %/% thin < 2L) stop("sweeps / thin must keep at least 2 samples per chain", call. = FALSE)
  min_module_size <- max(2L, as.integer(min_module_size))

  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  N <- nrow(mat)
  genes <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(N))
  rownames(mat) <- genes
  .warn_if_count_like(mat, "fit_functional_modules")
  if (isTRUE(inp$projected) && is.null(design)) {
    if (transform == "nonparanormal") {
      warning("transform = 'nonparanormal' is not defined on projected coordinates; using 'zscore'",
              call. = FALSE)
      transform <- "zscore"
    }
    Zp <- if (transform == "none") mat else .scale_rows_known_mean(mat, ncol(mat))
    res <- list(Z = Zp, R = Zp, E = mat, df = ncol(mat), proj = NULL)
  } else {
    res <- .residualize(mat, design = design, col_data = col_data, transform = transform)
  }
  .check_zero_variance_rows(res$E, genes)
  fit <- .functional_modules_from_residuals(
    res, genes, levels = levels, positive = positive, chains = chains, sweeps = sweeps,
    burnin = burnin, thin = thin, cores = cores, min_module_size = min_module_size,
    min_robustness = min_robustness, null_check = null_check, keep_posterior = keep_posterior
  )
  if (isTRUE(keep_residuals)) {
    fit$residuals <- res$R
    rownames(fit$residuals) <- genes
  }
  fit
}

# The fit itself, from the three residual forms of `.residualize()`: `Z`
# (N x df coordinates, for the sampler), `R` (scaled, sample space, for
# loadings) and `E` (unscaled, sample space, for eigengenes).
.functional_modules_from_residuals <- function(res, genes, levels, positive, chains, sweeps,
                                               burnin, thin, cores, min_module_size,
                                               min_robustness, null_check, keep_posterior,
                                               layers = NULL) {
  N <- length(genes)
  Z <- res$Z
  rownames(Z) <- genes
  df <- res$df
  if (df < 3L) stop("fit_functional_modules needs at least 3 residual degrees of freedom", call. = FALSE)

  # `layers`: the condition of every column of Z. The tree is shared and
  # every loading is one per condition.
  post <- rgraphtool::sample_block_factor(Z, levels = levels, positive = positive,
                                          sweeps = sweeps, burnin = burnin, thin = thin,
                                          chains = chains, cores = cores, layers = layers)
  tr <- do.call(rbind, lapply(post$chains, function(ch) {
    ch$trace[ch$trace[, "sweep"] > burnin, , drop = FALSE]
  }))
  shared <- mean(tr[, "genes_grouped"]) / N

  # Consensus labels per chain and level, and the consensus pooled over the
  # kept samples of every chain, which is what is reported. Chains rarely
  # visit each other's partitions, so the pooled consensus is more
  # reproducible than that of any one chain; each chain's own consensus
  # scores robustness.
  cons <- lapply(seq_len(chains), function(k) {
    lapply(seq_len(levels), function(h) {
      as.integer(rgraphtool::block_factor_labels(post, level = h, chain = k, sample = "consensus"))
    })
  })
  pooled <- lapply(seq_len(levels), function(h) {
    as.integer(rgraphtool::block_factor_labels(post, level = h, chain = "all", sample = "consensus"))
  })
  ov <- matrix(1, chains, chains)
  for (i in seq_len(chains - 1L)) for (j in (i + 1L):chains) {
    ov[i, j] <- ov[j, i] <- rgraphtool::partition_overlap(cons[[i]][[1L]], cons[[j]][[1L]])
  }
  labs <- .nest_labels(pooled)
  chain_tab <- .chain_diagnostics(post, burnin, cons, pooled[[1L]])

  level_tabs <- vector("list", levels)
  summ <- vector("list", levels)
  gene_cols <- list()
  for (h in seq_len(levels)) {
    # above level 1, a group holds only the genes of reported groups one
    # level below (genes of small or unassigned modules carry no label)
    lab <- labs[[h]]
    if (h > 1L) lab[is.na(gene_cols[[h - 1L]])] <- NA_integer_
    on <- which(!is.na(lab))
    groups <- split(on, lab[on])
    size <- lengths(groups)
    children <- if (h == 1L) size else {
      vapply(groups, function(m) length(unique(gene_cols[[h - 1L]][m])), integer(1))
    }
    # level 1: modules of enough genes; above: groups of >= 2 reported
    # children
    keep <- if (h == 1L) size >= min_module_size else children >= 2L
    ids <- as.integer(names(groups))[keep]
    # robustness against every chain's consensus at this level
    rob <- if (length(ids)) {
      .jaccard_robustness(groups[keep], lapply(cons, `[[`, h))
    } else numeric(0)
    tab <- data.frame(group = ids, size = as.integer(size[keep]), children = as.integer(children[keep]),
                      robustness = as.numeric(rob), robust = as.numeric(rob) >= min_robustness,
                      stringsAsFactors = FALSE)
    tab <- tab[order(-tab$size), , drop = FALSE]
    rownames(tab) <- NULL
    level_tabs[[h]] <- tab
    col <- ifelse(!is.na(lab) & lab %in% ids, lab, NA_integer_)
    gene_cols[[h]] <- col
    scored <- nrow(tab) >= 5L
    summ[[h]] <- data.frame(
      level = h, groups = nrow(tab), robust = sum(tab$robust),
      genes_in_groups = sum(tab$size) / N,
      genes_in_robust = if (scored) sum(tab$size[tab$robust]) / N else NA_real_,
      stringsAsFactors = FALSE)
  }
  names(level_tabs) <- paste0("level", seq_len(levels))

  me <- module_eigengenes(res$E, ifelse(is.na(gene_cols[[1L]]), 0L, gene_cols[[1L]]),
                          min_module_size = min_module_size)
  keep_me <- colnames(me$eigengenes) != "ME0"
  me <- list(eigengenes = me$eigengenes[, keep_me, drop = FALSE], pve = me$pve[keep_me],
             block_sizes = me$block_sizes[keep_me])
  loading <- rep(NA_real_, N)
  for (nm in colnames(me$eigengenes)) {
    idx <- which(gene_cols[[1L]] == as.integer(sub("^ME", "", nm)))
    loading[idx] <- suppressWarnings(stats::cor(t(res$R[idx, , drop = FALSE]), me$eigengenes[, nm]))[, 1L]
  }
  gene_tab <- data.frame(gene = genes, module = gene_cols[[1L]],
                         module_robust = gene_cols[[1L]] %in% level_tabs[[1L]]$group[level_tabs[[1L]]$robust],
                         stringsAsFactors = FALSE)
  for (h in seq_len(levels)[-1L]) gene_tab[[paste0("level", h)]] <- gene_cols[[h]]
  # Loadings on the module's latent factor, from the sampler: the posterior
  # mean over the kept sweeps of all chains, one column per layer. `kme` is
  # the correlation with the module eigengene, which orients them.
  fl <- rgraphtool::block_factor_loadings(
    post, labels = gene_cols[[1L]],
    reference = if (is.null(layers)) matrix(loading, ncol = 1L) else NULL
  )
  if (is.null(layers)) gene_tab$loading <- fl$loading[, 1L]
  gene_tab$kme <- loading

  if (is.null(null_check)) null_check <- N > 10 * df
  noise_shared <- NA_real_
  if (isTRUE(null_check)) {
    Z0 <- matrix(stats::rnorm(N * df), N, df)
    np <- rgraphtool::sample_block_factor(Z0, levels = levels, positive = positive, sweeps = 100L,
                                          burnin = 50L, thin = 50L, chains = 2L, cores = cores,
                                          layers = layers)
    ntr <- do.call(rbind, lapply(np$chains, function(ch) ch$trace[ch$trace[, "sweep"] > 50L, , drop = FALSE]))
    noise_shared <- mean(ntr[, "genes_grouped"]) / N
  }

  structure(list(
    genes = gene_tab, levels = level_tabs, summary = do.call(rbind, summ),
    modules = stats::setNames(labs[[1L]], genes), eigengenes = me,
    factor_loadings = fl,
    shared = shared, noise_shared = noise_shared,
    chain_diagnostics = chain_tab, chain_agreement = mean(ov[upper.tri(ov)]),
    n_genes = N, df_resid = df, positive = isTRUE(positive), chains = chains,
    min_module_size = min_module_size, min_robustness = min_robustness,
    posterior = if (isTRUE(keep_posterior)) post else NULL),
    class = "gensbm_functional_modules")
}

#' @export
print.gensbm_functional_modules <- function(x, ...) {
  cat(sprintf("Functional modules (nested block-factor model): %d genes, %d residual df, %d chains\n",
              x$n_genes, x$df_resid, x$chains))
  cat(sprintf("  genes sharing a driver: %.1f%%", 100 * x$shared))
  if (is.finite(x$noise_shared)) cat(sprintf(" (matched noise: %.1f%%)", 100 * x$noise_shared))
  cat("\n")
  names_h <- c("modules", "programs")
  for (i in seq_len(nrow(x$summary))) {
    s <- x$summary[i, ]
    what <- if (i <= 2L) names_h[i] else "groups"
    if (s$groups == 0L) {
      cat(sprintf("  level %d: no %s\n", s$level, what))
    } else if (is.na(s$genes_in_robust)) {
      cat(sprintf("  level %d: %d %s holding %.0f%% of genes; %d robust across chains (too few for a stable share)\n",
                  s$level, s$groups, what, 100 * s$genes_in_groups, s$robust))
    } else {
      cat(sprintf("  level %d: %d %s holding %.0f%% of genes; %d robust across chains, holding %.0f%%\n",
                  s$level, s$groups, what, 100 * s$genes_in_groups, s$robust, 100 * s$genes_in_robust))
    }
  }
  cd <- x$chain_diagnostics
  if (!is.null(cd) && all(is.finite(cd$sd))) {
    cat(sprintf("  chains: log posterior spread %.0f between chains, %.0f within; agreement with the reported modules %.2f\n",
                stats::sd(cd$log_posterior), mean(cd$sd), mean(cd$agreement)))
    if (.chains_still_rising(cd)) {
      cat("  -> the chains were still improving over the kept sweeps: more sweeps would change the modules\n")
    }
  }
  if (x$summary$groups[1L] == 0L) {
    cat("  -> no shared structure: genes do not co-vary beyond noise\n")
  } else if (is.finite(x$noise_shared) && x$shared <= 2 * x$noise_shared) {
    cat("  -> matched noise groups as many genes: do not interpret these modules\n")
  } else {
    cat("  -> report the robust modules; chain agreement does not prove modules are discrete\n")
  }
  invisible(x)
}

# Modularity of a partition on the weighted graph whose edge weights are the
# squared correlations between genes, and each group's contribution to it:
#   q_r = e_rr / 2E - (e_r / 2E)^2,   Q = sum_r q_r
# (e_rr: twice the weight inside group r; e_r: total weight on its genes; 2E:
# total). This is the per-group assortativity of Zhang and Peixoto (2020) up
# to the factor B. No gene x gene matrix is formed: with unit rows U
# (N x df), sum_{i in r, j in s} r_ij^2 = tr(G_r G_s), G_r = U_r' U_r.
# `labels`: one label per gene, NA for genes in no group (each alone).
# `Z`: genes x samples (or x residual coordinates); rows are centred here, so
# the inner products of the unit rows are correlations.
.correlation_modularity <- function(Z, labels) {
  Z <- Z - rowMeans(Z)
  U <- Z / sqrt(rowSums(Z^2))
  N <- nrow(U)
  G_tot <- crossprod(U)
  k_gene <- rowSums((U %*% G_tot) * U) - 1      # weight on each gene, self excluded
  two_E <- sum(k_gene)
  ids <- sort(unique(labels[!is.na(labels)]))
  q <- vapply(ids, function(id) {
    idx <- which(labels == id)
    e_rr <- sum(crossprod(U[idx, , drop = FALSE])^2) - length(idx)
    e_rr / two_E - (sum(k_gene[idx]) / two_E)^2
  }, numeric(1))
  alone <- is.na(labels)
  list(group = ids, q = q, Q = sum(q) - sum((k_gene[alone] / two_E)^2))
}

#' Functional modules across conditions
#'
#' Finds one set of co-expression modules and programs for several
#' conditions, and describes how strongly each module holds together in each
#' condition. It is the correlation-scale counterpart of
#' [fit_layered_expression_network()].
#'
#' @details
#' Every condition is residualized and scaled by itself, so differences in
#' mean or variance between conditions do not enter. The conditions are then
#' the layers of one model ([fit_functional_modules()] with
#' `rgraphtool::sample_block_factor(layers = )`): they share the modules and
#' the programs above them, and every gene has one loading per condition.
#' A gene that follows a module in one condition and not in another stays
#' in the module, with a loading near zero where it does not follow. So the
#' modules are a common reference for all conditions, and what differs
#' between conditions is read from the loadings, not from the partition.
#'
#' On that shared set of modules, each condition gets its own description,
#' read from the model: each gene's loading on the module's latent factor in
#' that condition (`loading_<condition>`, the posterior mean over the kept
#' sweeps), and the module's coherence (`coherence_<condition>`), the mean
#' over its genes of the squared loading, which is the share of their
#' variance that the module's factor explains there. A module that exists in
#' one condition only shows a high coherence there and a low one elsewhere.
#' The loadings of unrelated genes are not zero: a factor finds whatever
#' direction a few unrelated genes share by chance. In a simulated module of
#' 12 genes that is noise in one condition of 50 samples, coherence was
#' 0.12, against 0.16 for the share of variance on the first principal
#' component. The modularity below has no such floor.
#' `kme_<condition>` keeps the correlation with the module eigengene computed
#' in the condition, and `module_cor` the correlations between module
#' eigengenes.
#'
#' With `independent = TRUE` the model is also fitted to each condition
#' alone, and `found_<condition>` gives the best Jaccard overlap of each
#' shared module with a module of that fit. Compare it with `robustness`,
#' the same overlap between chains of the shared fit: a module that
#' independent chains agree on but a condition's own fit does not find is
#' not supported by that condition alone.
#'
#' These are descriptions, not tests. To test whether coordination within or
#' between modules differs between conditions, pass the fit to [fit_cilp()]
#' as `blocks`. The fit is also accepted wherever a
#' [fit_functional_modules()] fit is.
#'
#' Whether one condition is more modular than another is answered by the
#' modularity of the shared modules in each condition. The genes form a
#' weighted graph whose edge weights are the squared correlations within
#' the condition, and each module contributes
#' \eqn{q_r = e_{rr} / 2E - (e_r / 2E)^2}, where \eqn{e_{rr}} is twice the
#' weight inside the module, \eqn{e_r} the total weight on its genes and
#' \eqn{2E} the total weight. This is the per-group assortativity of Zhang
#' and Peixoto (2020) up to the factor \eqn{B}, and what
#' [block_assortativity()] calls `modularity_contrib`. The contributions
#' (`modularity_<condition>`) sum to the modularity \eqn{Q} of the condition
#' (`condition_summary$modularity`), together with the small negative terms
#' of the genes in no module. [differential_modularity()] tests whether they
#' differ between two conditions. The expected weight \eqn{(e_r / 2E)^2} takes
#' out the correlation that unrelated genes show by chance, so modularity
#' has no noise floor of the kind coherence has.
#'
#' `variance_explained` is the share of the genes' variance that the
#' modules' factors explain in that condition (the mean squared loading,
#' with genes in no module counted as zero).
#'
#' @param expr Expression for all conditions (a matrix, `SummarizedExperiment`
#'   or `DGEList`, split by `condition`), or a named list with one expression
#'   object per condition. Only genes measured in every condition are used.
#' @param condition Name of the column of `col_data` that holds the
#'   condition, or a vector with one value per sample. Not needed when `expr`
#'   is a list.
#' @param col_data Sample metadata, or a list of them when `expr` is a list.
#' @param design Nuisance design projected out within each condition (a
#'   formula or matrix, or a list with one per condition). Do not include the
#'   condition.
#' @param independent If `TRUE` (default), also fit each condition alone.
#' @param keep_residuals If `TRUE` (default), keep each condition's residuals
#'   (`layer_residuals`, genes x samples), which [differential_modularity()]
#'   needs.
#' @inheritParams fit_functional_modules
#' @return An object of class `c("gensbm_layered_functional_modules",
#'   "gensbm_functional_modules")`: the elements of a
#'   [fit_functional_modules()] fit for the shared modules, plus
#' \describe{
#'   \item{`genes`}{with `loading_<condition>` (loading on the module's
#'     latent factor in that condition) and `kme_<condition>` (correlation
#'     with the module eigengene of that condition) per condition, in place
#'     of `loading`. `factor_loadings` holds the full matrices.}
#'   \item{`condition_summary`}{One row per condition: residual `df`,
#'     `modularity` (\eqn{Q} of the shared modules on the squared
#'     correlations of that condition), `variance_explained` (mean squared loading over all genes, with genes
#'     in no module counted as 0) and `variance_explained_in_modules` (over
#'     the genes in modules).}
#'   \item{`condition_modules`}{One row per reported module: `module`, `size`,
#'     `robustness`, `coherence_<condition>`, `modularity_<condition>` (the
#'     module's contribution to the modularity of that condition), and
#'     `found_<condition>` when `independent = TRUE`.}
#'   \item{`module_cor`}{A list with one matrix per condition: correlations
#'     between the module eigengenes within that condition.}
#'   \item{`independent`}{The fit of each condition alone, or `NULL`.}
#'   \item{`layer_names`, `layer_samples`, `layer_df`}{The conditions, their
#'     samples (rows of `eigengenes$eigengenes`, in this order) and residual
#'     degrees of freedom.}
#' }
#' @references Zhang, L. and Peixoto, T. P. (2020). Statistical inference of
#'   assortative community structures. *Physical Review Research* 2, 043271.
#' @seealso [fit_functional_modules()], [fit_cilp()], [block_assortativity()],
#'   [fit_layered_expression_network()].
#' @examples
#' set.seed(1)
#' M <- 80
#' cond <- rep(c("a", "b"), each = M / 2)
#' f <- matrix(rnorm(3 * M), 3, M)
#' # module 3 holds together in condition "a" only
#' strength <- rbind(rep(0.8, M), rep(0.8, M), ifelse(cond == "a", 0.8, 0))
#' b <- rep(1:3, each = 12)
#' expr <- strength[b, ] * f[b, ] + sqrt(1 - strength[b, ]^2) * matrix(rnorm(36 * M), 36, M)
#' dimnames(expr) <- list(paste0("g", 1:36), paste0("s", 1:M))
#' lfm <- fit_layered_functional_modules(expr, condition = cond, chains = 3, sweeps = 60)
#' lfm
#' lfm$condition_modules
#' @export
fit_layered_functional_modules <- function(expr, condition = NULL, col_data = NULL, design = NULL,
                                           assay = NULL,
                                           transform = c("zscore", "nonparanormal", "none"),
                                           levels = 3L, positive = FALSE,
                                           chains = 8L, sweeps = 1000L, burnin = sweeps, thin = 10L,
                                           cores = NULL, min_module_size = 5L,
                                           min_robustness = 0.8, independent = TRUE,
                                           null_check = NULL, keep_posterior = TRUE,
                                           keep_residuals = TRUE) {
  transform <- match.arg(transform)
  chains <- as.integer(chains); levels <- as.integer(levels)
  if (chains < 2L) stop("chains must be at least 2: robustness is measured between chains", call. = FALSE)
  if (levels < 1L) stop("levels must be at least 1", call. = FALSE)
  if (sweeps %/% thin < 2L) stop("sweeps / thin must keep at least 2 samples per chain", call. = FALSE)
  min_module_size <- max(2L, as.integer(min_module_size))

  layers_in <- .split_layered_inputs(expr, condition = condition, col_data = col_data, assay = assay)
  layer_names <- names(layers_in)
  C <- length(layers_in)
  rn_list <- lapply(layers_in, function(x) rownames(x$expr))
  if (any(vapply(rn_list, is.null, logical(1)))) {
    stop("fit_layered_functional_modules needs gene names (rownames) on the expression data",
         call. = FALSE)
  }
  genes <- Reduce(intersect, rn_list)
  N <- length(genes)
  if (N < 4L) stop("At least 4 genes measured in all conditions are required", call. = FALSE)
  .report_gene_sets(rn_list, layer_names, union_hint = FALSE)
  design_list <- if (is.list(design) && !inherits(design, "formula") && length(design) == C) {
    design
  } else {
    replicate(C, design, simplify = FALSE)
  }

  res_list <- design_mats <- vector("list", C)
  names(res_list) <- names(design_mats) <- layer_names
  for (l in seq_len(C)) {
    mat_l <- layers_in[[l]]$expr[genes, , drop = FALSE]
    if (is.null(colnames(mat_l))) colnames(mat_l) <- paste0(layer_names[l], "_", seq_len(ncol(mat_l)))
    .warn_if_count_like(mat_l, "fit_layered_functional_modules")
    res_l <- .project_layer_nuisance(mat_l, design = design_list[[l]],
                                     col_data = layers_in[[l]]$col_data, transform = transform)
    .check_zero_variance_rows(res_l$E, genes, what = sprintf("layer '%s'", layer_names[l]))
    if (res_l$df < 3L) {
      stop(sprintf("condition '%s' has fewer than 3 residual degrees of freedom", layer_names[l]),
           call. = FALSE)
    }
    res_list[[l]] <- res_l
    if (!is.null(design_list[[l]])) {
      design_mats[[l]] <- .build_design_matrix(design_list[[l]], layers_in[[l]]$col_data, ncol(mat_l))
    }
  }
  pooled <- list(
    Z = do.call(cbind, lapply(res_list, `[[`, "Z")),
    R = do.call(cbind, lapply(res_list, `[[`, "R")),
    E = do.call(cbind, lapply(res_list, `[[`, "E")),
    df = sum(vapply(res_list, `[[`, numeric(1), "df"))
  )
  layer_samples <- lapply(res_list, function(r) colnames(r$R))
  layer_of <- rep(layer_names, lengths(layer_samples))

  fit <- .functional_modules_from_residuals(
    pooled, genes, levels = levels, positive = positive, chains = chains, sweeps = sweeps,
    burnin = burnin, thin = thin, cores = cores, min_module_size = min_module_size,
    min_robustness = min_robustness, null_check = null_check, keep_posterior = keep_posterior,
    layers = rep(layer_names, vapply(res_list, function(r) ncol(r$Z), integer(1)))
  )
  rownames(fit$eigengenes$eigengenes) <- unlist(layer_samples, use.names = FALSE)

  # the shared modules, described in each condition
  mod <- fit$genes$module
  ids <- fit$levels$level1$group
  me_all <- fit$eigengenes$eigengenes
  cm <- data.frame(module = ids, size = fit$levels$level1$size,
                   robustness = fit$levels$level1$robustness, stringsAsFactors = FALSE)
  module_cor <- vector("list", C)
  names(module_cor) <- layer_names
  modularity_l <- stats::setNames(numeric(C), layer_names)
  for (l in seq_len(C)) {
    nm <- layer_names[l]
    res_l <- res_list[[l]]
    in_l <- layer_of == nm
    coh <- rep(NA_real_, length(ids))
    load_l <- rep(NA_real_, N)
    fl_l <- fit$factor_loadings$loading[, nm]
    for (i in seq_along(ids)) {
      idx <- which(mod == ids[i])
      sv <- svd(t(res_l$R[idx, , drop = FALSE]), nu = 1L, nv = 0L)
      coh[i] <- mean(fit$factor_loadings$loading_sq[idx, nm])
      pc1 <- sv$u[, 1L]
      # same orientation as the eigengene of all conditions
      ref <- me_all[in_l, paste0("ME", ids[i])]
      sgn <- suppressWarnings(stats::cor(pc1, ref))
      if (is.finite(sgn) && sgn < 0) pc1 <- -pc1
      load_l[idx] <- suppressWarnings(stats::cor(t(res_l$R[idx, , drop = FALSE]), pc1))[, 1L]
      # the factor's sign is arbitrary: orient its loadings to agree with kme
      if (sum(fl_l[idx] * load_l[idx], na.rm = TRUE) < 0) fl_l[idx] <- -fl_l[idx]
    }
    fit$factor_loadings$loading[, nm] <- fl_l
    fit$genes[[paste0("loading_", nm)]] <- fl_l
    cm[[paste0("coherence_", nm)]] <- coh
    mq <- .correlation_modularity(res_l$R, mod)
    cm[[paste0("modularity_", nm)]] <- mq$q[match(ids, mq$group)]
    modularity_l[nm] <- mq$Q
    fit$genes[[paste0("kme_", nm)]] <- load_l
    module_cor[[l]] <- if (length(ids) > 0L) {
      r <- stats::cor(me_all[in_l, , drop = FALSE])
      dimnames(r) <- list(paste0("M", ids), paste0("M", ids))
      r
    } else matrix(numeric(0), 0L, 0L)
  }

  indep <- NULL
  if (isTRUE(independent)) {
    indep <- vector("list", C)
    names(indep) <- layer_names
    for (l in seq_len(C)) {
      indep[[l]] <- .functional_modules_from_residuals(
        res_list[[l]], genes, levels = levels, positive = positive, chains = chains,
        sweeps = sweeps, burnin = burnin, thin = thin, cores = cores,
        min_module_size = min_module_size, min_robustness = min_robustness,
        null_check = null_check, keep_posterior = FALSE
      )
      lab_l <- indep[[l]]$genes$module
      found <- vapply(ids, function(id) {
        mem <- which(mod == id)
        hit <- lab_l[mem]
        hit <- hit[!is.na(hit)]
        if (length(hit) == 0L) return(0)
        tab <- table(hit)
        sizes <- vapply(names(tab), function(k) sum(lab_l == as.integer(k), na.rm = TRUE), numeric(1))
        max(as.numeric(tab) / (length(mem) + sizes - as.numeric(tab)))
      }, numeric(1))
      cm[[paste0("found_", layer_names[l])]] <- found
    }
  }

  # the share of the genes' variance that the modules' factors explain in
  # each condition (genes in no module count 0)
  cs <- data.frame(condition = layer_names, df = vapply(res_list, function(r) as.integer(r$df), integer(1)),
                   stringsAsFactors = FALSE)
  l2 <- vapply(layer_names, function(nm) {
    v <- fit$factor_loadings$loading_sq[, nm]
    c(all = sum(v, na.rm = TRUE) / N, inside = if (any(!is.na(v))) mean(v, na.rm = TRUE) else NA_real_)
  }, numeric(2))
  cs$modularity <- unname(modularity_l[layer_names])
  cs$variance_explained <- l2["all", ]
  cs$variance_explained_in_modules <- l2["inside", ]
  rownames(cs) <- NULL
  fit$condition_summary <- cs
  fit$condition_modules <- cm
  fit$module_cor <- module_cor
  fit$independent <- indep
  fit$layer_names <- layer_names
  fit$layer_samples <- layer_samples
  fit$layer_df <- vapply(res_list, function(r) as.integer(r$df), integer(1))
  # scaled residuals of each condition, in sample space: differential_modularity()
  # permutes condition labels over them
  fit$layer_residuals <- if (isTRUE(keep_residuals)) lapply(res_list, `[[`, "R") else NULL
  # design matrix of each condition (NULL without a design): the split-sample
  # test projects it out again within each half of the samples
  fit$layer_design <- if (isTRUE(keep_residuals)) design_mats else NULL
  # what differential_modularity(split = TRUE) needs to repeat the fit
  fit$settings <- list(levels = levels, sweeps = sweeps, burnin = burnin, thin = thin, cores = cores)
  class(fit) <- c("gensbm_layered_functional_modules", "gensbm_functional_modules")
  fit
}

#' @export
print.gensbm_layered_functional_modules <- function(x, n = 12L, ...) {
  cat(sprintf("Functional modules across %d conditions (%s)\n", length(x$layer_names),
              paste(sprintf("%s: %d df", x$layer_names, x$layer_df), collapse = ", ")))
  NextMethod()
  cm <- x$condition_modules
  cat(sprintf("  modularity of the shared modules: %s\n",
              paste(sprintf("%s %.3f", x$condition_summary$condition,
                            x$condition_summary$modularity), collapse = ", ")))
  if (nrow(cm) > 0L) {
    cat("  shared modules by condition (coherence: mean squared loading on the module's factor; ",
        "modularity: contribution to Q",
        if (!is.null(x$independent)) "; found: best overlap with that condition's own fit" else "",
        "):\n", sep = "")
    show <- utils::head(cm, max(1L, as.integer(n)))
    num <- vapply(show, is.double, logical(1))
    is_q <- grepl("^modularity_", names(show))
    show[num & !is_q] <- lapply(show[num & !is_q], round, 2)
    show[is_q] <- lapply(show[is_q], round, 3)
    print(show, row.names = FALSE)
    if (nrow(cm) > nrow(show)) cat(sprintf("  ... %d more modules\n", nrow(cm) - nrow(show)))
  }
  invisible(x)
}

#' Test whether modularity differs between two conditions
#'
#' For the shared modules of a [fit_layered_functional_modules()] fit, tests
#' whether the modularity of the squared-correlation graph, and each
#' module's contribution to it, differ between two conditions.
#'
#' @details
#' The statistics are the differences, second condition minus first, of the
#' modularity \eqn{Q} and of every module's contribution \eqn{q_r} (see
#' [fit_layered_functional_modules()]). The null distribution comes from
#' permuting the condition labels over the pooled residuals of the two
#' conditions, each condition having been residualized and scaled by itself.
#' The permuted groups keep the sizes of the conditions, so a difference in
#' sample size, which changes how much chance correlation dilutes the
#' modularity, is part of the null.
#'
#' P-values are two-sided, and the module p-values are adjusted over the
#' modules.
#'
#' The modules stay fixed over the permutations, although they were found on
#' the same samples with the condition labels known. That makes the test
#' mildly anti-conservative. In simulations with no difference between the
#' conditions (`tools/calibration/calib-differential-modularity.R`), up to
#' 8.5% of the global p-values and up to 8% of the module p-values were below
#' 0.05, varying between designs from 3% upwards. With modules that do not
#' depend on the tested samples, the rates were 4 to 6%. So treat p-values
#' near 0.05 as weak evidence.
#'
#' `split = TRUE` adds a test of the global difference in which the tested
#' samples have no part in choosing the modules. The samples of each condition are split in two at random. The
#' modules are fitted again on one half, with the settings of `fit`, and the
#' difference in modularity is tested on the other half; then the halves
#' swap. The two tests are combined by Stouffer's z (`z_split`,
#' `pvalue_split`). In the same simulations its rate was 5 to 5.5% with
#' conditions of equal size, with or without a covariate, and 7% with 70
#' and 30 samples, where a half of the smaller condition has 15. Its power
#' was a little lower than the fixed-module test's (0.23 against 0.31 for
#' one module of four lost). It costs two more fits. The modules of the two halves differ from each other and from
#' the reported ones, so the module table always comes from the
#' fixed-module test. Each half's z comes from its permutation p-value, so
#' it cannot exceed what `n_perm` resolves; use more permutations for a
#' sharper combined p-value. With a design, its columns are projected out
#' again within every half, so the halves share no fitted coefficients.
#'
#' A module's contribution is a share of the total weight, so the
#' contributions are not independent: when one module loses its coherence in
#' a condition, the contributions of the others shift a little too. For a
#' test of one module by itself, use [fit_cilp()].
#'
#' With counts, the conditions must have the same sequencing depth. A
#' shallower condition has more counting noise, so weaker correlations and
#' lower modularity with no change in biology, and permuting the condition
#' labels does not replay that. In simulated counts with the same
#' co-expression in both conditions and one of them at a quarter of the
#' depth, the global test rejected at 0.05 in 85% of datasets (37% at half
#' the depth, 7% at 0.8). Thin the deeper condition's counts first with
#' [match_depth()], or `aggregate_pseudobulk(match_depth = TRUE)` for cell
#' types: the rate was then 1%
#' (`tools/calibration/calib-count-layered.R`).
#'
#' @param fit A `"gensbm_layered_functional_modules"` fit, made with
#'   `keep_residuals = TRUE`.
#' @param layers Two condition names or indices to compare (default: the
#'   first two).
#' @param n_perm Number of permutations of the condition labels (default
#'   `1000L`).
#' @param seed Optional integer seed for the permutations.
#' @param padj_method Adjustment of the module p-values (default `"BH"`).
#' @param split If `TRUE`, also run the split-sample test of the global
#'   difference (see Details). Default `FALSE`.
#' @return An object of class `"gensbm_differential_modularity"`:
#' \describe{
#'   \item{`global`}{One row: the modularity in each condition, their
#'     difference `delta`, the permutation mean and standard deviation of
#'     the difference, `z` and `pvalue`; with `split = TRUE` also `z_split`
#'     and `pvalue_split`.}
#'   \item{`halves`}{With `split = TRUE`, one row per half: the number of
#'     modules found on the fitting half, and the difference, its permutation
#'     mean and standard deviation, `pvalue` and `z` on the tested half.}
#'   \item{`modules`}{The same per module, for its contribution to the
#'     modularity, with `padj`.}
#'   \item{`layers`, `n_perm`}{The compared conditions and the number of
#'     permutations.}
#' }
#' @seealso [fit_layered_functional_modules()]; [fit_cilp()] for tests of
#'   the correlation within and between modules.
#' @examples
#' set.seed(1)
#' M <- 80
#' cond <- rep(c("a", "b"), each = M / 2)
#' f <- matrix(rnorm(3 * M), 3, M)
#' # module 3 holds together in condition "a" only
#' strength <- rbind(rep(0.8, M), rep(0.8, M), ifelse(cond == "a", 0.8, 0))
#' b <- rep(1:3, each = 12)
#' expr <- strength[b, ] * f[b, ] + sqrt(1 - strength[b, ]^2) * matrix(rnorm(36 * M), 36, M)
#' dimnames(expr) <- list(paste0("g", 1:36), paste0("s", 1:M))
#' lfm <- fit_layered_functional_modules(expr, condition = cond, chains = 3, sweeps = 60,
#'                                       independent = FALSE)
#' differential_modularity(lfm, n_perm = 200, seed = 1)
#' @export
differential_modularity <- function(fit, layers = NULL, n_perm = 1000L, seed = NULL,
                                    padj_method = "BH", split = FALSE) {
  if (!inherits(fit, "gensbm_layered_functional_modules")) {
    stop("fit must come from fit_layered_functional_modules()", call. = FALSE)
  }
  if (is.null(fit$layer_residuals)) {
    stop("the fit holds no residuals; refit with keep_residuals = TRUE", call. = FALSE)
  }
  nm <- fit$layer_names
  if (is.null(layers)) layers <- nm[1:2]
  if (is.numeric(layers)) layers <- nm[layers]
  if (length(layers) != 2L || anyNA(layers) || !all(layers %in% nm) || layers[1L] == layers[2L]) {
    stop(sprintf("layers must name two different conditions among: %s", paste(nm, collapse = ", ")),
         call. = FALSE)
  }
  n_perm <- as.integer(n_perm)
  if (is.na(n_perm) || n_perm < 19L) stop("n_perm must be at least 19", call. = FALSE)

  Ra <- fit$layer_residuals[[layers[1L]]]
  Rb <- fit$layer_residuals[[layers[2L]]]
  P <- cbind(Ra, Rb)
  na <- ncol(Ra)
  M <- ncol(P)
  labels <- fit$genes$module
  ids <- fit$condition_modules$module

  stat <- function(in_a) {
    qa <- .correlation_modularity(P[, in_a, drop = FALSE], labels)
    qb <- .correlation_modularity(P[, -in_a, drop = FALSE], labels)
    c(qb$Q - qa$Q, qb$q[match(ids, qb$group)] - qa$q[match(ids, qa$group)])
  }
  qa <- .correlation_modularity(Ra, labels)
  qb <- .correlation_modularity(Rb, labels)
  obs <- stat(seq_len(na))

  if (!is.null(seed)) {
    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }
  halves <- NULL
  z_split <- p_split <- NA_real_
  if (isTRUE(split)) {
    # Split-sample test of the global difference: the modules are fitted on
    # one half of each condition's samples and the difference is tested on
    # the other half, both ways. The tested samples then had no part in
    # choosing the modules.
    st <- fit$settings
    if (is.null(st)) stop("the fit holds no settings; refit it with this version of gensbm", call. = FALSE)
    nb <- ncol(Rb)
    if (min(na, nb) < 8L) stop("split = TRUE needs at least 8 samples per condition", call. = FALSE)
    genes <- fit$genes$gene
    Xa <- fit$layer_design[[layers[1L]]]
    Xb <- fit$layer_design[[layers[2L]]]
    # Residuals of a half, with the design projected out within the half.
    # The stored residuals are R = (I - H) Y, and projecting the half's own
    # design rows out of R[, half] equals projecting them out of Y[, half],
    # so the two halves share no fitted coefficients.
    half_res <- function(R, X, cols) {
      .project_layer_nuisance(R[, cols, drop = FALSE],
                              design = if (is.null(X)) NULL else X[cols, , drop = FALSE],
                              col_data = NULL, transform = "zscore")
    }
    ha <- sample.int(na, na %/% 2L)
    hb <- sample.int(nb, nb %/% 2L)
    parts <- list(list(fa = ha, fb = hb, ta = setdiff(seq_len(na), ha), tb = setdiff(seq_len(nb), hb)),
                  list(fa = setdiff(seq_len(na), ha), fb = setdiff(seq_len(nb), hb), ta = ha, tb = hb))
    rows <- vector("list", 2L)
    for (k in 1:2) {
      pk <- parts[[k]]
      res_k <- list(half_res(Ra, Xa, pk$fa), half_res(Rb, Xb, pk$fb))
      pooled_k <- list(
        Z = cbind(res_k[[1L]]$Z, res_k[[2L]]$Z), R = cbind(res_k[[1L]]$R, res_k[[2L]]$R),
        E = cbind(res_k[[1L]]$E, res_k[[2L]]$E), df = res_k[[1L]]$df + res_k[[2L]]$df
      )
      fit_k <- .functional_modules_from_residuals(
        pooled_k, genes, levels = st$levels, positive = fit$positive, chains = fit$chains,
        sweeps = st$sweeps, burnin = st$burnin, thin = st$thin, cores = st$cores,
        min_module_size = fit$min_module_size, min_robustness = fit$min_robustness,
        null_check = FALSE, keep_posterior = FALSE,
        layers = rep(layers, c(ncol(res_k[[1L]]$Z), ncol(res_k[[2L]]$Z)))
      )
      lab_k <- fit_k$genes$module
      Pk <- cbind(half_res(Ra, Xa, pk$ta)$R, half_res(Rb, Xb, pk$tb)$R)
      n_ta <- length(pk$ta)
      stat_k <- function(in_a) {
        .correlation_modularity(Pk[, -in_a, drop = FALSE], lab_k)$Q -
          .correlation_modularity(Pk[, in_a, drop = FALSE], lab_k)$Q
      }
      obs_k <- stat_k(seq_len(n_ta))
      null_k <- vapply(seq_len(n_perm), function(i) stat_k(sample.int(ncol(Pk), n_ta)), numeric(1))
      mu_k <- mean(null_k)
      p_k <- (1 + sum(abs(null_k - mu_k) >= abs(obs_k - mu_k) - 1e-12)) / (n_perm + 1)
      rows[[k]] <- data.frame(
        half = k, modules = sum(!is.na(unique(lab_k))), delta = obs_k, null_mean = mu_k,
        null_sd = stats::sd(null_k), pvalue = p_k,
        z = sign(obs_k - mu_k) * -stats::qnorm(p_k / 2), stringsAsFactors = FALSE
      )
    }
    halves <- do.call(rbind, rows)
    z_split <- sum(halves$z) / sqrt(2)
    p_split <- 2 * stats::pnorm(-abs(z_split))
  }

  null <- vapply(seq_len(n_perm), function(i) stat(sample.int(M, na)), numeric(length(obs)))
  if (!is.matrix(null)) null <- matrix(null, nrow = length(obs))
  mu <- rowMeans(null)
  sdv <- apply(null, 1L, stats::sd)
  pval <- (1 + rowSums(abs(null - mu) >= abs(obs - mu) - 1e-12)) / (n_perm + 1)
  z <- ifelse(sdv > 0, (obs - mu) / sdv, NA_real_)

  tab <- function(i, first, second) {
    out <- data.frame(first, second, delta = obs[i], null_mean = mu[i], null_sd = sdv[i],
                      z = z[i], pvalue = pval[i], stringsAsFactors = FALSE)
    names(out)[1:2] <- paste0("modularity_", layers)
    out
  }
  global <- tab(1L, qa$Q, qb$Q)
  if (isTRUE(split)) {
    global$z_split <- z_split
    global$pvalue_split <- p_split
  }
  mods <- cbind(
    data.frame(module = ids, size = fit$condition_modules$size, stringsAsFactors = FALSE),
    tab(1L + seq_along(ids), qa$q[match(ids, qa$group)], qb$q[match(ids, qb$group)])
  )
  mods$padj <- stats::p.adjust(mods$pvalue, method = padj_method)
  mods <- mods[order(mods$pvalue, -abs(mods$delta)), , drop = FALSE]
  rownames(mods) <- rownames(global) <- NULL
  structure(list(global = global, modules = mods, halves = halves, layers = layers,
                 n_perm = n_perm, padj_method = padj_method),
            class = "gensbm_differential_modularity")
}

#' @export
print.gensbm_differential_modularity <- function(x, n = 15L, ...) {
  g <- x$global
  cat(sprintf("Differential modularity, %s against %s (%d permutations of the condition labels)\n",
              x$layers[2L], x$layers[1L], x$n_perm))
  cat(sprintf("  modularity: %s %.3f, %s %.3f; difference %+.3f (z = %.2f, p = %.3g)\n",
              x$layers[1L], g[[1L]], x$layers[2L], g[[2L]], g$delta, g$z, g$pvalue))
  if (!is.null(x$halves)) {
    cat(sprintf("  split-sample test of the difference: z = %.2f, p = %.3g (differences in the two halves: %s)\n",
                g$z_split, g$pvalue_split, paste(sprintf("%+.3f", x$halves$delta), collapse = ", ")))
  }
  m <- x$modules
  if (nrow(m) > 0L) {
    cat(sprintf("  modules: %d of %d differ at padj <= 0.05\n", sum(m$padj <= 0.05), nrow(m)))
    show <- utils::head(m, max(1L, as.integer(n)))
    num <- vapply(show, is.double, logical(1))
    show[num] <- lapply(show[num], signif, 3)
    print(show[, setdiff(names(show), c("null_mean", "null_sd"))], row.names = FALSE)
  }
  invisible(x)
}

#' @rdname as_data_frame
#' @method as_data_frame gensbm_functional_modules
#' @export
as_data_frame.gensbm_functional_modules <- function(x, what = c("genes", "edges", "modules"),
                                                    level = 0L, ...) {
  what <- match.arg(what)
  if (what == "edges") {
    stop("functional modules have no edges, because the model builds no network; ",
         "use what = \"genes\" or \"modules\"", call. = FALSE)
  }
  if (what == "genes") {
    df <- x$genes
    rownames(df) <- NULL
    return(df)
  }
  level <- as.integer(level)
  if (length(level) != 1L || is.na(level) || level < 0L || level >= length(x$levels)) {
    stop("level must be between 0 (modules) and ", length(x$levels) - 1L, call. = FALSE)
  }
  df <- x$levels[[level + 1L]]
  if (level == 0L && !is.null(x$condition_modules)) {
    cm <- x$condition_modules
    extra <- setdiff(names(cm), c("module", "size", "robustness"))
    df <- cbind(df, cm[match(df$group, cm$module), extra, drop = FALSE])
  }
  rownames(df) <- NULL
  df
}

#' Plot functional modules
#'
#' Plots a [fit_functional_modules()] or [fit_layered_functional_modules()]
#' fit. There are four views:
#' - `"correlation"`: the correlations between genes, with genes ordered by
#'   program and module. Modules show as blocks on the diagonal, and modules
#'   of one program as weaker blocks beside them, red or blue. White lines
#'   separate modules, black lines programs, and the coloured bars on the
#'   left and top mark the modules. A layered fit gets one panel per
#'   condition, with the same gene order.
#' - `"loadings"`: for one fit, each gene's loading on the driver of its
#'   module, by module. For a layered fit, each gene's loading in one condition
#'   against its loading in another, coloured by module. Genes near the
#'   diagonal follow their module equally in both conditions.
#' - `"eigengenes"`: the correlations between module eigengenes, with modules
#'   ordered by program. A layered fit gets one panel per condition.
#' - `"coherence"`: for a layered fit, the coherence of each module in each
#'   condition (the mean squared loading of its genes).
#'
#' Only reported modules are shown.
#'
#' @param x A `"gensbm_functional_modules"` or
#'   `"gensbm_layered_functional_modules"` object.
#' @param type Plot type: `"correlation"`, `"loadings"`, `"eigengenes"` or
#'   `"coherence"`. `NULL` (default) gives `"loadings"` for one fit and
#'   `"coherence"` for a layered fit.
#' @param layers For a layered fit, the conditions to show, by name or
#'   position. `"loadings"` needs two (default: the first two); the other
#'   views show all conditions by default.
#' @param title Optional plot title.
#' @param max_genes For `"correlation"`, the largest number of genes drawn
#'   (default `600L`). With more genes in reported modules, an evenly spaced
#'   subset of each module is drawn, so the gene x gene matrix stays small.
#' @param ... Further arguments passed to [plot_functional_modules()].
#' @param engine Plotting engine. `"auto"` (default) uses `ggplot2` when it is
#'   installed and base graphics otherwise; `"ggplot"` and `"base"` force one.
#'   Both draw the same figure.
#' @return A `ggplot2` object, or, with base graphics, the plotted data
#'   invisibly.
#' @export
#' @examples
#' data(tcga_brca_example)
#' brca <- tcga_brca_example
#' set.seed(1)
#' lfm <- fit_layered_functional_modules(
#'   brca$expr[1:60, ], condition = "sample_type", col_data = brca$col_data,
#'   chains = 2, sweeps = 60, independent = FALSE
#' )
#' head(as_data_frame(lfm, "modules"))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(lfm)
#'   plot(lfm, type = "correlation")
#' }
plot_functional_modules <- function(x, type = NULL, layers = NULL, title = NULL,
                                    max_genes = 600L,
                                    engine = c("auto", "ggplot", "base")) {
  if (!inherits(x, "gensbm_functional_modules")) {
    stop("x must be a fit from fit_functional_modules() or fit_layered_functional_modules()",
         call. = FALSE)
  }
  engine <- .plot_engine(engine, "plot_functional_modules")
  layered <- inherits(x, "gensbm_layered_functional_modules")
  if (is.null(type)) type <- if (layered) "coherence" else "loadings"
  type <- match.arg(type, c("correlation", "loadings", "eigengenes", "coherence"))
  if (type == "coherence" && !layered) {
    stop("type = \"coherence\" needs a fit_layered_functional_modules() fit", call. = FALSE)
  }
  g <- x$genes[!is.na(x$genes$module), , drop = FALSE]
  if (nrow(g) == 0L) stop("the fit has no reported modules to plot", call. = FALSE)

  # modules ordered by program, then by id
  mods <- sort(unique(g$module))
  prog <- if ("level2" %in% names(g)) g$level2[match(mods, g$module)] else rep(NA_integer_, length(mods))
  mod_levels <- paste0("M", mods[order(prog, mods, na.last = TRUE)])

  pick_layers <- function() {
    ln <- x$layer_names
    if (is.null(layers)) return(ln)
    sel <- if (is.numeric(layers)) ln[layers] else as.character(layers)
    if (anyNA(sel) || !all(sel %in% ln)) {
      stop("layers must be conditions of the fit: ", paste(ln, collapse = ", "), call. = FALSE)
    }
    sel
  }
  base_theme <- if (engine == "ggplot") {
    ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(plot.title.position = "plot",
                     plot.subtitle = ggplot2::element_text(size = 9.5))
  }
  mod_pal <- stats::setNames(grDevices::hcl.colors(max(length(mod_levels), 2L), "Dark 3")[seq_along(mod_levels)],
                             mod_levels)

  if (type == "correlation") {
    res <- if (layered) x$layer_residuals[pick_layers()] else list(all = x$residuals)
    if (length(res) == 0L || any(vapply(res, is.null, logical(1)))) {
      stop("the fit holds no residuals; refit with keep_residuals = TRUE", call. = FALSE)
    }
    # genes by program, module, then loading, so the strongest genes of a
    # module sit together
    g$prog <- if ("level2" %in% names(g)) g$level2 else NA_integer_
    load_cols <- grep("^loading", names(g), value = TRUE)
    g$strength <- rowMeans(abs(as.matrix(g[, load_cols, drop = FALSE])), na.rm = TRUE)
    g$mod <- factor(paste0("M", g$module), levels = mod_levels)
    g <- g[order(g$mod, -g$strength), , drop = FALSE]
    max_genes <- max(2L * length(mod_levels), as.integer(max_genes))
    if (nrow(g) > max_genes) {
      frac <- max_genes / nrow(g)
      keep <- unlist(lapply(split(seq_len(nrow(g)), g$mod), function(ix) {
        ix[unique(round(seq(1, length(ix), length.out = max(2L, floor(length(ix) * frac)))))]
      }), use.names = FALSE)
      g <- g[sort(keep), , drop = FALSE]
    }
    n <- nrow(g)
    cors <- lapply(res, function(R) stats::cor(t(R[match(g$gene, rownames(R)), , drop = FALSE])))
    runs <- rle(as.character(g$mod))
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L
    mids <- (starts + ends) / 2
    prog_runs <- rle(ifelse(is.na(g$prog), paste0("alone", as.character(g$mod)), as.character(g$prog)))
    prog_cuts <- utils::head(cumsum(prog_runs$lengths), -1L) + 0.5
    mod_cuts <- setdiff(utils::head(ends, -1L) + 0.5, prog_cuts)
    # module bars just outside the panel: left of it and above it
    gap <- 0.018 * n
    bars <- data.frame(module = factor(runs$values, levels = mod_levels),
                       lo = starts - 0.5, hi = ends + 0.5)
    bars$ylo <- n + 1 - bars$hi
    bars$yhi <- n + 1 - bars$lo
    ttl <- if (is.null(title)) "Residual correlations, ordered by program and module" else title
    sub_txt <- sprintf("%d genes in %d modules; white lines separate modules, black lines programs",
                       n, length(runs$values))
    if (engine == "base") {
      cols <- .diverging_cols(201L, deep = TRUE)
      np <- length(cors)
      op <- .base_panels_begin(1L, np, ttl, sub_txt)
      on.exit(graphics::par(op), add = TRUE)
      # equal panels, with a narrow last column for the colour bar
      graphics::layout(matrix(seq_len(np + 1L), nrow = 1L), widths = c(rep(1, np), 0.2))
      for (k in seq_len(np)) {
        graphics::par(mar = c(1, 3.4, if (layered) 4.6 else 3.4, 1), las = 1, xpd = FALSE)
        graphics::plot.new()
        graphics::plot.window(c(0.5, n + 0.5), c(0.5, n + 0.5), asp = 1, xaxs = "i", yaxs = "i")
        img <- matrix(.value_cols(as.vector(cors[[k]]), cols, c(-1, 1)), n, n)
        graphics::rasterImage(grDevices::as.raster(img), 0.5, 0.5, n + 0.5, n + 0.5,
                              interpolate = FALSE)
        edge <- c(0.5, n + 0.5)
        cut_lines <- function(cuts, col, lwd) {
          if (length(cuts) == 0L) return(invisible(NULL))
          graphics::segments(cuts, edge[1L], cuts, edge[2L], col = col, lwd = lwd, lend = 1L)
          graphics::segments(edge[1L], n + 1 - cuts, edge[2L], n + 1 - cuts, col = col, lwd = lwd,
                             lend = 1L)
        }
        cut_lines(mod_cuts, "#FFFFFF", 0.7)
        cut_lines(prog_cuts, "#0F172A", 1.2)
        graphics::rect(0.5, 0.5, n + 0.5, n + 0.5, border = "#0F172A", lwd = 1)
        graphics::par(xpd = NA)
        graphics::segments(0.5 - gap, bars$ylo, 0.5 - gap, bars$yhi, col = mod_pal[runs$values],
                           lwd = 4, lend = 1L)
        graphics::segments(bars$lo, n + 0.5 + gap, bars$hi, n + 0.5 + gap, col = mod_pal[runs$values],
                           lwd = 4, lend = 1L)
        graphics::text(0.5 - 2.4 * gap, n + 1 - mids, runs$values, adj = c(1, 0.5), cex = 0.68)
        graphics::text(mids, n + 0.5 + 2.4 * gap, runs$values, adj = c(0, 0.5), srt = 45, cex = 0.68)
        if (layered) graphics::mtext(names(cors)[k], side = 3L, line = 2.6, font = 2L, cex = 0.9)
      }
      graphics::par(mar = c(1, 0, if (layered) 4.6 else 3.4, 0), xpd = NA)
      graphics::plot.new()
      graphics::plot.window(c(0, 1), c(0, 1))
      graphics::text(0, 0.8, "Correlation", adj = c(0, 0), cex = 0.9)
      graphics::rasterImage(grDevices::as.raster(matrix(rev(cols), ncol = 1L)), 0, 0.25, 0.3, 0.77)
      graphics::rect(0, 0.25, 0.3, 0.77, border = "#94A3B8", lwd = 0.6)
      at <- c(-1, -0.5, 0, 0.5, 1)
      graphics::text(0.36, 0.25 + (at + 1) / 2 * 0.52, format(at), adj = c(0, 0.5), cex = 0.8,
                     col = "#334155")
      .base_panels_title(ttl, sub_txt)
      return(invisible(cors))
    }
    df <- do.call(rbind, lapply(names(cors), function(nm) {
      data.frame(condition = nm, i = rep(seq_len(n), times = n), j = n + 1L - rep(seq_len(n), each = n),
                 cor = as.vector(cors[[nm]]), stringsAsFactors = FALSE)
    }))
    df$condition <- factor(df$condition, levels = names(cors))
    i <- j <- cor <- lo <- hi <- ylo <- yhi <- module <- NULL
    p <- ggplot2::ggplot(df) +
      ggplot2::geom_raster(ggplot2::aes(x = i, y = j, fill = cor)) +
      ggplot2::geom_vline(xintercept = mod_cuts, colour = "#FFFFFF", linewidth = 0.35) +
      ggplot2::geom_hline(yintercept = n + 1 - mod_cuts, colour = "#FFFFFF", linewidth = 0.35) +
      ggplot2::geom_vline(xintercept = prog_cuts, colour = "#0F172A", linewidth = 0.55) +
      ggplot2::geom_hline(yintercept = n + 1 - prog_cuts, colour = "#0F172A", linewidth = 0.55) +
      ggplot2::geom_segment(data = bars, linewidth = 2.2, lineend = "butt",
                            ggplot2::aes(x = 0.5 - gap, xend = 0.5 - gap, y = ylo, yend = yhi,
                                         colour = module)) +
      ggplot2::geom_segment(data = bars, linewidth = 2.2, lineend = "butt",
                            ggplot2::aes(x = lo, xend = hi, y = n + 0.5 + gap, yend = n + 0.5 + gap,
                                         colour = module)) +
      ggplot2::scale_fill_gradientn(
        colours = .diverging_cols(201L, deep = TRUE), limits = c(-1, 1),
        name = "Correlation",
        guide = ggplot2::guide_colourbar(barheight = 9, barwidth = 0.7, ticks = FALSE)
      ) +
      ggplot2::scale_colour_manual(values = mod_pal, guide = "none") +
      ggplot2::scale_x_continuous(breaks = mids, labels = runs$values, expand = c(0, 0),
                                  position = "top") +
      ggplot2::scale_y_continuous(breaks = n + 1 - mids, labels = runs$values, expand = c(0, 0)) +
      ggplot2::coord_equal(xlim = c(0.5, n + 0.5), ylim = c(0.5, n + 0.5), clip = "off") +
      ggplot2::labs(title = ttl, subtitle = sub_txt, x = NULL, y = NULL) +
      base_theme +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(colour = "#0F172A", fill = NA, linewidth = 0.5),
        axis.ticks = ggplot2::element_blank(),
        axis.text.x.top = ggplot2::element_text(angle = 45, hjust = 0, vjust = 0, size = 8,
                                                margin = ggplot2::margin(b = 9)),
        axis.text.y = ggplot2::element_text(size = 8, margin = ggplot2::margin(r = 15)),
        strip.text = ggplot2::element_text(face = "bold", size = 10.5),
        strip.placement = "outside",
        panel.spacing = ggplot2::unit(1.6, "lines")
      )
    if (layered) p <- p + ggplot2::facet_wrap(~condition)
    return(p)
  }

  if (type == "loadings" && !layered) {
    df <- data.frame(
      module = factor(paste0("M", g$module), levels = mod_levels),
      loading = g$loading,
      robust = factor(ifelse(g$module_robust, "robust", "not robust"),
                      levels = c("robust", "not robust"))
    )
    rob_pal <- c(robust = "#2e7d6f", `not robust` = "#94A3B8")
    ttl <- if (is.null(title)) "Gene loadings by module" else title
    if (engine == "base") {
      k <- nlevels(df$module)
      op <- .base_par(mar = c(4.4, 4, 3.2, 1), right = 7.5)
      on.exit(graphics::par(op), add = TRUE)
      .base_window(c(0.4, k + 0.6), grDevices::extendrange(c(0, df$loading), f = 0.06),
                   ylab = "Loading on the module's driver", grid = "y", xaxt = FALSE)
      graphics::axis(1L, at = seq_len(k), labels = levels(df$module), tick = FALSE, las = 2L,
                     line = -0.4)
      graphics::abline(h = 0, col = "#94A3B8")
      graphics::points(jitter(as.integer(df$module), amount = 0.18), df$loading, pch = 16L,
                       cex = 0.95, col = grDevices::adjustcolor(rob_pal[as.character(df$robust)], 0.8))
      .base_titles(ttl)
      lg <- .present_levels(df$robust, rob_pal)
      .base_legend(lg$labels, lg$cols, "Module", pch = 16L)
      return(invisible(df))
    }
    module <- loading <- robust <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = module, y = loading, colour = robust)) +
      ggplot2::geom_hline(yintercept = 0, colour = "#94A3B8", linewidth = 0.4) +
      ggplot2::geom_jitter(width = 0.18, height = 0, size = 1.5, alpha = 0.8) +
      ggplot2::scale_colour_manual(values = rob_pal, drop = TRUE, name = "Module") +
      ggplot2::labs(title = ttl,
                    x = NULL, y = "Loading on the module's driver") +
      base_theme
    return(p)
  }

  if (type == "loadings") {
    sel <- pick_layers()
    if (is.null(layers)) sel <- sel[seq_len(min(2L, length(sel)))]
    if (length(sel) != 2L) stop("type = \"loadings\" compares two conditions; give two in layers", call. = FALSE)
    df <- data.frame(
      a = g[[paste0("loading_", sel[1L])]],
      b = g[[paste0("loading_", sel[2L])]],
      module = factor(paste0("M", g$module), levels = mod_levels)
    )
    lim <- range(c(0, 1, df$a, df$b), na.rm = TRUE)
    ttl <- if (is.null(title)) "Gene loadings in two conditions" else title
    if (engine == "base") {
      lv <- intersect(mod_levels, as.character(df$module))
      .base_scatter(df$a, df$b, col = grDevices::adjustcolor(mod_pal[as.character(df$module)], 0.85),
                    cex = 1, diagonal = TRUE, xlab = sel[1L], ylab = sel[2L], title = ttl,
                    subtitle = "Loading on the module's driver", xlim = lim, ylim = lim, asp = 1,
                    legends = list(list(title = "Module", labels = lv, cols = unname(mod_pal[lv]),
                                        pch = 16L)))
      return(invisible(df))
    }
    a <- b <- module <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = a, y = b, colour = module)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#94A3B8") +
      ggplot2::geom_point(size = 1.6, alpha = 0.85) +
      ggplot2::coord_equal(xlim = lim, ylim = lim) +
      ggplot2::scale_colour_manual(values = mod_pal, drop = TRUE) +
      ggplot2::labs(title = ttl, subtitle = "Loading on the module's driver",
                    x = sel[1L], y = sel[2L], colour = "Module") +
      base_theme
    return(p)
  }

  if (type == "eigengenes") {
    if (layered) {
      mats <- x$module_cor[pick_layers()]
    } else {
      mats <- list(all = stats::cor(x$eigengenes$eigengenes))
    }
    ttl <- if (is.null(title)) "Correlations between module eigengenes" else title
    mats <- lapply(mats, function(C) {
      ids <- sub("^ME", "M", colnames(C))
      if (!all(grepl("^M", ids))) ids <- paste0("M", ids)
      dimnames(C) <- list(ids, ids)
      keep <- intersect(mod_levels, ids)
      C[keep, keep, drop = FALSE]
    })
    if (engine == "base") {
      op <- .base_panels_begin(1L, length(mats), ttl, "Modules ordered by program")
      on.exit(graphics::par(op), add = TRUE)
      for (nm in names(mats)) {
        .base_heatmap(mats[[nm]], .diverging_cols(), c(-1, 1), legend_title = "Correlation",
                      title = if (layered) nm else NULL)
      }
      .base_panels_title(ttl, "Modules ordered by program")
      return(invisible(mats))
    }
    df <- do.call(rbind, lapply(names(mats), function(nm) {
      C <- mats[[nm]]
      ids <- colnames(C)
      data.frame(condition = nm, module_a = rep(ids, times = length(ids)),
                 module_b = rep(ids, each = length(ids)), cor = as.vector(C),
                 stringsAsFactors = FALSE)
    }))
    df <- df[df$module_a %in% mod_levels & df$module_b %in% mod_levels, , drop = FALSE]
    df$module_a <- factor(df$module_a, levels = mod_levels)
    df$module_b <- factor(df$module_b, levels = rev(mod_levels))
    df$condition <- factor(df$condition, levels = names(mats))
    module_a <- module_b <- cor <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(x = module_a, y = module_b, fill = cor)) +
      ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.5) +
      .gg_fill_diverging(limits = c(-1, 1), name = "Correlation") +
      ggplot2::coord_equal() +
      ggplot2::labs(title = ttl,
                    subtitle = "Modules ordered by program", x = NULL, y = NULL) +
      base_theme +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    if (layered) p <- p + ggplot2::facet_wrap(~condition)
    return(p)
  }

  # coherence
  sel <- pick_layers()
  cm <- x$condition_modules
  df <- do.call(rbind, lapply(sel, function(nm) {
    data.frame(module = paste0("M", cm$module), condition = nm,
               coherence = cm[[paste0("coherence_", nm)]], stringsAsFactors = FALSE)
  }))
  df$module <- factor(df$module, levels = rev(mod_levels))
  df$condition <- factor(df$condition, levels = sel)
  cond_pal <- stats::setNames(grDevices::hcl.colors(max(length(sel), 2L), "Dark 2")[seq_along(sel)], sel)
  ttl <- if (is.null(title)) "Module coherence by condition" else title
  if (engine == "base") {
    lv <- intersect(rev(levels(df$module)), as.character(df$module))
    y <- length(lv) + 1L - match(as.character(df$module), lv)
    op <- .base_par(mar = c(4, .base_left_margin(lv), 3.6, 1), right = 7.5)
    on.exit(graphics::par(op), add = TRUE)
    .base_window(grDevices::extendrange(df$coherence[is.finite(df$coherence)], f = 0.08),
                 c(0.4, length(lv) + 0.6), xlab = "Coherence", grid = "x", yaxt = FALSE)
    graphics::axis(2L, at = rev(seq_along(lv)), labels = lv, tick = FALSE, line = -0.4)
    rng <- tapply(df$coherence, y, function(v) base::range(v, na.rm = TRUE))
    for (yy in names(rng)) {
      graphics::segments(rng[[yy]][1L], as.numeric(yy), rng[[yy]][2L], as.numeric(yy),
                         col = "#CBD5E1", lwd = 2.4)
    }
    graphics::points(df$coherence, y, pch = 16L, cex = 1.6, col = cond_pal[as.character(df$condition)])
    .base_titles(ttl, "Mean squared loading of the module's genes")
    .base_legend(sel, unname(cond_pal[sel]), "Condition", pch = 16L)
    return(invisible(df))
  }
  module <- condition <- coherence <- NULL
  ggplot2::ggplot(df, ggplot2::aes(x = coherence, y = module)) +
    ggplot2::geom_line(ggplot2::aes(group = module), colour = "#CBD5E1", linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(colour = condition), size = 2.6) +
    ggplot2::scale_colour_manual(values = cond_pal, drop = TRUE, name = "Condition") +
    ggplot2::labs(title = ttl,
                  subtitle = "Mean squared loading of the module's genes",
                  x = "Coherence", y = NULL) +
    base_theme
}

#' @rdname plot_functional_modules
#' @method plot gensbm_functional_modules
#' @export
plot.gensbm_functional_modules <- function(x, ...) {
  plot_functional_modules(x, ...)
}
