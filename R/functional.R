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
#' - Posterior chains of this model rarely move between modes, so
#'   robustness is measured between independent chains: a module is robust
#'   when every other chain's consensus partition holds a group with
#'   Jaccard overlap of at least `min_robustness` on average. Report robust
#'   modules, not one partition.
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
#' @return An object of class `gensbm_functional_modules`:
#' \describe{
#'   \item{`genes`}{A data frame, one row per gene: `gene`, `module`
#'     (level 1; `NA` when the gene shares no driver or its module is
#'     smaller than `min_module_size`), `module_robust`, one column per
#'     higher level (`level2`, ...; `NA` when the gene's module stands
#'     alone at that level), and `loading`, the correlation of the gene
#'     with its module eigengene.}
#'   \item{`levels`}{A list of data frames, one per level: `group`, `size`
#'     (genes), `children` (groups of the level below), `robustness` and
#'     `robust`. Above level 1 only groups with at least two children are
#'     listed.}
#'   \item{`summary`}{One row per level: groups, robust groups, and the
#'     share of genes in robust groups (`NA` with fewer than five groups).}
#'   \item{`modules`}{Named integer vector of level-1 labels for every gene
#'     (singletons included), usable as `blocks` elsewhere.}
#'   \item{`eigengenes`}{[module_eigengenes()] of the reported modules.}
#'   \item{`shared`}{Share of genes that share a driver, averaged over the
#'     kept sweeps; `noise_shared` is the same on matched noise.}
#'   \item{`reference_chain`, `chain_agreement`}{The chain whose consensus
#'     is reported (the one agreeing most with the others) and the mean
#'     pairwise overlap of level-1 consensus partitions.}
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
                                   null_check = NULL, keep_posterior = TRUE) {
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
  Z <- res$Z
  rownames(Z) <- genes
  df <- res$df
  if (df < 3L) stop("fit_functional_modules needs at least 3 residual degrees of freedom", call. = FALSE)

  post <- rgraphtool::sample_block_factor(Z, levels = levels, positive = positive,
                                          sweeps = sweeps, burnin = burnin, thin = thin,
                                          chains = chains, cores = cores)
  tr <- do.call(rbind, lapply(post$chains, function(ch) {
    ch$trace[ch$trace[, "sweep"] > burnin, , drop = FALSE]
  }))
  shared <- mean(tr[, "genes_grouped"]) / N

  # consensus labels per chain and level; the reference chain is the one
  # agreeing most with the others at level 1
  cons <- lapply(seq_len(chains), function(k) {
    lapply(seq_len(levels), function(h) {
      as.integer(rgraphtool::block_factor_labels(post, level = h, chain = k, sample = "consensus"))
    })
  })
  ov <- matrix(1, chains, chains)
  for (i in seq_len(chains - 1L)) for (j in (i + 1L):chains) {
    ov[i, j] <- ov[j, i] <- rgraphtool::partition_overlap(cons[[i]][[1L]], cons[[j]][[1L]])
  }
  agree <- (rowSums(ov) - 1) / (chains - 1L)
  ref <- which.max(agree)
  labs <- .nest_labels(cons[[ref]])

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
    # robustness against the other chains' consensus at this level
    rob <- if (length(ids)) {
      .jaccard_robustness(groups[keep], lapply(cons[-ref], `[[`, h))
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
                          min_size = min_module_size)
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
  gene_tab$loading <- loading

  if (is.null(null_check)) null_check <- N > 10 * df
  noise_shared <- NA_real_
  if (isTRUE(null_check)) {
    Z0 <- matrix(stats::rnorm(N * df), N, df)
    np <- rgraphtool::sample_block_factor(Z0, levels = levels, positive = positive, sweeps = 100L,
                                          burnin = 50L, thin = 50L, chains = 2L, cores = cores)
    ntr <- do.call(rbind, lapply(np$chains, function(ch) ch$trace[ch$trace[, "sweep"] > 50L, , drop = FALSE]))
    noise_shared <- mean(ntr[, "genes_grouped"]) / N
  }

  structure(list(
    genes = gene_tab, levels = level_tabs, summary = do.call(rbind, summ),
    modules = stats::setNames(labs[[1L]], genes), eigengenes = me,
    shared = shared, noise_shared = noise_shared,
    reference_chain = ref, chain_agreement = mean(ov[upper.tri(ov)]),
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
  if (x$summary$groups[1L] == 0L) {
    cat("  -> no shared structure: genes do not co-vary beyond noise\n")
  } else if (is.finite(x$noise_shared) && x$shared <= 2 * x$noise_shared) {
    cat("  -> matched noise groups as many genes: do not interpret these modules\n")
  } else {
    cat("  -> report the robust modules; chain agreement does not prove modules are discrete\n")
  }
  invisible(x)
}
