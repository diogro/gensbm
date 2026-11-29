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
  .functional_modules_from_residuals(
    res, genes, levels = levels, positive = positive, chains = chains, sweeps = sweeps,
    burnin = burnin, thin = thin, cores = cores, min_module_size = min_module_size,
    min_robustness = min_robustness, null_check = null_check, keep_posterior = keep_posterior
  )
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
                                          burnin = 50L, thin = 50L, chains = 2L, cores = cores,
                                          layers = layers)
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

# Modularity of a partition on the weighted graph whose edge weights are the
# squared correlations between genes, and each group's contribution to it:
#   q_r = e_rr / 2E - (e_r / 2E)^2,   Q = sum_r q_r
# (e_rr: twice the weight inside group r; e_r: total weight on its genes; 2E:
# total). This is the per-group assortativity of Zhang and Peixoto (2020) up
# to the factor B. No gene x gene matrix is formed: with unit rows U
# (N x df), sum_{i in r, j in s} r_ij^2 = tr(G_r G_s), G_r = U_r' U_r.
# `labels`: one label per gene, NA for genes in no group (each alone).
.correlation_modularity <- function(Z, labels) {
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
#' On that shared set of modules, each condition gets its own description:
#' the share of a module's variance explained by its first component
#' (`coherence_<condition>`), each gene's correlation with the module
#' eigengene computed in that condition (`loading_<condition>`), and the
#' correlations between module eigengenes (`module_cor`). A module that
#' exists in one condition only shows as a high coherence there and a low one
#' elsewhere.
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
#' of the genes in no module. The expected weight \eqn{(e_r / 2E)^2} takes
#' out the correlation that unrelated genes show by chance, so modularity
#' has no noise floor of the kind coherence has.
#'
#' `variance_explained` is the share of the genes' variance that
#' the module eigengenes of that condition explain. Coherence and variance
#' explained are not zero for unrelated genes: the first component of `p`
#' unrelated genes takes somewhat more than `1 / p` of their variance, and
#' more with fewer samples. Compare conditions of similar size, or test the
#' difference with [fit_cilp()].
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
#' @inheritParams fit_functional_modules
#' @return An object of class `c("gensbm_layered_functional_modules",
#'   "gensbm_functional_modules")`: the elements of a
#'   [fit_functional_modules()] fit for the shared modules, plus
#' \describe{
#'   \item{`genes`}{with a `loading_<condition>` column per condition.}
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
                                           null_check = NULL, keep_posterior = TRUE) {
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
  design_list <- if (is.list(design) && !inherits(design, "formula") && length(design) == C) {
    design
  } else {
    replicate(C, design, simplify = FALSE)
  }

  res_list <- vector("list", C)
  names(res_list) <- layer_names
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
    for (i in seq_along(ids)) {
      idx <- which(mod == ids[i])
      sv <- svd(t(res_l$R[idx, , drop = FALSE]), nu = 1L, nv = 0L)
      coh[i] <- sv$d[1L]^2 / sum(sv$d^2)
      pc1 <- sv$u[, 1L]
      # same orientation as the eigengene of all conditions
      ref <- me_all[in_l, paste0("ME", ids[i])]
      sgn <- suppressWarnings(stats::cor(pc1, ref))
      if (is.finite(sgn) && sgn < 0) pc1 <- -pc1
      load_l[idx] <- suppressWarnings(stats::cor(t(res_l$R[idx, , drop = FALSE]), pc1))[, 1L]
    }
    cm[[paste0("coherence_", nm)]] <- coh
    mq <- .correlation_modularity(res_l$Z, mod)
    cm[[paste0("modularity_", nm)]] <- mq$q[match(ids, mq$group)]
    modularity_l[nm] <- mq$Q
    fit$genes[[paste0("loading_", nm)]] <- load_l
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

  # how modular each condition is: the share of the genes' variance that the
  # module eigengenes of that condition explain (genes in no module count 0)
  cs <- data.frame(condition = layer_names, df = vapply(res_list, function(r) as.integer(r$df), integer(1)),
                   stringsAsFactors = FALSE)
  l2 <- vapply(layer_names, function(nm) {
    v <- fit$genes[[paste0("loading_", nm)]]^2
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
    cat("  shared modules by condition (coherence: share of variance on the first component; ",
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
