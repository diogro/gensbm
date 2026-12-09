# Scores for count transforms (RNA-seq counts -> data for network and
# module estimation). Counts y_gj ~ Poisson(s_j exp(eta_gj)); Poisson noise
# attenuates the correlations of low-count genes, so the risk is that
# expression level or sequencing depth leaks into edges, degree and modules.
# Each scorer returns a named numeric vector (NA where a truth is missing),
# so rows can be rbind-ed:
#   cor_metrics()      estimated vs true latent correlations
#   fit_transformed()  one package fit (network or functional modules)
#   network_metrics()  a fit vs the truth, with leakage diagnostics
#   fit_agreement()    two fits of the same genes (e.g. full vs thinned depth)
#   cor_agreement()    two correlation estimates of the same genes
# Needs lib-networks.R (partition_nmi, edge_recovery) sourced first.

# --- helpers -----------------------------------------------------------------

# Bottom / top half of log mean (ties at the median go to the bottom).
.halves <- function(lm) list(lo = lm <= stats::median(lm), hi = lm > stats::median(lm))

# Quantile bins of log mean (1 = lowest).
.mean_bins <- function(lm, n_bins = 4L) {
  br <- unique(stats::quantile(lm, seq(0, 1, length.out = n_bins + 1L)))
  as.integer(cut(lm, br, include.lowest = TRUE))
}

# NMI with unassigned genes (NA) as one class of their own. partition_nmi()
# is NA when a partition is constant; here a constant partition against a
# varying one scores 0 (it carries no information), and two constant ones 1.
.nmi <- function(x, y) {
  if (is.null(x) || is.null(y)) return(NA_real_)
  x <- ifelse(is.na(x), "none", as.character(x)); y <- ifelse(is.na(y), "none", as.character(y))
  if (length(x) < 2L) return(NA_real_)
  cx <- length(unique(x)) == 1L; cy <- length(unique(y)) == 1L
  if (cx && cy) return(1)
  if (cx || cy) return(0)
  partition_nmi(x, y)
}

.spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) return(NA_real_)
  stats::cor(x[ok], y[ok], method = "spearman")
}

# Through-origin slope of y on x.
.slope0 <- function(y, x) if (length(x) && sum(x^2) > 0) sum(x * y) / sum(x^2) else NA_real_
.rmse <- function(a, b) if (length(a)) sqrt(mean((a - b)^2)) else NA_real_

.key <- function(a, b) paste(pmin(a, b), pmax(a, b))

# Per-gene log mean in the fit's gene order: by name when named, else as given.
.align_mean <- function(log_mean, genes) {
  if (is.null(log_mean)) return(NULL)
  if (!is.null(names(log_mean)) && all(genes %in% names(log_mean))) return(unname(log_mean[genes]))
  if (length(log_mean) != length(genes)) stop("log_mean must be named or have one value per gene")
  unname(log_mean)
}

# Edges of a fit as gene indices (1..N in net$genes). net$edges is not in
# graph order (AGENTS.md rule 3), which does not matter here: only the
# endpoint pairs are used. Names are preferred, since they survive reordering.
.edge_index <- function(net) {
  ed <- net$edges
  if (is.null(ed)) return(NULL)
  if (!nrow(ed)) return(matrix(integer(0), 0L, 2L))
  if (!is.null(ed$from_gene)) return(cbind(match(ed$from_gene, net$genes), match(ed$to_gene, net$genes)))
  if (is.character(ed$from)) return(cbind(match(ed$from, net$genes), match(ed$to, net$genes)))
  cbind(as.integer(ed$from), as.integer(ed$to))
}

# Truth edges as indices into `genes` (lib-networks.R stores row indices).
.truth_edge_index <- function(te, genes) {
  if (is.null(te)) return(NULL)
  if (is.character(te$from)) return(cbind(match(te$from, genes), match(te$to, genes)))
  cbind(as.integer(te$from), as.integer(te$to))
}

# Largest squared correlation between log(depth) and the first PC of the
# centred rows of each block with >= 5 genes (modules that track library size).
.eigengene_depth_r2 <- function(expr, blocks, depth) {
  ld <- log(depth)
  ids <- table(blocks[!is.na(blocks)])
  ids <- names(ids)[ids >= 5L]
  if (!length(ids)) return(NA_real_)
  max(vapply(ids, function(b) {
    X <- expr[which(as.character(blocks) == b), , drop = FALSE]
    X <- X - rowMeans(X)
    v <- svd(X, nu = 0L, nv = 1L)$v[, 1L]
    stats::cor(v, ld)^2
  }, numeric(1)))
}

# --- correlation level -------------------------------------------------------

# C_est, C_true: N x N latent correlations, genes in the same order as
# log_mean. Rows of C_est that are mostly NA are failed genes, dropped.
# slope_b1..b<n_bins>: attenuation by the expression bin of the pair's
# lower-expressed gene (the one that limits the pair).
cor_metrics <- function(C_est, C_true, log_mean, n_bins = 4L) {
  N <- nrow(C_est)
  bad <- rowSums(is.na(C_est)) > (N - 1) / 2
  keep <- which(!bad)
  E <- C_est[keep, keep, drop = FALSE]; Tr <- C_true[keep, keep, drop = FALSE]
  lm <- log_mean[keep]
  ut <- which(upper.tri(E), arr.ind = TRUE)
  e <- E[ut]; t <- Tr[ut]
  ok <- is.finite(e) & is.finite(t)
  ut <- ut[ok, , drop = FALSE]; e <- e[ok]; t <- t[ok]
  h <- .halves(lm)
  lo <- h$lo[ut[, 1L]] & h$lo[ut[, 2L]]
  hi <- h$hi[ut[, 1L]] & h$hi[ut[, 2L]]
  nul <- abs(t) < 0.02
  bins <- .mean_bins(lm, n_bins)
  pb <- pmin(bins[ut[, 1L]], bins[ut[, 2L]])
  sb <- vapply(seq_len(n_bins), function(k) .slope0(e[pb == k], t[pb == k]), numeric(1))
  names(sb) <- paste0("slope_b", seq_len(n_bins))
  # per-gene mean |cor| over the other kept genes
  diag(E) <- NA; diag(Tr) <- NA
  str_est <- rowMeans(abs(E), na.rm = TRUE); str_true <- rowMeans(abs(Tr), na.rm = TRUE)
  c(frac_na = mean(bad), rmse = .rmse(e, t), slope = .slope0(e, t),
    slope_lo = .slope0(e[lo], t[lo]), slope_hi = .slope0(e[hi], t[hi]), sb,
    rmse_null = if (any(nul)) .rmse(e[nul], t[nul]) else NA_real_,
    strength_vs_mean = .spearman(str_est, lm), strength_vs_mean_true = .spearman(str_true, lm))
}

# --- fits --------------------------------------------------------------------

# One fit on a transformed genes x samples matrix. Network methods follow
# fit_one() in calib-network-harness.R (general nested SBM, nruns = 3, mean
# degree 5 for pcor_shrink); "functional" runs fit_functional_modules() and
# returns a network-like list (blocks = level-1 module, NA when unassigned;
# no edges). `...` overrides any argument of the underlying call.
fit_transformed <- function(expr, method = "pcor_shrink", cores = 1L, ...) {
  t0 <- proc.time()[["elapsed"]]
  net <- tryCatch(suppressMessages(suppressWarnings({
    if (method == "functional") {
      args <- utils::modifyList(list(expr, chains = 4L, sweeps = 200L, cores = cores,
                                     keep_posterior = FALSE, keep_residuals = FALSE), list(...))
      fm <- do.call(fit_functional_modules, args)
      list(method = "functional", genes = fm$genes$gene, blocks = fm$genes$module, edges = NULL,
           # modular when any gene shares a driver beyond what matched noise
           # shares (on pure noise every gene is unassigned)
           is_modular = any(!is.na(fm$genes$module)) &&
             !(is.finite(fm$noise_shared) && fm$shared <= fm$noise_shared),
           df_resid = fm$df_resid, shared = fm$shared, noise_shared = fm$noise_shared,
           chain_agreement = fm$chain_agreement)
    } else {
      args <- list(expr, method = method, blocks = "general", nested = TRUE, nruns = 3L, cores = cores)
      if (method == "pcor_shrink") args$density <- 5 / (nrow(expr) - 1)
      do.call(fit_expression_network, utils::modifyList(args, list(...)))
    }
  })), error = function(e) {
    message(sprintf("fit_transformed (%s) failed: %s", method, conditionMessage(e))); NULL })
  if (is.null(net)) return(NULL)
  net$.secs <- proc.time()[["elapsed"]] - t0
  net
}

# --- network / module level --------------------------------------------------

# net: from fit_transformed(); truth: a lib-networks.R truth list; log_mean,
# depth (per sample) and expr (the matrix the fit used) for the leakage
# diagnostics. Genes are assumed in the order of truth$blocks / truth edges.
network_metrics <- function(net, truth, log_mean, depth = NULL, expr = NULL) {
  genes <- net$genes
  N <- length(genes)
  lm <- .align_mean(log_mean, genes)
  bl <- net$blocks
  tb <- truth$blocks
  h <- .halves(lm)
  ei <- .edge_index(net)
  ti <- .truth_edge_index(truth$edges, genes)
  has_e <- !is.null(ei)

  er <- if (has_e) edge_recovery(ei[, 1L], ei[, 2L], if (is.null(ti)) NULL else
    data.frame(from = ti[, 1L], to = ti[, 2L])) else c(precision = NA, recall = NA, f1 = NA)
  rec_half <- function(sel) {
    if (!has_e || is.null(ti)) return(NA_real_)
    t_in <- ti[sel[ti[, 1L]] & sel[ti[, 2L]], , drop = FALSE]
    if (!nrow(t_in)) return(NA_real_)
    mean(.key(t_in[, 1L], t_in[, 2L]) %in% .key(ei[, 1L], ei[, 2L]))
  }
  deg <- if (has_e) tabulate(c(ei[, 1L], ei[, 2L]), N) else NULL
  ends <- if (has_e) c(ei[, 1L], ei[, 2L]) else integer(0)

  e2 <- NA_real_; e2_true <- NA_real_
  if (!is.null(depth) && !is.null(expr)) {
    X <- if (!is.null(rownames(expr)) && all(genes %in% rownames(expr))) expr[genes, , drop = FALSE] else expr
    e2 <- .eigengene_depth_r2(X, bl, depth)
    if (!is.null(tb)) e2_true <- .eigengene_depth_r2(X, tb, depth)
  }
  bins <- .mean_bins(lm, 4L)
  c(n_edges = if (has_e) nrow(ei) else NA_real_,
    n_blocks = length(unique(bl[!is.na(bl)])),
    is_modular = as.numeric(isTRUE(net$is_modular)),
    nmi = .nmi(bl, tb), er,
    degree_vs_mean = if (has_e && length(ends)) .spearman(deg, lm) else NA_real_,
    edge_mean_bias = if (length(ends)) (mean(lm[ends]) - mean(lm)) / stats::sd(lm) else NA_real_,
    nmi_mean_bins = .nmi(bl, bins),
    nmi_mean_bins_true = .nmi(tb, bins),
    recall_lo = rec_half(h$lo), recall_hi = rec_half(h$hi),
    nmi_lo = if (is.null(tb)) NA_real_ else .nmi(bl[h$lo], tb[h$lo]),
    nmi_hi = if (is.null(tb)) NA_real_ else .nmi(bl[h$hi], tb[h$hi]),
    eigengene_depth_r2 = e2, eigengene_depth_r2_true = e2_true,
    secs = if (is.null(net$.secs)) NA_real_ else net$.secs)
}

# --- agreement between two fits / estimates ----------------------------------

# Two fits of the same genes (matched by name). Edge Jaccard is over gene
# pairs; *_lo / *_hi keep genes (and edges with both ends) in one half of
# log_mean, aligned by name when named, else in net_a's gene order.
fit_agreement <- function(net_a, net_b, log_mean = NULL) {
  g <- intersect(net_a$genes, net_b$genes)
  ba <- net_a$blocks[match(g, net_a$genes)]; bb <- net_b$blocks[match(g, net_b$genes)]
  ekey <- function(net, sel = NULL) {
    ei <- .edge_index(net)
    if (is.null(ei)) return(NULL)
    a <- net$genes[ei[, 1L]]; b <- net$genes[ei[, 2L]]
    ok <- a %in% g & b %in% g
    if (!is.null(sel)) ok <- ok & a %in% sel & b %in% sel
    unique(.key(a[ok], b[ok]))
  }
  jac <- function(sel = NULL) {
    ka <- ekey(net_a, sel); kb <- ekey(net_b, sel)
    if (is.null(ka) || is.null(kb)) return(NA_real_)
    u <- length(union(ka, kb))
    if (u == 0L) NA_real_ else length(intersect(ka, kb)) / u
  }
  na_e <- function(net) if (is.null(net$edges)) NA_real_ else nrow(net$edges)
  out <- c(nmi = .nmi(ba, bb), edge_jaccard = jac(),
           n_edges_a = na_e(net_a), n_edges_b = na_e(net_b),
           n_blocks_a = length(unique(ba[!is.na(ba)])), n_blocks_b = length(unique(bb[!is.na(bb)])),
           nmi_lo = NA_real_, nmi_hi = NA_real_, jaccard_lo = NA_real_, jaccard_hi = NA_real_)
  if (!is.null(log_mean)) {
    lm <- .align_mean(log_mean, net_a$genes)[match(g, net_a$genes)]
    h <- .halves(lm)
    out[c("nmi_lo", "nmi_hi")] <- c(.nmi(ba[h$lo], bb[h$lo]), .nmi(ba[h$hi], bb[h$hi]))
    out[c("jaccard_lo", "jaccard_hi")] <- c(jac(g[h$lo]), jac(g[h$hi]))
  }
  out
}

# Two correlation estimates of the same genes (same order). slope: b on a
# through the origin (below 1 when b, e.g. the thinned estimate, is shrunk
# relative to a).
cor_agreement <- function(C_a, C_b, log_mean = NULL) {
  ut <- upper.tri(C_a)
  a <- C_a[ut]; b <- C_b[ut]
  ok <- is.finite(a) & is.finite(b)
  r <- function(sel) {
    s <- ok & sel
    if (sum(s) < 3L) return(c(cor = NA_real_, rmse = NA_real_, slope = NA_real_))
    c(cor = stats::cor(a[s], b[s]), rmse = .rmse(a[s], b[s]), slope = .slope0(b[s], a[s]))
  }
  out <- r(TRUE)
  if (!is.null(log_mean)) {
    h <- .halves(log_mean)
    ij <- which(ut, arr.ind = TRUE)
    lo <- r(h$lo[ij[, 1L]] & h$lo[ij[, 2L]]); hi <- r(h$hi[ij[, 1L]] & h$hi[ij[, 2L]])
  } else {
    lo <- hi <- c(cor = NA_real_, rmse = NA_real_, slope = NA_real_)
  }
  c(out, stats::setNames(lo, paste0(names(lo), "_lo")), stats::setNames(hi, paste0(names(hi), "_hi")))
}
