# Simulators with known truth and the metrics used to judge network
# estimators against them (ROADMAP milestone 10, phase A). Sourced by
# calib-network-harness.R and by later prototypes.
#
# Every simulator returns list(X, truth, scenario): X is genes x samples with
# gene names, truth holds what is known (blocks, edges, ...), NULL entries
# where a scenario has no such truth. Samples are i.i.d. with mean zero, so
# fits need no design (an intercept is projected out, df = M - 1).

# --- helpers -----------------------------------------------------------------

.gene_names <- function(N) sprintf("G%04d", seq_len(N))

.finish <- function(X, truth, scenario) {
  dimnames(X) <- list(.gene_names(nrow(X)), sprintf("S%04d", seq_len(ncol(X))))
  list(X = X, truth = truth, scenario = scenario)
}

# Multivariate t (heavy tails) from Gaussian draws: divide each sample by
# sqrt(chi2_nu / nu); same correlation, heavier tails.
.heavy_tails <- function(X, nu) {
  if (is.null(nu) || !is.finite(nu)) return(X)
  s <- sqrt(stats::rchisq(ncol(X), df = nu) / nu)
  sweep(X, 2L, s, "/")
}

# Block correlation presets for B factors.
theta_preset <- function(B, kind = c("assortative", "disassortative", "core_periphery"),
                         between = 0.1, strength = 0.6) {
  kind <- match.arg(kind)
  Th <- matrix(between, B, B)
  if (kind == "disassortative") {
    # pairs of anti-correlated factors: (1, 2), (3, 4), ...
    for (k in seq(1L, B - 1L, by = 2L)) Th[k, k + 1L] <- Th[k + 1L, k] <- -strength
  } else if (kind == "core_periphery") {
    # factor 1 is a core correlated with every other factor
    Th[1L, -1L] <- Th[-1L, 1L] <- strength
  }
  diag(Th) <- 1
  ev <- min(eigen(Th, symmetric = TRUE, only.values = TRUE)$values)
  if (ev <= 0.05) Th <- (Th + (0.05 - ev) * diag(B)) / (1 + 0.05 - ev)
  Th
}

# --- regulatory truth --------------------------------------------------------

# Sparse GGM whose precision has SBM structure: edge probability p_in within
# blocks and p_out between, signed partial correlations of size w. Precision
# built off-diagonal first, then diag = rowSums(abs) + margin (AGENTS.md
# rule 14), so it is diagonally dominant.
sim_ggm_sbm <- function(N = 200L, B = 4L, M = 200L, mean_deg_in = 4, mean_deg_out = 0.5,
                        w = 0.3, margin = 0.3, nu = NULL) {
  b <- rep(seq_len(B), length.out = N)
  b <- sort(b)
  n_b <- tabulate(b, B)
  p_in <- mean_deg_in / (mean(n_b) - 1)
  p_out <- mean_deg_out / (N - mean(n_b))
  ut <- which(upper.tri(matrix(0, N, N)), arr.ind = TRUE)
  same <- b[ut[, 1L]] == b[ut[, 2L]]
  keep <- stats::runif(nrow(ut)) < ifelse(same, p_in, p_out)
  ed <- ut[keep, , drop = FALSE]
  Om <- matrix(0, N, N)
  sgn <- sample(c(-1, 1), nrow(ed), replace = TRUE)
  Om[ed] <- -w * sgn
  Om <- Om + t(Om)
  diag(Om) <- rowSums(abs(Om)) + margin
  X <- t(matrix(stats::rnorm(M * N), M, N) %*% chol(solve(Om)))
  .finish(.heavy_tails(X, nu),
          list(blocks = b, edges = data.frame(from = ed[, 1L], to = ed[, 2L], sign = sgn),
               precision = Om),
          "ggm_sbm")
}

# --- functional truth --------------------------------------------------------

# Block-factor covariance: gene i = lambda_i * F[b_i] + noise, factors with
# correlation Theta, so cor(i, j) = lambda_i lambda_j Theta[b_i, b_j].
# `global` > 0 adds a general factor every gene loads on (misspecified for a
# pure block model). `overlap` is the fraction of genes that also load on a
# second factor (multi-membership).
sim_block_factor <- function(N = 200L, B = 4L, M = 200L, theta = "assortative",
                             loading = c(0.5, 0.85), global = 0, overlap = 0, nu = NULL) {
  Th <- if (is.matrix(theta)) theta else theta_preset(B, theta)
  b <- sort(rep(seq_len(B), length.out = N))
  lam <- stats::runif(N, loading[1L], loading[2L])
  Fm <- t(chol(Th)) %*% matrix(stats::rnorm(B * M), B, M)
  signal <- lam * Fm[b, , drop = FALSE]
  second <- rep(NA_integer_, N)
  if (overlap > 0) {
    ov <- sample.int(N, round(overlap * N))
    second[ov] <- vapply(ov, function(i) sample(setdiff(seq_len(B), b[i]), 1L), integer(1))
    lam2 <- stats::runif(length(ov), loading[1L], loading[2L]) * 0.7
    signal[ov, ] <- signal[ov, ] + lam2 * Fm[second[ov], , drop = FALSE]
  }
  if (global > 0) signal <- signal + global * matrix(stats::rnorm(M), N, M, byrow = TRUE)
  # unit variance per gene: noise fills what the factors leave
  v_sig <- apply(signal, 1L, stats::var)
  X <- signal + sqrt(pmax(1 - pmin(v_sig, 0.95), 0.05)) * matrix(stats::rnorm(N * M), N, M)
  .finish(.heavy_tails(X, nu),
          list(blocks = b, theta = Th, loadings = lam, second_block = second,
               global = global, edges = NULL),
          paste0("block_factor_", if (is.matrix(theta)) "custom" else theta,
                 if (global > 0) "_global" else "", if (overlap > 0) "_overlap" else ""))
}

# Hierarchical factors: `groups` top factors, each with `per_group` fine
# factors f = a g + sqrt(1 - a^2) u (|a| in `a_range`; `flip` makes half
# the fine factors load negatively, so a program holds anti-correlated
# modules). Genes load on one fine factor. Truth: fine blocks and groups.
sim_nested_factor <- function(N = 400L, M = 200L, groups = 3L, per_group = 4L,
                              a_range = c(0.6, 0.9), loading = c(0.5, 0.85), flip = FALSE,
                              nu = NULL) {
  K <- groups * per_group
  grp <- rep(seq_len(groups), each = per_group)
  a <- stats::runif(K, a_range[1L], a_range[2L])
  if (flip) a <- a * rep(c(1, -1), length.out = K)
  Gm <- matrix(stats::rnorm(groups * M), groups, M)
  Fm <- a * Gm[grp, , drop = FALSE] + sqrt(1 - a^2) * matrix(stats::rnorm(K * M), K, M)
  b <- sort(rep(seq_len(K), length.out = N))
  lam <- stats::runif(N, loading[1L], loading[2L])
  X <- lam * Fm[b, , drop = FALSE] + sqrt(1 - lam^2) * matrix(stats::rnorm(N * M), N, M)
  .finish(.heavy_tails(X, nu),
          list(blocks = b, groups = grp[b], factor_loadings = a, loadings = lam, edges = NULL),
          paste0("nested_factor", if (flip) "_flip" else ""))
}

# Dense loadings, no blocks: K factors, every gene loads on all of them with
# normal loadings scaled so the factors explain `r2` of each gene's variance.
sim_dense_factor <- function(N = 400L, M = 200L, K = 5L, r2 = 0.5, nu = NULL) {
  W <- matrix(stats::rnorm(N * K), N, K)
  W <- W * sqrt(r2 / rowSums(W^2))
  X <- W %*% matrix(stats::rnorm(K * M), K, M) + sqrt(1 - r2) * matrix(stats::rnorm(N * M), N, M)
  .finish(.heavy_tails(X, nu), list(blocks = NULL, loadings = W, edges = NULL), "dense_factor")
}

# Factor-driven modules plus sparse regulation in the residuals: the
# functional and regulatory truths at once.
sim_combined <- function(N = 200L, B = 4L, M = 200L, theta = "assortative", nu = NULL, ...) {
  fac <- sim_block_factor(N, B, M, theta = theta, nu = NULL)
  reg <- sim_ggm_sbm(N, B, M, nu = NULL, ...)
  X <- 0.7 * fac$X + 0.7 * reg$X
  .finish(.heavy_tails(X, nu),
          list(blocks = fac$truth$blocks, theta = fac$truth$theta, edges = reg$truth$edges,
               precision = reg$truth$precision),
          "combined")
}

# --- no blocks ---------------------------------------------------------------

# Continuous gradient: genes at positions on a line, correlation decaying
# with distance (exponential kernel). Smooth structure with no true blocks.
sim_gradient <- function(N = 200L, M = 200L, length_scale = 0.1, nu = NULL) {
  pos <- sort(stats::runif(N))
  S <- exp(-abs(outer(pos, pos, "-")) / length_scale)
  X <- t(matrix(stats::rnorm(M * N), M, N) %*% chol(S + 1e-8 * diag(N)))
  .finish(.heavy_tails(X, nu), list(blocks = NULL, position = pos, edges = NULL), "gradient")
}

# Pure noise with df residual degrees of freedom (M = df + 1 samples).
sim_noise <- function(N = 200L, df = 50L, nu = NULL) {
  X <- matrix(stats::rnorm(N * (df + 1L)), N, df + 1L)
  .finish(.heavy_tails(X, nu), list(blocks = NULL, edges = NULL), "noise")
}

# --- metrics -----------------------------------------------------------------

partition_nmi <- function(x, y) {
  if (is.null(x) || is.null(y)) return(NA_real_)
  t <- table(x, y) / length(x)
  px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA_real_)
  nz <- t > 0
  2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy)
}

# Edge recovery against a true edge list (undirected, by gene index).
edge_recovery <- function(est_from, est_to, truth_edges) {
  if (is.null(truth_edges)) return(c(precision = NA, recall = NA, f1 = NA))
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  e <- unique(key(est_from, est_to)); t <- key(truth_edges$from, truth_edges$to)
  tp <- sum(e %in% t)
  prec <- if (length(e)) tp / length(e) else NA_real_
  rec <- if (length(t)) tp / length(t) else NA_real_
  f1 <- if (isTRUE(prec + rec > 0)) 2 * prec * rec / (prec + rec) else 0
  c(precision = prec, recall = rec, f1 = f1)
}

# One-row summary of a multi-chain posterior (NA when not run).
posterior_robustness <- function(post, min_robustness = 0.8) {
  if (is.null(post)) {
    return(c(post_modes = NA, robust_modules = NA, robustness_wmean = NA, gene_stable = NA))
  }
  mr <- post$module_robustness
  c(post_modes = post$n_modes, robust_modules = sum(mr$robustness >= min_robustness),
    robustness_wmean = sum(mr$robustness * mr$size) / sum(mr$size),
    gene_stable = mean(post$gene_certainty$cross_mode_stability >= min_robustness))
}
