# R prototype of the block-factor (block covariance) model, ROADMAP
# milestone 10, phase B: are modules identifiable on the correlation scale?
#
# Model, for gene i with standardized residuals z_i (length df):
#   z_i = sum_{k in S_i} w_ik f_k + e_i,   f ~ N(0, Theta),  e_i ~ N(0, psi_i)
# S_i is the gene's support: its block b_i, and with `overlap = TRUE`
# possibly one second factor (sparse loadings, multi-membership). The gene
# covariance is diagonal plus rank B, so the Gaussian likelihood follows from
# the Woodbury identity in O(N df B), with no N x N matrix.
#
# Fitting: EM for loadings, uniquenesses and Theta given the supports, with
# classification moves (each gene to the factor that explains it best). B is
# explored along a divisive path (split the worst-explained block, refine)
# and chosen by a BIC-style description length; independent starts at the
# chosen B measure robustness among near-optimal fits. The proper MDL is
# phase D; this is enough to ask whether partitions are stable.
#
# A general factor shared by all genes needs no term of its own: with Theta
# free it appears as positive correlation among all block factors (in
# simulation the plain model recovered a global-factor truth exactly).

# --- likelihood --------------------------------------------------------------

# Exact log-likelihood of Z (N x df, columns i.i.d. N(0, Sigma)) under
# Sigma = W Theta W' + diag(psi), via Woodbury. W is N x B.
bf_loglik <- function(Z, W, Theta, psi) {
  N <- nrow(Z); d <- ncol(Z)
  Wp <- W / psi
  Ci <- solve(Theta) + crossprod(W, Wp)
  A <- crossprod(Wp, Z)
  tr <- sum(Z^2 / psi) - sum(A * solve(Ci, A))
  logdet <- sum(log(psi)) + as.numeric(determinant(Theta)$modulus) +
    as.numeric(determinant(Ci)$modulus)
  -0.5 * (d * logdet + tr + N * d * log(2 * pi))
}

.bf_estep <- function(Z, W, Theta, psi) {
  Wp <- W / psi
  V <- solve(solve(Theta) + crossprod(W, Wp))
  M <- V %*% crossprod(Wp, Z)
  list(M = M, S = ncol(Z) * V + tcrossprod(M))
}

# Description length (BIC-style): likelihood, loadings and uniquenesses,
# Theta, primary labels, and the label and loading of each second factor.
.bf_dl <- function(ll, N, d, B, n_second) {
  n_par <- 2 * N + n_second + B * (B - 1) / 2
  -ll + 0.5 * n_par * log(d) + N * log(B) + n_second * log(max(B - 1, 1))
}

# --- EM with classification moves -------------------------------------------

# Fit loadings, uniquenesses and Theta, moving genes between blocks.
# `b` primary blocks (1..B); `second` NA or a second block per gene.
bf_fit <- function(Z, b, second = NULL, overlap = FALSE, positive = FALSE,
                   iter = 50L, tol = 1e-7, move = TRUE) {
  N <- nrow(Z); d <- ncol(Z)
  b <- match(b, sort(unique(b))); B <- max(b)
  if (is.null(second) || !overlap) second <- rep(NA_integer_, N)
  pen2 <- 0.5 * log(d) + log(max(B - 1, 1))   # cost of a second loading
  # init: one EM step from block means
  Fb <- rowsum(Z, b) / as.numeric(table(b))
  Fb <- Fb / sqrt(rowMeans(Fb^2))
  M <- Fb; S <- tcrossprod(Fb) + diag(1e-6, B)
  ll_old <- -Inf
  for (it in seq_len(iter)) {
    sk <- diag(S)
    zm <- Z %*% t(M)                                     # N x B
    if (move && B > 1L) {
      g1 <- if (positive) pmax(zm, 0)^2 / rep(sk, each = N) else zm^2 / rep(sk, each = N)
      nb <- max.col(g1, ties.method = "first")
      if (length(unique(nb)) == B) b <- nb
    }
    # loadings by regression of each gene on its support's factor means
    W <- matrix(0, N, B); psi <- numeric(N)
    z2 <- rowSums(Z^2)
    w1 <- zm[cbind(seq_len(N), b)] / sk[b]
    if (positive) w1 <- pmax(w1, 0)
    psi1 <- (z2 - 2 * w1 * zm[cbind(seq_len(N), b)] + w1^2 * sk[b]) / d
    W[cbind(seq_len(N), b)] <- w1; psi <- psi1
    if (overlap && B > 1L) {
      # best second factor per gene: 2-factor regression on (f_b, f_k), closed form
      s11 <- sk[b]
      s12 <- S[cbind(rep(b, B), rep(seq_len(B), each = N))]   # N*B, column-major by k
      s12 <- matrix(s12, N, B)
      s22 <- matrix(sk, N, B, byrow = TRUE)
      y1 <- zm[cbind(seq_len(N), b)]; y2 <- zm
      det <- s11 * s22 - s12^2
      c1 <- (s22 * y1 - s12 * y2) / det; c2 <- (s11 * y2 - s12 * y1) / det
      fit <- c1 * y1 + c2 * y2
      psi2 <- (z2 - fit) / d
      psi2[cbind(seq_len(N), b)] <- Inf; psi2[!is.finite(psi2) | psi2 <= 0] <- Inf
      k2 <- max.col(-psi2, ties.method = "first")
      gain <- 0.5 * d * (log(psi1) - log(psi2[cbind(seq_len(N), k2)]))
      use <- gain > pen2
      second <- ifelse(use, k2, NA_integer_)
      i <- which(use)
      W[cbind(i, b[i])] <- c1[cbind(i, k2[i])]
      W[cbind(i, k2[i])] <- c2[cbind(i, k2[i])]
      psi[i] <- psi2[cbind(i, k2[i])]
    }
    psi <- pmax(psi, 1e-3)
    # Theta: factor correlation; scale goes into the loadings
    sc <- sqrt(sk / d)
    Theta <- stats::cov2cor(S / d)
    W <- sweep(W, 2L, sc, "*")
    ll <- bf_loglik(Z, W, Theta, psi)
    if (is.finite(ll_old) && abs(ll - ll_old) < tol * abs(ll)) break
    ll_old <- ll
    es <- .bf_estep(Z, W, Theta, psi); M <- es$M; S <- es$S
  }
  n2 <- sum(!is.na(second))
  list(blocks = b, second = second, B = B, W = W, psi = psi, Theta = Theta,
       loglik = ll, dl = .bf_dl(ll, N, d, B, n2), n_second = n2, iter = it)
}

# --- search ------------------------------------------------------------------

# Divisive path: from B = 1, split the block whose genes are worst explained
# (largest summed uniqueness), with a 2-means split of its residual profiles,
# then refine. Returns the fit at every B.
bf_path <- function(Z, B_max = 100L, overlap = FALSE, positive = FALSE, refine = 15L,
                    verbose = FALSE) {
  N <- nrow(Z)
  fit <- bf_fit(Z, rep(1L, N), overlap = FALSE, positive = positive, iter = refine)
  path <- list(fit)
  for (B in 2:B_max) {
    b <- fit$blocks
    sizes <- tabulate(b, B - 1L)
    bad <- tapply(fit$psi, b, sum); bad[sizes < 4L] <- -Inf
    k <- as.integer(names(which.max(bad)))
    i <- which(b == k)
    km <- tryCatch(stats::kmeans(Z[i, , drop = FALSE], centers = 2L, nstart = 3L)$cluster,
                   error = function(e) NULL)
    if (is.null(km) || length(unique(km)) < 2L) break
    nb <- b; nb[i[km == 2L]] <- B
    fit <- bf_fit(Z, nb, second = fit$second, overlap = overlap, positive = positive, iter = refine)
    if (fit$B < B) break            # a block emptied: stop growing
    path[[B]] <- fit
    if (verbose && B %% 10L == 0L) cat("  path B =", B, " DL =", round(fit$dl), "\n")
  }
  path
}

# Starts at a fixed B: hierarchical clustering of gene correlations, spectral
# k-means, and random partitions, each refined by EM with moves.
bf_starts <- function(Z, B, n_random = 3L, overlap = FALSE, positive = FALSE, iter = 50L,
                      extra = list()) {
  N <- nrow(Z)
  R <- tcrossprod(Z) / ncol(Z)
  hc <- stats::cutree(stats::hclust(stats::as.dist(1 - abs(R)), method = "average"), k = B)
  U <- svd(Z, nu = min(B, ncol(Z)), nv = 0)$u
  sp <- stats::kmeans(U, centers = B, nstart = 3L, iter.max = 50L)$cluster
  starts <- c(extra, list(hclust = hc, spectral = sp),
              stats::setNames(lapply(seq_len(n_random), function(r) sample.int(B, N, replace = TRUE)),
                              paste0("random", seq_len(n_random))))
  lapply(starts, function(b0) bf_fit(Z, b0, overlap = overlap, positive = positive, iter = iter))
}

# --- robustness ----------------------------------------------------------------

# For each module of the reference partition, its mean best Jaccard with a
# block of every other partition (as sample_module_posterior's
# module_robustness).
bf_robustness <- function(partitions, ref = 1L) {
  r <- partitions[[ref]]; others <- partitions[-ref]
  mods <- sort(unique(r))
  rob <- vapply(mods, function(m) {
    mem <- which(r == m)
    if (!length(others)) return(1)
    mean(vapply(others, function(p) max(vapply(unique(p), function(k) {
      o <- which(p == k); length(intersect(mem, o)) / length(union(mem, o)) }, numeric(1))),
      numeric(1)))
  }, numeric(1))
  data.frame(module = mods, size = as.integer(table(factor(r, levels = mods))), robustness = rob)
}

# Standardized residuals (N x df) after projecting out a design (intercept
# when NULL), via gensbm's residualization.
bf_residuals <- function(X, design = NULL) {
  res <- gensbm:::.residualize(X, design = design)
  Z <- res$Z
  Z / sqrt(rowSums(Z^2) / ncol(Z))
}

# --- posterior sampling --------------------------------------------------------

# Randomized divisive path: as bf_path, but the block to split is drawn among
# the `top` worst explained, and k-means uses random seeds, so repeated paths
# reach different good fits (chain starts).
bf_path_random <- function(Z, B_max = 100L, top = 3L, refine = 15L) {
  N <- nrow(Z)
  fit <- bf_fit(Z, rep(1L, N), iter = refine)
  path <- list(fit)
  for (B in 2:B_max) {
    b <- fit$blocks
    sizes <- tabulate(b, B - 1L)
    bad <- tapply(fit$psi, b, sum); bad[sizes < 4L] <- -Inf
    cand <- as.integer(names(sort(bad, decreasing = TRUE)))[seq_len(min(top, sum(is.finite(bad))))]
    k <- if (length(cand) > 1L) sample(cand, 1L) else cand
    i <- which(b == k)
    km <- tryCatch(stats::kmeans(Z[i, , drop = FALSE], centers = 2L, nstart = 1L)$cluster,
                   error = function(e) NULL)
    if (is.null(km) || length(unique(km)) < 2L) break
    nb <- b; nb[i[km == 2L]] <- B
    fit <- bf_fit(Z, nb, iter = refine)
    if (fit$B < B) break
    path[[B]] <- fit
  }
  path
}

# Data-augmentation Gibbs sampler over partitions at fixed B, from a fit:
# draw the block factors given assignments and parameters, then every gene's
# block given the factors (genes are independent given the factors), then
# loadings, uniquenesses and Theta from the drawn factors. Approximate
# posterior: each gene's loading is fitted to the drawn factors, not
# integrated out. Returns thinned partitions and their log-likelihoods.
bf_gibbs <- function(Z, fit, sweeps = 200L, burnin = 50L, thin = 5L) {
  N <- nrow(Z); d <- ncol(Z); B <- fit$B
  b <- fit$blocks; W <- fit$W; psi <- fit$psi; Theta <- fit$Theta
  z2 <- rowSums(Z^2)
  out <- list(); lls <- numeric(0)
  for (s in seq_len(burnin + sweeps)) {
    # factors | assignments, parameters
    Wp <- W / psi
    V <- solve(solve(Theta) + crossprod(W, Wp))
    V <- (V + t(V)) / 2
    M <- V %*% crossprod(Wp, Z)
    # symmetric square root: a borderline V must not stop the chain
    ev <- eigen(V, symmetric = TRUE)
    Vh <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
    Fs <- M + Vh %*% matrix(stats::rnorm(B * d), B, d)
    # assignments | factors: profile each gene's loading on each factor
    zF <- Z %*% t(Fs); f2 <- rowSums(Fs^2)
    psik <- pmax((z2 - zF^2 / rep(f2, each = N)) / d, 1e-6)
    logp <- -0.5 * d * log(psik)
    g <- logp - log(-log(matrix(stats::runif(N * B), N, B)))      # Gumbel-max sampling
    nb <- max.col(g, ties.method = "first")
    if (length(unique(nb)) == B) b <- nb
    # parameters | assignments, factors
    w <- zF[cbind(seq_len(N), b)] / f2[b]
    psi <- psik[cbind(seq_len(N), b)]
    sc <- sqrt(f2 / d)
    # factor correlation from d draws, shrunk toward I by B / d: with B
    # factors close to df (96 factors on 193 df in GTEx liver) the raw
    # correlation is ill-conditioned and V loses positive definiteness
    a <- min(0.5, B / d)
    Theta <- (1 - a) * stats::cor(t(Fs)) + a * diag(B)
    W <- matrix(0, N, B); W[cbind(seq_len(N), b)] <- w * sc[b]
    if (s > burnin && (s - burnin) %% thin == 0L) {
      out[[length(out) + 1L]] <- b
      lls <- c(lls, bf_loglik(Z, W, Theta, psi))
    }
  }
  list(samples = out, loglik = lls)
}

# Several chains from randomized paths. Each chain's samples give its
# consensus partition; module robustness of the best chain (lowest start DL)
# against every other chain, the same quantity as sample_module_posterior's
# module_robustness but between independent good fits.
.bf_nmi <- function(x, y) {
  t <- table(x, y) / length(x); px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA_real_)
  nz <- t > 0; 2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy)
}

bf_posterior <- function(Z, chains = 4L, B_max = 100L, sweeps = 200L, burnin = 50L, thin = 5L,
                         cores = 1L) {
  runs <- parallel::mclapply(seq_len(chains), function(ch) {
    set.seed(100L + ch)
    path <- bf_path_random(Z, B_max = B_max)
    dl <- vapply(path, `[[`, numeric(1), "dl")
    start <- path[[which.min(dl)]]
    gb <- bf_gibbs(Z, start, sweeps = sweeps, burnin = burnin, thin = thin)
    list(B = start$B, start_dl = min(dl), start_blocks = start$blocks, gibbs = gb)
  }, mc.cores = cores)
  Bs <- vapply(runs, `[[`, integer(1), "B")
  start_dl <- vapply(runs, `[[`, numeric(1), "start_dl")
  # per-chain consensus: each chain's samples clustered on their own
  cons <- lapply(runs, function(r) {
    mc <- rgraphtool::mode_cluster_state(r$gibbs$samples, nested = FALSE)
    as.integer(rgraphtool::mode_consensus(mc$modes[[which.max(mc$weights)]]))
  })
  # within-chain movement: mean NMI of a chain's samples to its consensus
  within <- vapply(seq_along(runs), function(i) mean(vapply(runs[[i]]$gibbs$samples,
    function(x) .bf_nmi(x, cons[[i]]), numeric(1))), numeric(1))
  ref <- which.min(start_dl)
  rob <- bf_robustness(cons, ref = ref)
  # pooled mode clustering, for information only: it can lump chains that
  # differ (one "mode" for chains with different B), so robustness is
  # measured between chains instead
  samples <- unlist(lapply(runs, function(r) r$gibbs$samples), recursive = FALSE)
  chain <- rep(seq_along(runs), times = vapply(runs, function(r) length(r$gibbs$samples), integer(1)))
  mc <- rgraphtool::mode_cluster_state(samples, nested = FALSE)
  pair_nmi <- outer(seq_along(cons), seq_along(cons), Vectorize(function(i, j) .bf_nmi(cons[[i]], cons[[j]])))
  list(B_per_chain = Bs, start_dl = start_dl, within_chain_nmi = within,
       chain_modes = table(chain = chain, mode = as.integer(mc$clusters)),
       robustness = rob, consensus = cons, primary = ref, chain_nmi = pair_nmi,
       loglik = lapply(runs, function(r) r$gibbs$loglik))
}
