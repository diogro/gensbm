# R prototype of the block-factor (block covariance) model, ROADMAP
# milestone 10, phase B: are modules identifiable on the correlation scale?
#
# Model, for gene i in block b_i with standardized residuals z_i (length df):
#   z_i = lambda_i f_{b_i} + gamma_i g + e_i,  f ~ N(0, Theta),  e_i ~ N(0, psi_i)
# g is an optional general factor (orthogonal to the block factors) that
# every gene loads on. The gene covariance is diagonal plus rank B (+1), so
# the Gaussian likelihood follows from the Woodbury identity in O(N df B),
# with no N x N matrix.
#
# Fitting: EM for loadings, uniquenesses and Theta given a partition;
# classification EM for the partition (each gene moves to the block whose
# factor explains it best); B chosen by a BIC-style description length
# (likelihood + parameters + partition). The proper MDL is phase D; this is
# enough to ask whether partitions are stable across starts.

# --- likelihood --------------------------------------------------------------

# Loading matrix L (N x K): block loadings in column b_i, general factor in
# column B + 1 when present.
.bf_loadings <- function(b, lambda, gamma, B) {
  N <- length(b)
  L <- matrix(0, N, B + !is.null(gamma))
  L[cbind(seq_len(N), b)] <- lambda
  if (!is.null(gamma)) L[, B + 1L] <- gamma
  L
}

# Factor covariance: Theta for block factors, unit variance for the general
# factor, uncorrelated with the block factors.
.bf_phi <- function(Theta, general) {
  if (!general) return(Theta)
  B <- nrow(Theta)
  P <- diag(B + 1L); P[seq_len(B), seq_len(B)] <- Theta
  P
}

# Exact log-likelihood of Z (N x df, columns i.i.d. N(0, Sigma)) under
# Sigma = L Phi L' + diag(psi), via Woodbury.
bf_loglik <- function(Z, L, Phi, psi) {
  N <- nrow(Z); d <- ncol(Z)
  Lp <- L / psi                                   # Psi^-1 L
  Ci <- solve(Phi) + crossprod(L, Lp)             # Phi^-1 + L' Psi^-1 L
  A <- crossprod(Lp, Z)                           # L' Psi^-1 Z  (K x d)
  q <- sum(Z^2 / psi)
  tr <- q - sum(A * solve(Ci, A))
  logdet <- sum(log(psi)) + as.numeric(determinant(Phi)$modulus) +
    as.numeric(determinant(Ci)$modulus)
  -0.5 * (d * logdet + tr + N * d * log(2 * pi))
}

# --- EM given a partition, and classification moves -------------------------

# One E-step: posterior means M (K x d) and summed second moments S (K x K)
# of the factors.
.bf_estep <- function(Z, L, Phi, psi) {
  Lp <- L / psi
  V <- solve(solve(Phi) + crossprod(L, Lp))
  M <- V %*% crossprod(Lp, Z)
  list(M = M, S = ncol(Z) * V + tcrossprod(M), V = V)
}

# Fit loadings, uniquenesses and Theta for a fixed partition (EM), and
# optionally reassign genes (classification EM). `positive` restricts block
# loadings to >= 0.
bf_fit <- function(Z, b, B = max(b), general = FALSE, positive = FALSE, move = TRUE,
                   iter = 100L, tol = 1e-6) {
  N <- nrow(Z); d <- ncol(Z)
  b <- match(b, sort(unique(b)))
  B <- max(b)
  # init: loading = correlation with the block mean
  Fb <- rowsum(Z, b) / as.numeric(table(b))
  lambda <- rowSums(Z * Fb[b, , drop = FALSE]) / sqrt(rowSums(Z^2) * rowSums(Fb[b, , drop = FALSE]^2))
  lambda <- pmin(pmax(lambda, -0.95), 0.95)
  if (positive) lambda <- pmax(lambda, 0.05)
  gamma <- if (general) rep(0.3, N) else NULL
  Theta <- diag(B)
  psi <- pmax(1 - lambda^2, 0.05)
  ll_old <- -Inf
  for (it in seq_len(iter)) {
    L <- .bf_loadings(b, lambda, gamma, B); Phi <- .bf_phi(Theta, general)
    es <- .bf_estep(Z, L, Phi, psi)
    M <- es$M; S <- es$S
    # classification step: each gene to the block factor that explains it best
    if (move && B > 1L) {
      # remove the general factor's share before comparing blocks
      Zr <- if (general) Z - outer(gamma, M[B + 1L, ]) else Z
      zm <- Zr %*% t(M[seq_len(B), , drop = FALSE])               # N x B: sum_c z_ic m_kc
      sk <- diag(S)[seq_len(B)]
      gain <- if (positive) pmax(zm, 0)^2 / rep(sk, each = N) else zm^2 / rep(sk, each = N)
      nb <- max.col(gain, ties.method = "first")
      if (length(unique(nb)) == B) b <- nb
    }
    # M-step: loadings and uniquenesses gene by gene
    K <- B + general
    for (k in seq_len(B)) {
      i <- which(b == k)
      if (!length(i)) next
      if (general) {
        # joint regression on (f_k, g)
        Skk <- S[c(k, K), c(k, K)]
        zr <- Z[i, , drop = FALSE] %*% t(M[c(k, K), , drop = FALSE])  # n_k x 2
        coef <- zr %*% solve(Skk)
        lambda[i] <- coef[, 1L]; gamma[i] <- coef[, 2L]
        fit2 <- rowSums((coef %*% Skk) * coef)
        psi[i] <- (rowSums(Z[i, , drop = FALSE]^2) - 2 * rowSums(zr * coef) + fit2) / d
      } else {
        zr <- as.numeric(Z[i, , drop = FALSE] %*% M[k, ])
        lambda[i] <- zr / S[k, k]
        psi[i] <- (rowSums(Z[i, , drop = FALSE]^2) - 2 * lambda[i] * zr + lambda[i]^2 * S[k, k]) / d
      }
    }
    if (positive) lambda <- pmax(lambda, 0)
    psi <- pmax(psi, 1e-3)
    # Theta: factor correlation (scale goes into the loadings)
    Sb <- S[seq_len(B), seq_len(B), drop = FALSE] / d
    sc <- sqrt(diag(Sb))
    Theta <- stats::cov2cor(Sb)
    lambda <- lambda * sc[b]
    L <- .bf_loadings(b, lambda, gamma, B); Phi <- .bf_phi(Theta, general)
    ll <- bf_loglik(Z, L, Phi, psi)
    if (is.finite(ll_old) && abs(ll - ll_old) < tol * abs(ll)) break
    ll_old <- ll
  }
  n_par <- N * (2 + general) + B * (B - 1) / 2
  part <- N * log(B) + lchoose(N - 1, B - 1)   # labels + block sizes, roughly
  dl <- -ll + 0.5 * n_par * log(d) + part
  list(blocks = b, B = B, lambda = lambda, gamma = gamma, psi = psi, Theta = Theta,
       loglik = ll, dl = dl, iter = it, general = general, positive = positive)
}

# Spectral start: k-means on the top B left singular vectors of Z.
.bf_start <- function(Z, B, random = FALSE) {
  if (random || B == 1L) return(sample.int(B, nrow(Z), replace = TRUE))
  U <- svd(Z, nu = B, nv = 0)$u
  U <- U * sign(U[which.max(abs(U[, 1L])), 1L])
  as.integer(stats::kmeans(abs(U) %*% diag(1, B), centers = B, nstart = 5L)$cluster)
}

# Best fit over B = 1..B_max, `starts` starts each (first spectral, rest
# random). Returns the best fit and all fits at the chosen B (for robustness).
bf_select <- function(Z, B_max = 10L, starts = 4L, general = FALSE, positive = FALSE) {
  fits <- list(); best <- NULL
  for (B in seq_len(B_max)) {
    fb <- lapply(seq_len(if (B == 1L) 1L else starts), function(s)
      bf_fit(Z, .bf_start(Z, B, random = s > 1L), general = general, positive = positive))
    fits[[B]] <- fb
    cand <- fb[[which.min(sapply(fb, `[[`, "dl"))]]
    if (is.null(best) || cand$dl < best$dl) best <- cand
  }
  list(best = best, fits = fits, dl_by_B = sapply(fits, function(f) min(sapply(f, `[[`, "dl"))))
}

# --- robustness across independent fits -------------------------------------

# For each module of the reference partition, its mean best Jaccard with a
# block of every other partition (as sample_module_posterior's
# module_robustness).
bf_robustness <- function(partitions, ref = 1L) {
  r <- partitions[[ref]]; others <- partitions[-ref]
  mods <- sort(unique(r))
  rob <- sapply(mods, function(m) {
    mem <- which(r == m)
    if (!length(others)) return(1)
    mean(sapply(others, function(p) max(sapply(unique(p), function(k) {
      o <- which(p == k); length(intersect(mem, o)) / length(union(mem, o)) }))))
  })
  data.frame(module = mods, size = as.integer(table(factor(r, levels = mods))), robustness = rob)
}

# Standardized residuals (N x df) of an expression matrix after projecting
# out a design (intercept when NULL), via gensbm's residualization.
bf_residuals <- function(X, design = NULL) {
  res <- gensbm:::.residualize(X, design = design)
  Z <- res$Z
  Z / sqrt(rowSums(Z^2) / ncol(Z))
}
