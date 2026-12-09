# Count simulators, transforms and latent-correlation estimators for the
# choice of how gensbm turns RNA-seq counts into network input. Sourced on
# top of lib-networks.R; needs base R and stats only (DESeq2 for `vst`).
#
# Model: y_gj ~ Poisson(s_j exp(eta_gj)), eta_g = log_mean_g + bio_sd X_g.
# The latent covariance of eta is the target; the only noise is Poisson.
# On a log-like scale the observed covariance is about the latent one plus a
# diagonal of ~1/mean, so low-count genes have attenuated correlations and
# expression level can leak into the network. Dense N x N matrices are fine
# here (tools only, N up to ~2000).

# Gene-mean and depth profiles. `median` is the median expected count at
# depth 1, `log_sd` the SD of log expected counts over genes, `depth_cv`
# the CV of the relative depths. Replace with empirical values as needed.
count_profiles <- list(
  bulk       = list(median = 300, log_sd = 1.8, depth_cv = 0.3),
  pseudobulk = list(median = 8,   log_sd = 1.5, depth_cv = 1.0)
)

# --- helpers -----------------------------------------------------------------

.row_vars <- function(x) rowSums((x - rowMeans(x))^2) / (ncol(x) - 1L)

.geo_norm <- function(s) s / exp(mean(log(s)))

.check_counts <- function(counts) {
  counts <- as.matrix(counts)
  if (anyNA(counts) || any(counts < 0)) stop("counts must be non-negative with no NA")
  if (is.null(rownames(counts))) rownames(counts) <- sprintf("G%04d", seq_len(nrow(counts)))
  if (is.null(colnames(counts))) colnames(counts) <- sprintf("S%04d", seq_len(ncol(counts)))
  counts
}

# Size factors: given (e.g. the true depth) or estimated; geometric mean 1.
.prep_sf <- function(counts, sf, sf_method) {
  if (is.null(sf)) return(size_factors(counts, sf_method))
  if (length(sf) != ncol(counts) || any(!is.finite(sf) | sf <= 0)) stop("bad sf")
  .geo_norm(sf)
}

# Exact Poisson variance of f(Y, s_j), Y ~ Poisson(lam_gj), for an N x M
# matrix of means. The variance is a smooth function of log lambda, so it is
# summed over the pmf on a log grid of means (per sample, since f depends on
# s_j) and interpolated on the log-log scale; N x M pmf sums would be large.
.pois_var_exact <- function(lam, s, f, n_grid = 128L, eps = 1e-12) {
  V <- matrix(0, nrow(lam), ncol(lam), dimnames = dimnames(lam))
  pos <- lam > 0
  if (!any(pos)) return(V)
  rg <- range(lam[pos])
  grid <- unique(exp(seq(log(rg[1L]), log(rg[2L]), length.out = n_grid)))
  lo <- stats::qpois(eps, grid)
  hi <- stats::qpois(eps, grid, lower.tail = FALSE)
  n <- hi - lo + 1L
  id <- rep.int(seq_along(grid), n)
  y <- sequence(n, from = lo)
  p <- stats::dpois(y, grid[id])
  p <- p / rowsum(p, id, reorder = FALSE)[id]
  for (j in seq_len(ncol(lam))) {
    k <- pos[, j]
    if (!any(k)) next
    fy <- f(y, s[j])
    m1 <- rowsum(p * fy, id, reorder = FALSE)[id]
    v <- pmax(rowsum(p * (fy - m1)^2, id, reorder = FALSE)[, 1L], 1e-300)
    V[k, j] <- if (length(grid) == 1L) v else
      exp(stats::splinefun(log(grid), log(v))(log(lam[k, j])))
  }
  V
}

# Global NB dispersion by moments on y / s: median over well-expressed genes
# (mean at or above the median positive mean) of the excess of the variance
# over the Poisson part, per mean squared. Floored so acosh stays defined.
.estimate_alpha <- function(counts, s, floor = 1e-3) {
  u <- sweep(counts, 2L, s, "/")
  m <- rowMeans(u)
  v <- .row_vars(u)
  well <- m > 0 & m >= stats::median(m[m > 0])
  max(stats::median((v[well] - m[well] * mean(1 / s)) / m[well]^2), floor)
}

.out <- function(expr, size_factors, noise_var, info) {
  list(expr = expr, size_factors = size_factors, noise_var = noise_var, info = info)
}

# --- simulation --------------------------------------------------------------

# Counts on top of a lib-networks.R simulator. X rows are standardised so
# bio_sd is the latent log-scale SD of every gene. log_mean (natural log of
# the expected count at depth 1) is drawn from the profile when NULL; with
# mean_by_block > 0 that fraction of its variance is between the true blocks
# (only applied to drawn means). depth has geometric mean 1.
sim_counts <- function(sim, profile = c("bulk", "pseudobulk"), bio_sd = 0.3, log_mean = NULL,
                       depth = NULL, mean_by_block = 0, depth_cv = NULL) {
  profile <- match.arg(profile)
  pr <- count_profiles[[profile]]
  X <- sim$X
  N <- nrow(X); M <- ncol(X)
  Xs <- (X - rowMeans(X)) / sqrt(.row_vars(X))
  b <- sim$truth$blocks
  if (is.null(log_mean)) {
    z <- stats::rnorm(N)
    if (mean_by_block > 0 && !is.null(b) && length(unique(b)) > 1L) {
      # standardised between-block and within-block parts, mixed so the
      # between fraction of var(log_mean) is mean_by_block
      a <- stats::rnorm(max(b))[b]
      a <- (a - mean(a)) / stats::sd(a)
      z <- z - stats::ave(z, b)
      z <- sqrt(mean_by_block) * a + sqrt(1 - mean_by_block) * z / stats::sd(z)
    }
    log_mean <- log(pr$median) + pr$log_sd * z
  }
  if (length(log_mean) != N) stop("log_mean must have length nrow(sim$X)")
  if (is.null(depth)) {
    cv <- if (is.null(depth_cv)) pr$depth_cv else depth_cv
    depth <- exp(stats::rnorm(M, 0, sqrt(log1p(cv^2))))
  }
  if (length(depth) != M) stop("depth must have length ncol(sim$X)")
  depth <- .geo_norm(depth)
  eta <- log_mean + bio_sd * Xs
  counts <- matrix(stats::rpois(N * M, sweep(exp(eta), 2L, depth, "*")), N, M,
                   dimnames = dimnames(X))
  storage.mode(counts) <- "integer"
  # population correlation only for the pure GGM (the combined scenario's
  # precision covers just its regulatory part)
  lc <- if (grepl("^ggm_sbm", sim$scenario) && !is.null(sim$truth$precision)) {
    stats::cov2cor(solve(sim$truth$precision))
  } else {
    stats::cor(t(Xs))
  }
  dimnames(lc) <- list(rownames(X), rownames(X))
  sim$counts <- counts
  sim$truth$eta <- eta
  sim$truth$log_mean <- stats::setNames(log_mean, rownames(X))
  sim$truth$depth <- stats::setNames(depth, colnames(X))
  sim$truth$bio_sd <- bio_sd
  sim$truth$latent_cor <- lc
  sim$scenario <- paste0(sim$scenario, "_", profile)
  sim
}

# Binomial thinning: each read kept with probability prop (scalar or one per
# sample). Thinned Poisson counts stay Poisson with the mean scaled by prop.
thin_counts <- function(counts, prop) {
  counts <- .check_counts(counts)
  if (!length(prop) %in% c(1L, ncol(counts)) || any(prop < 0 | prop > 1)) stop("bad prop")
  out <- matrix(stats::rbinom(length(counts), counts, rep(prop, each = nrow(counts))),
                nrow(counts), ncol(counts), dimnames = dimnames(counts))
  storage.mode(out) <- "integer"
  out
}

# --- size factors ------------------------------------------------------------

# Median-of-ratios. "poscounts" follows DESeq2: the reference is
# exp(sum(log positive counts) / M), and each sample's median runs over its
# positive counts only. Always normalised to geometric mean 1.
size_factors <- function(counts, method = c("ratio", "poscounts", "total")) {
  method <- match.arg(method)
  counts <- .check_counts(counts)
  if (method == "total") return(stats::setNames(.geo_norm(colSums(counts)), colnames(counts)))
  lc <- log(counts)
  if (method == "ratio") {
    keep <- rowSums(counts > 0) == ncol(counts)
    if (sum(keep) < 50L) {
      message("size_factors: ", sum(keep), " genes with all counts positive; using poscounts")
      method <- "poscounts"
    } else {
      ref <- rowMeans(lc[keep, , drop = FALSE])
      sf <- apply(lc[keep, , drop = FALSE] - ref, 2L, stats::median)
    }
  }
  if (method == "poscounts") {
    lp <- ifelse(counts > 0, lc, 0)
    ref <- rowSums(lp) / ncol(counts)
    ok <- rowSums(counts > 0) > 0
    sf <- vapply(seq_len(ncol(counts)), function(j) {
      k <- ok & counts[, j] > 0
      stats::median(lc[k, j] - ref[k])
    }, numeric(1))
  }
  stats::setNames(.geo_norm(exp(sf)), colnames(counts))
}

# --- transforms --------------------------------------------------------------

# Each returns list(expr, size_factors, noise_var, info): expr keeps every
# gene and is finite; noise_var is the Poisson noise variance per gene on the
# transformed scale at the plug-in mean, averaged over samples (NULL when not
# derived). Size factors can be supplied through `sf` (e.g. the true depth).
count_transforms <- list(

  # The package's current behaviour (prepare_expression(normalize =
  # "log1p_cpm")). Delta method: f'(y) = 1 / ((L_j/1e6 + y) ln 2).
  log1p_cpm = function(counts, noise = c("delta", "exact")) {
    noise <- match.arg(noise)
    counts <- .check_counts(counts)
    lib <- colSums(counts)
    lib[lib <= 0] <- 1
    cj <- lib / 1e6
    cpm <- sweep(counts, 2L, cj, "/")
    m <- rowMeans(cpm)
    nv <- if (noise == "delta") {
      rowMeans(outer(m, cj, function(m, c) (m / c) / (1 + m)^2)) / log(2)^2
    } else {
      rowMeans(.pois_var_exact(outer(m, cj), cj, function(y, c) log2(1 + y / c)))
    }
    .out(log2(1 + cpm), NULL, stats::setNames(nv, rownames(counts)),
         list(method = "log1p_cpm", noise = noise))
  },

  # log(y / s + c). Exact noise: Var log(Y / s_j + c) at Y ~ Poisson(s_j m_g)
  # by pmf sums; delta: (m / s_j) / (m + c)^2.
  shifted_log = function(counts, c = 1, noise = c("exact", "delta"), sf = NULL,
                         sf_method = "ratio") {
    noise <- match.arg(noise)
    counts <- .check_counts(counts)
    s <- .prep_sf(counts, sf, sf_method)
    u <- sweep(counts, 2L, s, "/")
    m <- rowMeans(u)
    nv <- if (noise == "delta") {
      rowMeans(outer(m, s, function(m, s) (m / s) / (m + c)^2))
    } else {
      rowMeans(.pois_var_exact(outer(m, s), s, function(y, s) log(y / s + c)))
    }
    .out(log(u + c), s, stats::setNames(nv, rownames(counts)),
         list(method = "shifted_log", c = c, noise = noise, sf_method = sf_method))
  },

  # NB variance-stabilising acosh with one global alpha. Delta method:
  # f'(u) = 1 / sqrt(u (1 + alpha u)), Var(u) = m / s_j, so 1 / (s_j (1 + alpha m)).
  acosh = function(counts, alpha = NULL, noise = c("delta", "exact"), sf = NULL,
                   sf_method = "ratio") {
    noise <- match.arg(noise)
    counts <- .check_counts(counts)
    s <- .prep_sf(counts, sf, sf_method)
    a <- if (is.null(alpha)) .estimate_alpha(counts, s) else alpha
    u <- sweep(counts, 2L, s, "/")
    m <- rowMeans(u)
    nv <- if (noise == "delta") {
      mean(1 / s) / (1 + a * m)
    } else {
      rowMeans(.pois_var_exact(outer(m, s), s,
                               function(y, s) acosh(2 * a * y / s + 1) / sqrt(a)))
    }
    .out(acosh(2 * a * u + 1) / sqrt(a), s, stats::setNames(nv, rownames(counts)),
         list(method = "acosh", alpha = a, noise = noise, sf_method = sf_method))
  },

  # Analytic Pearson residuals with mu_gj = rowSum_g s_j / sum(s), clipped at
  # +-sqrt(M). All-zero genes get residual 0.
  pearson = function(counts, alpha = NULL, sf = NULL, sf_method = "ratio") {
    counts <- .check_counts(counts)
    s <- .prep_sf(counts, sf, sf_method)
    a <- if (is.null(alpha)) .estimate_alpha(counts, s) else alpha
    if (identical(a, "gene")) a <- .nb_alpha(counts, s, "gene")
    mu <- outer(rowSums(counts), s / sum(s))
    z <- (counts - mu) / sqrt(mu + a * mu^2)
    z[mu == 0] <- 0
    clip <- sqrt(ncol(counts))
    z <- pmin(pmax(z, -clip), clip)
    dimnames(z) <- dimnames(counts)
    .out(z, s, NULL, list(method = "pearson", alpha = a, sf_method = sf_method))
  },

  # DESeq2 blind VST. Size factors are set in-house first, so DESeq2 does not
  # fail when every gene has a zero (sparse pseudobulk).
  vst = function(counts, sf = NULL, sf_method = "ratio") {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
      stop("count_transforms$vst needs the DESeq2 package", call. = FALSE)
    }
    counts <- .check_counts(counts)
    storage.mode(counts) <- "integer"
    s <- .prep_sf(counts, sf, sf_method)
    dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(
      counts, data.frame(row.names = colnames(counts), .dummy = rep(1, ncol(counts))), ~ 1))
    DESeq2::sizeFactors(dds) <- s
    fast <- nrow(counts) >= 1000L
    vsd <- suppressMessages(if (fast) DESeq2::vst(dds, blind = TRUE) else
      DESeq2::varianceStabilizingTransformation(dds, blind = TRUE))
    e <- as.matrix(SummarizedExperiment::assay(vsd))
    storage.mode(e) <- "double"
    dimnames(e) <- dimnames(counts)
    .out(e, s, NULL, list(method = "vst", fast = fast, sf_method = sf_method))
  }
)

# --- negative binomial residuals ----------------------------------------------

# Residuals of the null model y_gj ~ NB(mu_gj, alpha), mu_gj = rowSum_g s_j /
# sum(s). Unlike a log transform they standardise every observation by its
# own variance, so shallow samples do not carry a shared excess of noise.
# Pearson residuals stay on the linear scale; deviance and quantile residuals
# are close to normal at high counts, where they behave like a log.
# `alpha`: NULL (one global moment estimate), a number, a vector per gene, or
# "gene" (per-gene moment estimates, floored).
.nb_alpha <- function(counts, s, alpha, floor = 1e-3) {
  if (is.null(alpha)) return(.estimate_alpha(counts, s, floor))
  if (is.numeric(alpha)) return(alpha)
  u <- sweep(counts, 2L, s, "/")
  m <- rowMeans(u)
  a <- (.row_vars(u) - m * mean(1 / s)) / m^2
  a[!is.finite(a)] <- floor
  pmax(a, floor)
}

.nb_residuals <- function(counts, type, alpha = NULL, sf = NULL, sf_method = "ratio") {
  counts <- .check_counts(counts)
  s <- .prep_sf(counts, sf, sf_method)
  a <- .nb_alpha(counts, s, alpha)
  mu <- outer(rowSums(counts), s / sum(s))
  y <- counts
  if (type == "deviance") {
    ylog <- ifelse(y > 0, y * log(y / mu), 0)
    d2 <- 2 * (ylog - (y + 1 / a) * log((1 + a * y) / (1 + a * mu)))
    z <- sign(y - mu) * sqrt(pmax(d2, 0))
  } else {
    size <- 1 / a
    lo <- stats::pnbinom(y - 1, size = size, mu = mu)
    hi <- stats::pnbinom(y, size = size, mu = mu)
    # "rqr" draws within the probability mass of the observed count, which
    # makes the residual exactly normal under the model; "midq" takes the
    # middle of it and is deterministic
    w <- if (type == "rqr") stats::runif(length(y)) else 0.5
    z <- stats::qnorm(pmin(pmax(lo + w * (hi - lo), 1e-12), 1 - 1e-12))
  }
  z <- matrix(z, nrow(y), ncol(y), dimnames = dimnames(counts))
  z[mu == 0] <- 0
  .out(z, s, NULL, list(method = type, alpha = a, sf_method = sf_method))
}

count_transforms$deviance <- function(counts, ...) .nb_residuals(counts, "deviance", ...)
count_transforms$rqr <- function(counts, ...) .nb_residuals(counts, "rqr", ...)
count_transforms$midq <- function(counts, ...) .nb_residuals(counts, "midq", ...)

# --- reliability and correlation ---------------------------------------------

# Share of a gene's transformed-scale variance that is not Poisson noise.
gene_reliability <- function(expr, noise_var) {
  if (is.null(noise_var)) stop("noise_var is NULL for this transform")
  v <- .row_vars(expr)
  rho <- 1 - noise_var / v
  rho[!is.finite(rho)] <- 0
  pmin(pmax(rho, 0), 1)
}

# N x N estimate of the latent correlation. `method`: a count_transforms name
# (Pearson correlation of the transformed rows), "<transform>_deatt"
# (disattenuated by sqrt(rho_g rho_h), rho floored at min_rel), or
# "pln_moment" (Poisson-lognormal moments on u = y / s). `...` goes to the
# transform (pln_moment takes sf and sf_method). Genes with zero variance, or
# with a non-positive latent variance under pln_moment, get NA rows.
# `c` is a formal only so that `c = 0.5` is not partially matched to `counts`.
count_cor <- function(counts, method, min_rel = 0.05, c = NULL, ...) {
  args <- list(...)
  if (!is.null(c)) args$c <- c
  counts <- .check_counts(counts)
  g <- rownames(counts)
  clip <- function(R) {
    R <- pmin(pmax(R, -1), 1)
    diag(R) <- ifelse(is.na(diag(R)), NA_real_, 1)
    dimnames(R) <- list(g, g)
    R
  }
  if (method == "pln_moment") return(clip(do.call(.pln_moment_cor, c(list(counts), args))))
  deatt <- grepl("_deatt$", method)
  base <- sub("_deatt$", "", method)
  if (!base %in% names(count_transforms)) stop("unknown method: ", method)
  tr <- do.call(count_transforms[[base]], c(list(counts), args))
  R <- suppressWarnings(stats::cor(t(tr$expr)))
  if (deatt) {
    if (is.null(tr$noise_var)) stop(base, " has no noise_var to disattenuate with")
    rho <- pmax(gene_reliability(tr$expr, tr$noise_var), min_rel)
    R <- R / sqrt(outer(rho, rho))
  }
  clip(R)
}

# Sigma_gh = log(1 + cov(u_g, u_h) / (m_g m_h)); on the diagonal the Poisson
# part m_g mean(1 / s) is removed from var(u_g) first. Off-diagonal log
# arguments <= 0 give covariance 0; a diagonal with log argument <= 1 (no
# latent variance left) gives NA, and NA correlations for that gene.
.pln_moment_cor <- function(counts, sf = NULL, sf_method = "ratio") {
  s <- .prep_sf(counts, sf, sf_method)
  u <- sweep(counts, 2L, s, "/")
  m <- rowMeans(u)
  C <- stats::cov(t(u))
  A <- 1 + C / outer(m, m)
  S <- ifelse(is.finite(A) & A > 0, log(A), 0)
  d <- 1 + (diag(C) - m * mean(1 / s)) / m^2
  d <- ifelse(is.finite(d) & d > 1, log(pmax(d, 1)), NA_real_)
  S / sqrt(outer(d, d))
}
