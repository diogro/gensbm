# Count data: size factors and negative binomial deviance residuals.
#
# Counts are modelled as y_gj ~ Poisson(s_j exp(eta_gj)): s_j is the depth of
# sample j and eta_gj the latent log expression whose covariance the network
# and module models describe. Biological variation is signal, so the only
# noise is the counting noise, and it is larger in shallow samples and in
# low-count genes. A log transform leaves that unequal noise in the data, and
# with unequal depths the estimators read it as shared structure (modules
# that track depth, also on pure noise). Deviance residuals divide every
# observation by its own standard deviation. At high counts they behave like
# a log. See tools/calibration/calib-count-transform.R.

.check_count_matrix <- function(mat, what = "counts") {
  rng <- range(mat)
  if (!all(is.finite(rng)) || rng[1L] < 0) {
    stop(sprintf("%s must be non-negative, finite counts", what), call. = FALSE)
  }
  invisible(TRUE)
}

#' Size factors of a count matrix
#'
#' Estimates the relative sequencing depth of each sample by the median of
#' ratios (Anders and Huber 2010): each sample's counts are divided by the
#' genes' geometric means, and the size factor is the median of those ratios.
#' Unlike the total count it is not driven by a few highly expressed genes.
#'
#' Estimate size factors from every gene that was counted, before choosing
#' the genes to analyse. Genes of one co-expression module rise and fall
#' together, and size factors estimated from them alone absorb part of that
#' signal.
#'
#' @param counts Count matrix (`genes x samples`) or sparse `Matrix`.
#' @param method One of:
#'   - `"auto"` (default): `"ratio"` when at least 50 genes have a positive
#'     count in every sample, otherwise `"poscounts"`.
#'   - `"ratio"`: geometric means over the genes with a positive count in
#'     every sample.
#'   - `"poscounts"`: geometric means over the positive counts of each gene,
#'     and each sample's median over its positive counts. For sparse data
#'     such as pseudobulk of rare cell types.
#'   - `"total"`: total counts.
#' @return A numeric vector with one size factor per sample, scaled to a
#'   geometric mean of 1, with the method used in attribute `"method"`.
#' @references Anders S, Huber W (2010). Differential expression analysis for
#'   sequence count data. *Genome Biology* 11:R106.
#' @export
#' @examples
#' set.seed(1)
#' depth <- c(0.5, 1, 2, 4)
#' counts <- matrix(rpois(200 * 4, rep(depth, each = 200) * 50), 200, 4)
#' estimate_size_factors(counts)
estimate_size_factors <- function(counts, method = c("auto", "ratio", "poscounts", "total")) {
  method <- match.arg(method)
  is_sp <- inherits(counts, "Matrix")
  if (is_sp) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is required for sparse Matrix inputs", call. = FALSE)
    }
  } else {
    counts <- as.matrix(counts)
  }
  .check_count_matrix(counts)
  M <- ncol(counts)
  r_sums <- if (is_sp) Matrix::rowSums else rowSums
  c_sums <- if (is_sp) Matrix::colSums else colSums
  finish <- function(s, method) {
    if (any(!is.finite(s) | s <= 0)) {
      stop("Size factors could not be estimated: at least one sample has no usable counts",
           call. = FALSE)
    }
    s <- s / exp(mean(log(s)))
    names(s) <- colnames(counts)
    attr(s, "method") <- method
    s
  }
  if (method == "total") return(finish(as.numeric(c_sums(counts)), "total"))

  n_pos <- r_sums(counts > 0)
  all_pos <- n_pos == M
  if (method == "auto") method <- if (sum(all_pos) >= 50L) "ratio" else "poscounts"
  if (method == "ratio") {
    if (!any(all_pos)) {
      stop("method = 'ratio' needs genes with a positive count in every sample; use 'poscounts'",
           call. = FALSE)
    }
    lc <- log(as.matrix(counts[all_pos, , drop = FALSE]))
    return(finish(exp(apply(lc - rowMeans(lc), 2L, stats::median)), "ratio"))
  }
  # poscounts: the reference of a gene is its sum of log positive counts
  # divided by the number of samples (as in DESeq2), and a sample's median is
  # taken over its positive counts.
  if (is_sp) {
    # the non-zero entries as (gene, sample, count) triplets
    nz <- Matrix::summary(counts)
    nz <- nz[nz$x > 0, , drop = FALSE]
    lx <- log(nz$x)
    ref <- numeric(nrow(counts))
    rs <- rowsum(lx, nz$i)
    ref[as.integer(rownames(rs))] <- rs[, 1L] / M
    s <- rep(NA_real_, M)
    med <- vapply(split(lx - ref[nz$i], nz$j), stats::median, numeric(1))
    s[as.integer(names(med))] <- exp(med)
  } else {
    pos <- counts > 0
    lc <- log(counts)
    lc[!pos] <- 0
    ref <- rowSums(lc) / M
    s <- vapply(seq_len(M), function(j) {
      k <- pos[, j]
      if (!any(k)) return(NA_real_)
      exp(stats::median(lc[k, j] - ref[k]))
    }, numeric(1))
  }
  finish(s, "poscounts")
}

# One negative binomial dispersion for all genes, by moments on y / s: the
# median, over the better-expressed half of the genes, of the variance in
# excess of the Poisson part, per squared mean. Per-gene dispersions did not
# improve module or edge recovery in the calibration runs, and a single value
# has nothing to overfit.
.nb_global_dispersion <- function(counts, s, floor = 1e-3) {
  u <- sweep(counts, 2L, s, "/")
  m <- rowMeans(u)
  v <- rowSums((u - m)^2) / (ncol(u) - 1L)
  well <- m > 0 & m >= stats::median(m[m > 0])
  if (!any(well)) return(floor)
  max(stats::median((v[well] - m[well] * mean(1 / s)) / m[well]^2), floor)
}

# Deviance residuals of y_gj ~ NB(mu_gj, alpha) with mu_gj = total_g s_j /
# sum(s), the fitted mean of a gene with no sample effects. Rows with no
# counts get 0.
.nb_deviance_residuals <- function(counts, s, alpha) {
  mu <- outer(rowSums(counts), s / sum(s))
  ylog <- counts * log(counts / mu)
  ylog[counts == 0] <- 0
  d2 <- 2 * (ylog - (counts + 1 / alpha) * log((1 + alpha * counts) / (1 + alpha * mu)))
  z <- sign(counts - mu) * sqrt(pmax(d2, 0))
  z[mu == 0] <- 0
  dimnames(z) <- dimnames(counts)
  z
}

# Counts to deviance residuals. `size_factors` must come from every counted
# gene, also when `counts` holds only the genes kept for analysis.
.deviance_transform <- function(counts, size_factors, dispersion = NULL) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  .check_count_matrix(counts)
  if (length(size_factors) != ncol(counts)) {
    stop("size_factors must have one value per sample", call. = FALSE)
  }
  s <- as.numeric(size_factors)
  if (is.null(dispersion)) dispersion <- .nb_global_dispersion(counts, s)
  list(expr = .nb_deviance_residuals(counts, s, dispersion), dispersion = dispersion)
}
