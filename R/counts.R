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

#' How much of each gene's variation is not counting noise
#'
#' Counts vary between samples for two reasons: the expression of the gene
#' differs (the signal that networks and modules describe) and reads are
#' sampled (counting noise). For a low-count gene, or in shallow samples,
#' counting noise can be nearly all of the variation. Such a gene has no
#' recoverable co-expression: its correlations with other genes are shrunk
#' towards zero by the square root of its reliability.
#'
#' Counts are modelled as Poisson around `size factor x gene level x
#' exp(biological effect)`, so a gene's variance is `mu + bio_cv2 * mu^2`.
#' `bio_cv2` is estimated by moments, and tested against zero with the score
#' test for overdispersion (Dean and Lawless 1989). `reliability` is the
#' share of the gene's variance that is biological on the scale of the
#' deviance residuals (`prepare_expression(normalize = "deviance")`), where
#' every observation is weighted by its own variance.
#'
#' The test takes the size factors as exact. An error of 1% in the size
#' factors is itself variation beyond Poisson, visible in genes with
#' thousands of counts, so a high-count gene can pass the test with no
#' biological variation at all. Use the test to drop genes that are mostly
#' counting noise, not as evidence that a high-count gene varies.
#'
#' @param counts Count matrix (`genes x samples`) or sparse `Matrix` of read
#'   counts at their real depth.
#' @param size_factors Optional size factors, one per sample. By default they
#'   are estimated from `counts` with [estimate_size_factors()], so `counts`
#'   should then hold every counted gene.
#' @param dispersion Optional dispersion of the deviance residuals. By
#'   default it is estimated from `counts`.
#' @return A data frame with one row per gene:
#'   - `gene`
#'   - `mean`: mean count at size factor 1
#'   - `bio_cv2`: squared biological coefficient of variation (can be
#'     negative by chance when there is none)
#'   - `reliability`: biological share of the variance, between 0 and 1
#'   - `z`, `pvalue`, `padj`: one-sided test of `bio_cv2 > 0`, with
#'     Benjamini-Hochberg adjustment over the genes with counts
#' @references Dean C, Lawless JF (1989). Tests for detecting overdispersion
#'   in Poisson regression models. *JASA* 84:467-472.
#' @export
#' @examples
#' set.seed(1)
#' depth <- exp(rnorm(60, 0, 0.5))
#' level <- rep(c(2, 200), each = 50)
#' bio <- matrix(rnorm(100 * 60, 0, 0.3), 100, 60)
#' counts <- matrix(rpois(100 * 60, outer(level, depth) * exp(bio)), 100, 60)
#' rel <- gene_reliability(counts)
#' tapply(rel$reliability, level, median)
gene_reliability <- function(counts, size_factors = NULL, dispersion = NULL) {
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
  if (is.null(size_factors)) {
    size_factors <- estimate_size_factors(counts)
  } else if (!is.numeric(size_factors) || length(size_factors) != M ||
             any(!is.finite(size_factors) | size_factors <= 0)) {
    stop("size_factors must be positive numbers, one per sample", call. = FALSE)
  }
  s <- as.numeric(size_factors)
  if (is.null(dispersion)) {
    dispersion <- .nb_global_dispersion(if (is_sp) as.matrix(counts) else counts, s)
  }
  out <- .count_reliability(counts, s, dispersion)
  gene <- if (!is.null(rownames(counts))) rownames(counts) else paste0("G", seq_len(nrow(counts)))
  data.frame(gene = gene, out, stringsAsFactors = FALSE)
}

# Per-gene moments against the Poisson null with fitted means mu_gj =
# total_g p_j, p = s / sum(s). Under the null and given the total, a gene's
# counts are multinomial, so E sum_j (y - mu)^2 = total (1 - sum(p^2)). The
# excess over that is bio_cv2 * sum_j mu^2, and its null SD is about
# sqrt(2 sum_j mu^2): squared deviations are weighted by mu^2, so shallow
# samples and their skewed counts carry little weight. Reliability is taken
# on the deviance scale, where observation (g, j) has weight
# 1 / (mu + alpha mu^2): signal bio_cv2 mu / (1 + alpha mu) against noise
# 1 / (1 + alpha mu), averaged over samples. Only vectors of length N and M
# are formed, so sparse counts stay sparse.
.count_reliability <- function(counts, s, alpha) {
  is_sp <- inherits(counts, "Matrix")
  r_sums <- if (is_sp) Matrix::rowSums else rowSums
  N <- nrow(counts)
  p <- s / sum(s)
  tot <- as.numeric(r_sums(counts))
  sum_y2 <- as.numeric(r_sums(counts^2))
  cross <- as.numeric(counts %*% p)
  sp2 <- sum(p^2)
  ss <- sum_y2 - 2 * tot * cross + tot^2 * sp2
  excess <- ss - tot * (1 - sp2)
  sum_mu2 <- tot^2 * sp2
  has <- tot > 0
  bio_cv2 <- z <- rep(NA_real_, N)
  bio_cv2[has] <- excess[has] / sum_mu2[has]
  z[has] <- excess[has] / sqrt(2 * sum_mu2[has])
  sig <- noise <- numeric(N)
  for (pj in p) {
    mu <- tot * pj
    sig <- sig + mu / (1 + alpha * mu)
    noise <- noise + 1 / (1 + alpha * mu)
  }
  phi <- pmax(bio_cv2, 0)
  reliability <- ifelse(has, phi * sig / (phi * sig + noise), 0)
  pvalue <- stats::pnorm(z, lower.tail = FALSE)
  data.frame(mean = tot / sum(s), bio_cv2 = bio_cv2, reliability = reliability,
             z = z, pvalue = pvalue, padj = stats::p.adjust(pvalue, method = "BH"))
}

# Which genes of a .count_reliability() table pass the noise filter, with the
# report of what was dropped and why: a message, or a warning when more than
# half of the genes go. Both carry class "gensbm_noise_filter". `what` names
# the data in the report (e.g. a cell type).
.noise_filter <- function(reliability, max_noise_padj = NULL, min_reliability = NULL, what = NULL) {
  n <- nrow(reliability)
  ok <- rep(TRUE, n)
  if (is.null(max_noise_padj) && is.null(min_reliability)) return(ok)
  if (!is.null(max_noise_padj)) ok <- ok & !is.na(reliability$padj) & reliability$padj <= max_noise_padj
  if (!is.null(min_reliability)) ok <- ok & reliability$reliability >= min_reliability
  where <- if (is.null(what)) "" else sprintf(" in %s", what)
  if (!any(ok)) {
    stop(sprintf("No gene%s shows variation beyond counting noise (max_noise_padj, min_reliability)",
                 where), call. = FALSE)
  }
  n_drop <- sum(!ok)
  if (n_drop == 0L) return(ok)
  rule <- c(if (!is.null(max_noise_padj)) sprintf("FDR %g", max_noise_padj),
            if (!is.null(min_reliability)) sprintf("reliability below %g", min_reliability))
  off <- c(if (!is.null(max_noise_padj)) "max_noise_padj = NULL",
           if (!is.null(min_reliability)) "min_reliability = NULL")
  txt <- sprintf(paste0(
    "%d of %d genes dropped%s: their variation between samples is no more than counting noise ",
    "explains (%s), so they carry no recoverable co-expression. Dropped genes have a median of ",
    "%.2g counts per sample, kept genes %.2g. Set %s to keep them."),
    n_drop, n, where, paste(rule, collapse = ", "), stats::median(reliability$mean[!ok]),
    stats::median(reliability$mean[ok]), paste(off, collapse = " and "))
  if (n_drop > n / 2) {
    warning(structure(class = c("gensbm_noise_filter", "warning", "condition"),
                      list(message = txt, call = NULL)))
  } else {
    message(structure(class = c("gensbm_noise_filter", "message", "condition"),
                      list(message = paste0(txt, "\n"), call = NULL)))
  }
  ok
}
