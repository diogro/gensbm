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
#' @param group Optional condition of each sample. The test is then run
#'   within each condition, around that condition's own gene levels, and the
#'   table has one row per gene and condition, with a `group` column. Use it
#'   to see which genes each condition can detect before comparing
#'   conditions.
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
gene_reliability <- function(counts, size_factors = NULL, dispersion = NULL, group = NULL) {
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
  gene <- if (!is.null(rownames(counts))) rownames(counts) else paste0("G", seq_len(nrow(counts)))
  one <- function(cnt, s) {
    alpha <- if (is.null(dispersion)) {
      .nb_global_dispersion(if (is_sp) as.matrix(cnt) else cnt, s)
    } else {
      dispersion
    }
    data.frame(gene = gene, .count_reliability(cnt, s, alpha), stringsAsFactors = FALSE)
  }
  if (is.null(group)) return(one(counts, s))
  if (length(group) != M || anyNA(group)) {
    stop("group must have one value per sample, with none missing", call. = FALSE)
  }
  group <- as.character(group)
  out <- lapply(unique(group), function(g) {
    j <- which(group == g)
    if (length(j) < 3L) {
      stop(sprintf("group '%s' has %d samples; at least 3 are required", g, length(j)),
           call. = FALSE)
    }
    data.frame(group = g, one(counts[, j, drop = FALSE], s[j]), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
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

# The noise filter. .noise_filter_keep() says which genes of a
# .count_reliability() table pass. .noise_filter() adds the report of what
# was dropped and why: a message, or a warning when more than half of the
# genes go. Both carry class "gensbm_noise_filter". `what` names the data in
# the report.
.noise_filter_keep <- function(reliability, max_noise_padj = NULL, min_reliability = NULL) {
  ok <- rep(TRUE, nrow(reliability))
  if (!is.null(max_noise_padj)) ok <- ok & !is.na(reliability$padj) & reliability$padj <= max_noise_padj
  if (!is.null(min_reliability)) ok <- ok & reliability$reliability >= min_reliability
  ok
}

.noise_filter_rule <- function(max_noise_padj, min_reliability) {
  list(rule = paste(c(if (!is.null(max_noise_padj)) sprintf("FDR %g", max_noise_padj),
                      if (!is.null(min_reliability)) sprintf("reliability below %g", min_reliability)),
                    collapse = ", "),
       off = paste(c(if (!is.null(max_noise_padj)) "max_noise_padj = NULL",
                     if (!is.null(min_reliability)) "min_reliability = NULL"),
                   collapse = " and "))
}

# Signal a noise-filter report: a warning when `loud`, a message otherwise.
.noise_filter_signal <- function(txt, loud) {
  if (loud) {
    warning(structure(class = c("gensbm_noise_filter", "warning", "condition"),
                      list(message = txt, call = NULL)))
  } else {
    message(structure(class = c("gensbm_noise_filter", "message", "condition"),
                      list(message = paste0(txt, "\n"), call = NULL)))
  }
}

.noise_filter <- function(reliability, max_noise_padj = NULL, min_reliability = NULL, what = NULL) {
  n <- nrow(reliability)
  if (is.null(max_noise_padj) && is.null(min_reliability)) return(rep(TRUE, n))
  ok <- .noise_filter_keep(reliability, max_noise_padj, min_reliability)
  where <- if (is.null(what)) "" else sprintf(" in %s", what)
  if (!any(ok)) {
    stop(sprintf("No gene%s shows variation beyond counting noise (max_noise_padj, min_reliability)",
                 where), call. = FALSE)
  }
  n_drop <- sum(!ok)
  if (n_drop == 0L) return(ok)
  r <- .noise_filter_rule(max_noise_padj, min_reliability)
  txt <- sprintf(paste0(
    "%d of %d genes dropped%s: their variation between samples is no more than counting noise ",
    "explains (%s), so they carry no recoverable co-expression. Dropped genes have a median of ",
    "%.2g counts per sample, kept genes %.2g. Set %s to keep them."),
    n_drop, n, where, r$rule, stats::median(reliability$mean[!ok]),
    stats::median(reliability$mean[ok]), r$off)
  .noise_filter_signal(txt, n_drop > n / 2)
  ok
}

# Report of a noise filter applied separately to several groups (cell types).
# `n_in`, `n_kept`: named integer vectors, one entry per group. Groups left
# with no gene are named as removed.
.noise_filter_report_groups <- function(n_in, n_kept, max_noise_padj, min_reliability,
                                        unit = "cell type") {
  if (all(n_kept == n_in)) return(invisible(NULL))
  r <- .noise_filter_rule(max_noise_padj, min_reliability)
  half <- n_kept > 0L & (n_in - n_kept) > n_in / 2
  none <- n_kept == 0L
  txt <- sprintf(paste0(
    "Genes whose variation between samples is no more than counting noise explains (%s) were ",
    "dropped within each %s: they carry no recoverable co-expression there. Genes kept: %s."),
    r$rule, unit,
    paste(sprintf("%s %d of %d", names(n_in), n_kept, n_in)[!none], collapse = ", "))
  if (any(half)) {
    txt <- paste0(txt, sprintf(" More than half were dropped in: %s.",
                               paste(names(n_in)[half], collapse = ", ")))
  }
  if (any(none)) {
    txt <- paste0(txt, sprintf(" No gene passed in: %s; removed from the per-%s matrices.",
                               paste(names(n_in)[none], collapse = ", "), unit))
  }
  txt <- paste0(txt, sprintf(" Set %s to keep every gene.", r$off))
  .noise_filter_signal(txt, any(half) || any(none))
}

#' Thin counts to the same depth in every condition
#'
#' A shallower condition has more counting noise, so weaker correlations and
#' lower modularity with no change in biology. Tests that compare the
#' co-expression of conditions then report differences that are only depth
#' (see [differential_modularity()]). `match_depth()` removes reads at
#' random from the deeper conditions until every condition has the same
#' distribution of depths.
#'
#' Depth is the size factor. Within each condition the samples are ranked by
#' depth, and the sample at each rank is thinned to the smallest depth found
#' at that rank among the conditions (by quantile, when the conditions have
#' different numbers of samples). Each read of a thinned sample is kept with
#' the same probability, which keeps Poisson counts Poisson and leaves
#' relative expression unchanged. The shallowest samples are not changed.
#'
#' Reads are discarded, so fewer genes will be told from counting noise
#' afterwards. That is the cost of a comparison that depth does not drive.
#' Thin before normalizing, and normalize each condition from the thinned
#' counts.
#'
#' @param counts Matrix (`genes x samples`) or sparse `Matrix` of integer
#'   read counts, with every counted gene.
#' @param group Condition of each sample.
#' @param size_factors Optional size factors, one per sample, comparable
#'   between conditions. By default [estimate_size_factors()] on `counts`.
#'   Conditions with very different composition (distinct cell types) may
#'   be better served by total counts: `colSums(counts)`.
#' @param seed Optional integer seed for the thinning. The state of the
#'   random number generator is restored afterwards.
#' @return A list with `counts`, the thinned counts, and `samples`, a data
#'   frame with one row per sample (`sample`, `group`, `size_factor`, and
#'   `keep`, the probability with which each read was kept). A message of
#'   class `"gensbm_depth_match"` reports the share of reads kept in each
#'   condition.
#' @seealso [aggregate_pseudobulk()], which can do this for cell types
#'   (`match_depth = TRUE`).
#' @export
#' @examples
#' set.seed(1)
#' cond <- rep(c("a", "b"), each = 20)
#' depth <- exp(rnorm(40, 0, 0.3)) * ifelse(cond == "b", 0.25, 1)
#' counts <- matrix(rpois(200 * 40, outer(rep(20, 200), depth)), 200, 40)
#' thinned <- match_depth(counts, cond, seed = 1)
#' tapply(colSums(thinned$counts), cond, median)
match_depth <- function(counts, group, size_factors = NULL, seed = NULL) {
  is_sp <- inherits(counts, "Matrix")
  if (is_sp) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is required for sparse Matrix inputs", call. = FALSE)
    }
    trip <- Matrix::summary(counts)
    vals <- trip$x
  } else {
    counts <- as.matrix(counts)
    vals <- counts
  }
  .check_count_matrix(counts)
  if (any(vals != round(vals))) {
    stop("counts must be integer read counts: thinning removes whole reads", call. = FALSE)
  }
  M <- ncol(counts)
  if (length(group) != M || anyNA(group)) {
    stop("group must have one value per sample, with none missing", call. = FALSE)
  }
  group <- as.character(group)
  groups <- unique(group)
  if (length(groups) < 2L) stop("group must have at least 2 conditions", call. = FALSE)
  if (is.null(size_factors)) {
    size_factors <- estimate_size_factors(counts)
  } else if (!is.numeric(size_factors) || length(size_factors) != M ||
             any(!is.finite(size_factors) | size_factors <= 0)) {
    stop("size_factors must be positive numbers, one per sample", call. = FALSE)
  }
  s <- as.numeric(size_factors)

  # each sample's quantile position within its condition, and the smallest
  # depth at that position among the conditions
  q <- numeric(M)
  for (g in groups) {
    j <- which(group == g)
    q[j] <- if (length(j) == 1L) 0.5 else (rank(s[j], ties.method = "first") - 1) / (length(j) - 1)
  }
  target <- rep(Inf, M)
  for (g in groups) {
    target <- pmin(target, stats::quantile(s[group == g], q, names = FALSE, type = 7))
  }
  keep <- pmin(1, target / s)

  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
      assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  if (is_sp) {
    x <- as.numeric(stats::rbinom(length(vals), vals, keep[trip$j]))
    nz <- x > 0
    counts <- Matrix::sparseMatrix(i = trip$i[nz], j = trip$j[nz], x = x[nz],
                                   dims = dim(counts), dimnames = dimnames(counts))
  } else {
    dn <- dimnames(counts)
    counts <- matrix(as.numeric(stats::rbinom(length(counts), counts, rep(keep, each = nrow(counts)))),
                     nrow(counts), M, dimnames = dn)
  }
  nm <- if (!is.null(colnames(counts))) colnames(counts) else paste0("S", seq_len(M))
  info <- data.frame(sample = nm, group = group, size_factor = s, keep = keep,
                     stringsAsFactors = FALSE)
  share <- vapply(groups, function(g) sum((s * keep)[group == g]) / sum(s[group == g]), numeric(1))
  message(structure(class = c("gensbm_depth_match", "message", "condition"), list(
    message = sprintf(paste0(
      "Counts thinned to the same depth in every condition, so that depth does not drive ",
      "differences between them. Reads kept: %s.\n"),
      paste(sprintf("%s %.0f%%", groups, 100 * share), collapse = ", ")), call = NULL)))
  list(counts = counts, samples = info)
}
