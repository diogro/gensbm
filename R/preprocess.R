#' Exact QR fixed-effects projection for Gaussian network reconstruction
#'
#' Projects an `N x M` gene-expression matrix onto an orthonormal basis `Q` of
#' the orthogonal complement of the `M x p` design matrix `X`, producing an
#' `N x (M - r)` matrix `Z = expr %*% Q` whose columns are exact i.i.d. draws
#' with exact residual degrees of freedom `df_resid = M - r`.
#'
#' @param expr Numeric `N x M` matrix (genes x samples), a
#'   `SummarizedExperiment` (including `DESeqTransform`), or a `DGEList`.
#' @param design A model formula (evaluated against `col_data`) or `M x p`
#'   numeric design matrix.
#' @param col_data Optional `data.frame` of sample metadata when `design` is a
#'   formula. Extracted automatically from `SummarizedExperiment` or `DGEList`
#'   when omitted.
#' @param assay Optional assay name or index when `expr` is a
#'   `SummarizedExperiment`.
#' @param transform Residual scaling/transformation: `"zscore"` (default,
#'   scales each gene's projected residuals to unit residual variance),
#'   `"nonparanormal"` (rank-Gaussian copula applied to each gene *before*
#'   projection, then scaled like `"zscore"`), or `"none"` (raw projected
#'   residuals). Residuals are never re-centred after projection: they already
#'   have zero mean when the design contains an intercept, and re-centring the
#'   rotated coordinates `Z` would make results depend on the arbitrary choice
#'   of basis `Q`.
#' @return An S3 object of class `"gensbm_projection"` containing
#'   `residuals`, `raw_residuals`, `beta`, `resid_var`, `r2_fixed`, `df_resid`,
#'   `rank`, `Q`, `design_matrix`, and `transform`.
#' @export
#' @examples
#' set.seed(1)
#' M <- 24
#' meta <- data.frame(batch = factor(rep(c("A", "B"), each = M / 2)))
#' X <- model.matrix(~ batch, data = meta)
#' expr <- matrix(rnorm(10 * M), nrow = 10, ncol = M) +
#'   matrix(rnorm(10, 0, 2), 10, 1) %*% t(X[, 2, drop = FALSE])
#' proj <- project_fixed_effects(expr, ~ batch, col_data = meta)
#' proj
project_fixed_effects <- function(expr, design, col_data = NULL, assay = NULL,
                                  transform = c("zscore", "nonparanormal", "none")) {
  transform <- match.arg(transform)
  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  M <- ncol(mat)
  N <- nrow(mat)

  X <- .build_design_matrix(design, col_data, M)
  qr_x <- qr(X)
  r <- qr_x$rank
  if (r >= M) {
    stop(sprintf("Design rank (%d) must be strictly less than ncol(expr) (%d)", r, M),
         call. = FALSE)
  }

  Q_full <- qr.Q(qr_x, complete = TRUE)
  Q <- Q_full[, (r + 1L):M, drop = FALSE]
  df_resid <- M - r

  Z_raw <- mat %*% Q
  beta <- t(qr.coef(qr_x, t(mat)))
  if (!is.matrix(beta)) {
    beta <- matrix(beta, nrow = N, ncol = ncol(X))
  }
  rownames(beta) <- rownames(mat)
  colnames(beta) <- colnames(X)

  rss <- rowSums(Z_raw^2)
  resid_var <- rss / df_resid
  tot_ss <- rowSums((mat - rowMeans(mat))^2)
  r2_fixed <- ifelse(tot_ss > 0, pmax(0, 1 - rss / tot_ss), 0)

  # Rank transforms act on samples, so they are applied before projection.
  # Scaling after projection uses the exact residual df and no re-centring,
  # which keeps Z %*% t(Z) (and hence every downstream estimate) invariant to
  # the choice of orthonormal basis Q.
  Z <- if (transform == "nonparanormal") {
    .transform_rows(mat, transform = "nonparanormal") %*% Q
  } else {
    Z_raw
  }
  if (transform != "none") Z <- .scale_rows_known_mean(Z, df_resid)
  rownames(Z) <- rownames(mat)
  rownames(Z_raw) <- rownames(mat)

  structure(
    list(
      residuals = Z,
      raw_residuals = Z_raw,
      beta = beta,
      resid_var = resid_var,
      r2_fixed = r2_fixed,
      df_resid = df_resid,
      rank = r,
      Q = Q,
      design_matrix = X,
      transform = transform
    ),
    class = "gensbm_projection"
  )
}

#' @noRd
#' @export
print.gensbm_projection <- function(x, ...) {
  cat(sprintf(
    "<gensbm_projection: %d genes, %d samples -> %d orthogonal df (rank %d removed, transform = '%s')>\n",
    nrow(x$residuals), nrow(x$design_matrix), x$df_resid, x$rank, x$transform
  ))
  cat(sprintf(
    "  median R^2 explained by fixed effects: %.3f\n",
    stats::median(x$r2_fixed)
  ))
  invisible(x)
}

#' Design-aware gene filtering via residual variance and nested-model ANOVA
#'
#' @param expr Numeric `N x M` expression matrix, a `SummarizedExperiment`, or
#'   a `DGEList`.
#' @param col_data Sample metadata `data.frame` (required if `nuisance` or
#'   `signal` is a formula; extracted automatically from Bioconductor
#'   containers when omitted).
#' @param nuisance Optional nuisance formula or matrix (defaults to intercept-only).
#' @param signal Optional signal formula or matrix tested beyond `nuisance` via
#'   an exact vectorized F-test.
#' @param assay Optional assay name or index when `expr` is a
#'   `SummarizedExperiment`.
#' @param min_var Minimum residual variance after projecting out `nuisance`.
#' @param max_padj Maximum Benjamini-Hochberg adjusted p-value (only applied
#'   when `signal` is provided).
#' @param top_n Optional cap on retained genes (ranked by F-statistic if
#'   `signal` is given, otherwise by residual variance).
#' @return List with filtered `expr` matrix, `stats` data.frame, and logical
#'   `keep` vector.
#' @export
#' @examples
#' set.seed(1)
#' expr <- matrix(rnorm(30 * 12), nrow = 30, ncol = 12)
#' flt <- filter_expression_genes(expr, top_n = 10L)
#' dim(flt$expr)
filter_expression_genes <- function(expr, col_data = NULL,
                                    nuisance = NULL, signal = NULL,
                                    assay = NULL,
                                    min_var = 0, max_padj = 1, top_n = NULL) {
  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  col_data <- inp$col_data
  N <- nrow(mat)
  M <- ncol(mat)

  X_nuis <- if (is.null(nuisance)) {
    matrix(1, nrow = M, ncol = 1L)
  } else {
    .build_design_matrix(nuisance, col_data, M)
  }
  qr_nuis <- qr(X_nuis)
  r_nuis <- qr_nuis$rank
  if (r_nuis >= M) {
    stop("Nuisance design leaves zero residual degrees of freedom", call. = FALSE)
  }
  Q_nuis <- qr.Q(qr_nuis, complete = TRUE)[, (r_nuis + 1L):M, drop = FALSE]
  Z_nuis <- mat %*% Q_nuis
  rss_nuis <- rowSums(Z_nuis^2)
  df_nuis <- M - r_nuis
  var_nuis <- rss_nuis / df_nuis

  tot_ss <- rowSums((mat - rowMeans(mat))^2)
  r2_nuis <- ifelse(tot_ss > 0, pmax(0, 1 - rss_nuis / tot_ss), 0)

  gene_ids <- if (!is.null(rownames(mat))) rownames(mat) else paste0("G", seq_len(N))
  stats_df <- data.frame(
    gene = gene_ids,
    var_resid = var_nuis,
    r2_nuis = r2_nuis,
    stringsAsFactors = FALSE
  )

  has_signal <- !is.null(signal)
  if (has_signal) {
    X_sig <- .build_design_matrix(signal, col_data, M)
    X_full <- cbind(X_nuis, X_sig)
    qr_full <- qr(X_full)
    r_full <- qr_full$rank
    df1 <- r_full - r_nuis
    df2 <- M - r_full
    if (df1 <= 0L || df2 <= 0L) {
      stop(sprintf("Nested model test requires df1 > 0 and df2 > 0 (got df1 = %d, df2 = %d)",
                   df1, df2), call. = FALSE)
    }
    Q_full <- qr.Q(qr_full, complete = TRUE)[, (r_full + 1L):M, drop = FALSE]
    rss_full <- rowSums((mat %*% Q_full)^2)
    f_stat <- ((pmax(0, rss_nuis - rss_full)) / df1) / pmax(rss_full / df2, 1e-15)
    pval <- stats::pf(f_stat, df1, df2, lower.tail = FALSE)
    padj <- stats::p.adjust(pval, method = "BH")
    stats_df$F_stat <- f_stat
    stats_df$pvalue <- pval
    stats_df$padj <- padj
  }

  # Zero-variance genes are always dropped: they carry no co-expression signal
  # and break covariance shrinkage downstream.
  keep <- stats_df$var_resid >= min_var & stats_df$var_resid > 1e-12
  if (has_signal) {
    keep <- keep & !is.na(stats_df$padj) & (stats_df$padj <= max_padj)
  }

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    cand <- which(keep)
    if (length(cand) > top_n) {
      score <- if (has_signal) stats_df$F_stat[cand] else stats_df$var_resid[cand]
      chosen <- cand[order(score, decreasing = TRUE)[seq_len(top_n)]]
      keep <- rep(FALSE, N)
      keep[chosen] <- TRUE
    }
  }
  stats_df$keep <- keep

  list(
    expr = mat[keep, , drop = FALSE],
    stats = stats_df,
    keep = keep
  )
}
