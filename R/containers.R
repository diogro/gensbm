# Internal container extraction, design matrix, and row transformation helpers.

# Align a per-sample data.frame to `sample_names`. Rows are reordered by name
# when the row names are a permutation of the sample names; data frames with
# default, integer-like or no row names are assumed to already be in sample
# order.
# Named rows that do not match the samples are an error, never silently
# relabelled.
.align_metadata_to_samples <- function(df, sample_names, what = "col_data",
                                       on_mismatch = c("error", "relabel")) {
  on_mismatch <- match.arg(on_mismatch)
  if (is.null(df) || is.null(sample_names)) return(df)
  n <- length(sample_names)
  if (nrow(df) != n) {
    stop(sprintf("%s has %d rows, expected %d (one per sample)", what, nrow(df), n),
         call. = FALSE)
  }
  rn <- rownames(df)
  if (is.null(rn) || .row_names_info(df) < 0L) {
    rownames(df) <- sample_names
    return(df)
  }
  if (identical(rn, sample_names)) return(df)
  if (!anyDuplicated(rn) && setequal(rn, sample_names)) {
    return(df[sample_names, , drop = FALSE])
  }
  # Integer-like row names (e.g. left over from df[121:240, ]) carry no sample
  # identity; treat them like default row names.
  if (all(grepl("^[0-9]+$", rn))) {
    rownames(df) <- sample_names
    return(df)
  }
  if (on_mismatch == "relabel") {
    warning(sprintf(
      "rownames(%s) do not match the sample names; assuming rows are in sample order",
      what
    ), call. = FALSE)
    rownames(df) <- sample_names
    return(df)
  }
  stop(sprintf(
    "rownames(%s) do not match the sample names (e.g. '%s'); reorder or rename %s to match colnames(expr)",
    what, setdiff(rn, sample_names)[1L], what
  ), call. = FALSE)
}

.extract_expr_input <- function(expr, col_data = NULL, assay = NULL) {
  is_projected <- FALSE
  if (inherits(expr, "gensbm_dataset") ||
      inherits(expr, "expvar_expression_dataset")) {
    a_sel <- if (is.null(assay)) "projected" else as.character(assay)[1L]
    if (!(a_sel %in% c("projected", "vst", "residuals", "counts"))) {
      stop("assay for gensbm_dataset must be one of 'projected', 'vst', 'residuals', or 'counts'",
           call. = FALSE)
    }
    mat <- as.matrix(expr[[a_sel]])
    is_projected <- a_sel == "projected"
    if (a_sel != "projected" && is.null(col_data) && !is.null(expr$metadata)) {
      col_data <- as.data.frame(expr$metadata)
    }
  } else if (inherits(expr, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Package 'SummarizedExperiment' is required for SummarizedExperiment inputs",
           call. = FALSE)
    }
    anames <- SummarizedExperiment::assayNames(expr)
    if (is.null(assay)) {
      pref <- intersect(c("vst", "logcounts", "normcounts"), anames)
      assay_sel <- if (length(pref) > 0L) pref[1L] else 1L
    } else {
      .check_assay_name(assay, anames)
      assay_sel <- assay
    }
    mat <- as.matrix(SummarizedExperiment::assay(expr, assay_sel))
    if (is.null(col_data)) {
      cd <- SummarizedExperiment::colData(expr)
      if (!is.null(cd) && ncol(cd) > 0L) {
        col_data <- as.data.frame(cd)
      }
    }
  } else if (inherits(expr, "DGEList")) {
    mat <- as.matrix(expr$counts)
    if (is.null(col_data) && !is.null(expr$samples)) {
      col_data <- as.data.frame(expr$samples)
    }
  } else {
    mat <- if (is.data.frame(expr)) as.matrix(expr) else expr
  }

  if (!is.matrix(mat) || !is.numeric(mat) || nrow(mat) < 1L || ncol(mat) < 2L ||
      anyNA(mat) || any(!is.finite(mat))) {
    stop("expr must be a finite numeric matrix with at least 1 row (gene) and 2 columns (samples)",
         call. = FALSE)
  }
  storage.mode(mat) <- "double"
  if (is.data.frame(col_data) && nrow(col_data) == ncol(mat) &&
      !is.null(colnames(mat))) {
    col_data <- .align_metadata_to_samples(col_data, colnames(mat))
  }
  list(expr = mat, col_data = col_data,
       projected = is_projected)
}

.check_assay_name <- function(assay, anames) {
  if (is.character(assay) && length(assay) == 1L && !(assay %in% anames)) {
    stop(sprintf("assay '%s' not found; available assays: %s", assay,
                 if (length(anames) > 0L) paste(anames, collapse = ", ") else "(none)"),
         call. = FALSE)
  }
  invisible(TRUE)
}

# Gaussian network / DE models assume log-scale, normalized expression. Warn
# when the input looks like raw counts (all non-negative integers with a wide
# range), which is the usual sign that normalization was skipped.
.warn_if_count_like <- function(mat, fn) {
  if (length(mat) == 0L) return(invisible(FALSE))
  rng <- range(mat)
  if (rng[1L] >= 0 && rng[2L] > 50 && all(mat == round(mat))) {
    warning(sprintf(
      "%s(): expr looks like raw counts (non-negative integers up to %g). Gaussian models expect normalized log-scale expression; consider prepare_expression() or a VST / log-CPM transform first.",
      fn, rng[2L]
    ), call. = FALSE)
    return(invisible(TRUE))
  }
  invisible(FALSE)
}

# Genes with (numerically) zero residual variance carry no co-expression
# information and break covariance shrinkage; stop with an actionable message.
# `E` must be the unscaled residuals (scaling would inflate round-off).
.check_zero_variance_rows <- function(E, genes = rownames(E), what = "expr") {
  ss <- rowSums(E^2)
  bad <- !is.finite(ss) | ss <= 1e-20 * max(1, max(ss[is.finite(ss)], 0))
  if (any(bad)) {
    stop(sprintf(
      "%d gene(s) in %s have zero variance after nuisance projection (e.g. %s); remove them first, e.g. with filter_expression_genes()",
      sum(bad), what, paste(utils::head(genes[bad], 3L), collapse = ", ")
    ), call. = FALSE)
  }
  invisible(TRUE)
}

.build_design_matrix <- function(design, col_data, n_samples) {
  if (inherits(design, "formula")) {
    if (is.null(col_data) || !is.data.frame(col_data)) {
      stop("col_data must be a data.frame when design is a formula", call. = FALSE)
    }
    if (nrow(col_data) != n_samples) {
      stop(sprintf("col_data has %d rows, expected %d matching ncol(expr)",
                   nrow(col_data), n_samples), call. = FALSE)
    }
    vars <- intersect(all.vars(design), names(col_data))
    na_vars <- vars[vapply(vars, function(v) anyNA(col_data[[v]]), logical(1))]
    if (length(na_vars) > 0L) {
      stop(sprintf(
        "Design variable(s) with missing values in col_data: %s. Remove or impute those samples first.",
        paste(na_vars, collapse = ", ")
      ), call. = FALSE)
    }
    X <- stats::model.matrix(design, data = col_data)
    if (nrow(X) != n_samples) {
      stop(sprintf("Design matrix has %d rows, expected %d; check design variables for missing values",
                   nrow(X), n_samples), call. = FALSE)
    }
  } else {
    X <- as.matrix(design)
    if (!is.numeric(X) || nrow(X) != n_samples || anyNA(X) || any(!is.finite(X))) {
      stop(sprintf("design matrix must be finite numeric with %d rows matching ncol(expr)",
                   n_samples), call. = FALSE)
    }
    storage.mode(X) <- "double"
  }
  X
}

.scale_rows_known_mean <- function(Z, df) {
  sd_r <- sqrt(pmax(rowSums(Z^2) / max(1, df), 1e-24))
  Z / sd_r
}

# Map orthonormal-basis residuals back to sample space: R = Z %*% t(Q) is the
# canonical N x M residual matrix (it does not depend on the basis Q) with
# R %*% t(R) == Z %*% t(Z). Use it for estimators that treat columns as
# observations (shrinkage, partial correlations, eigengenes).
.sample_space <- function(Z, Q) {
  R <- Z %*% t(Q)
  dimnames(R) <- list(rownames(Z), NULL)
  R
}

# Residualize `mat` (genes x samples) on `design` and return every
# representation downstream estimators need:
#   Z      N x df scaled residuals in an orthonormal basis (exact likelihood)
#   R      N x M scaled residuals in sample space (shrinkage / pcor)
#   E      N x M unscaled, untransformed residuals in sample space
#          (eigengenes, variance ranking)
#   df     residual degrees of freedom
# With design = NULL an intercept-only design is used (rows are centred and
# one df is spent on the mean).
.residualize <- function(mat, design = NULL, col_data = NULL,
                         transform = c("zscore", "nonparanormal", "none")) {
  transform <- match.arg(transform)
  if (is.null(design)) design <- matrix(1, nrow = ncol(mat), ncol = 1L)
  proj <- project_fixed_effects(mat, design = design, col_data = col_data,
                                transform = transform)
  E <- .sample_space(proj$raw_residuals, proj$Q)
  colnames(E) <- colnames(mat)
  R <- .sample_space(proj$residuals, proj$Q)
  colnames(R) <- colnames(mat)
  list(Z = proj$residuals, R = R, E = E, df = proj$df_resid, proj = proj)
}

.transform_rows <- function(mat, transform = c("zscore", "nonparanormal", "none")) {
  transform <- match.arg(transform)
  M <- ncol(mat)
  N <- nrow(mat)
  if (transform == "zscore") {
    row_means <- rowMeans(mat)
    mat_c <- mat - row_means
    row_sd <- sqrt(pmax(rowSums(mat_c^2) / max(1L, M - 1L), 1e-12))
    out <- mat_c / row_sd
  } else if (transform == "nonparanormal") {
    out <- matrix(0, nrow = N, ncol = M, dimnames = dimnames(mat))
    for (i in seq_len(N)) {
      rk <- rank(mat[i, ], ties.method = "average")
      z <- stats::qnorm(rk / (M + 1))
      s <- stats::sd(z)
      out[i, ] <- if (is.na(s) || s <= 1e-12) rep(0, M) else (z - mean(z)) / s
    }
  } else {
    out <- mat
  }
  rownames(out) <- rownames(mat)
  out
}
