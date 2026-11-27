# Internal container extraction, design matrix, and row transformation helpers.

.extract_expr_input <- function(expr, col_data = NULL, assay = NULL) {
  if (inherits(expr, "gensbm_dataset") ||
      inherits(expr, "expvar_expression_dataset")) {
    a_sel <- if (is.null(assay)) "projected" else as.character(assay)[1L]
    if (!(a_sel %in% c("projected", "vst", "residuals", "counts"))) {
      stop("assay for gensbm_dataset must be one of 'projected', 'vst', 'residuals', or 'counts'",
           call. = FALSE)
    }
    mat <- as.matrix(expr[[a_sel]])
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
  list(expr = mat, col_data = col_data)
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
    X <- stats::model.matrix(design, data = col_data)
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
