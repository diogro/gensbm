# Expression preprocessing/QC guardrails, sample outlier flagging, and single-cell pseudobulk.

.extract_raw_matrix_or_sparse <- function(expr, col_data = NULL, assay = "counts") {
  if (inherits(expr, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Package 'SummarizedExperiment' is required for SummarizedExperiment inputs",
           call. = FALSE)
    }
    anames <- SummarizedExperiment::assayNames(expr)
    if (is.null(assay)) {
      pref <- intersect(c("counts", "vst", "logcounts", "normcounts"), anames)
      assay_sel <- if (length(pref) > 0L) pref[1L] else 1L
    } else {
      .check_assay_name(assay, anames)
      assay_sel <- assay
    }
    mat <- SummarizedExperiment::assay(expr, assay_sel)
    if (is.null(col_data)) {
      cd <- SummarizedExperiment::colData(expr)
      if (!is.null(cd) && ncol(cd) > 0L) col_data <- as.data.frame(cd)
    }
  } else if (inherits(expr, "DGEList")) {
    mat <- expr$counts
    if (is.null(col_data) && !is.null(expr$samples)) col_data <- as.data.frame(expr$samples)
  } else if (is.data.frame(expr)) {
    mat <- as.matrix(expr)
  } else {
    mat <- expr
  }

  is_sp <- inherits(mat, "Matrix")
  if (!is_sp && (!is.matrix(mat) || !is.numeric(mat))) {
    stop("expr must be a numeric matrix, sparse Matrix, data.frame, SummarizedExperiment, or DGEList",
         call. = FALSE)
  }
  if (nrow(mat) < 1L || ncol(mat) < 2L) {
    stop("expr must have at least 1 gene row and 2 columns", call. = FALSE)
  }
  list(mat = mat, col_data = col_data, is_sparse = is_sp)
}

#' Filter genes, normalize, and check the design
#'
#' Drops low-expression and low-variance genes, optionally normalizes, and
#' optionally checks that the nuisance and signal terms of the design are not
#' collinear. Run it before [project_fixed_effects()] or
#' [fit_expression_network()].
#'
#' For counts, use `normalize = "deviance"`. Counting noise is larger in
#' shallow samples and in low-count genes. A log transform leaves that
#' unequal noise in the data, and when depths differ between samples the
#' network and module models read it as shared structure: on simulated
#' low-count data (median count 8, depths varying several-fold) the log
#' transforms gave modules on pure noise, and deviance residuals did not.
#' Deviance residuals divide every observation by its own standard deviation
#' under a negative binomial model with one dispersion for all genes, and at
#' high counts they behave like a log. Size factors come from every gene in
#' `expr`, before filtering (see [estimate_size_factors()]).
#'
#' @param expr Expression matrix (`genes x samples`), sparse `Matrix`,
#'   `SummarizedExperiment` (including `SingleCellExperiment` /
#'   `DESeqTransform`), or `DGEList`.
#' @param col_data Optional sample metadata `data.frame`.
#' @param assay Optional assay name or index for `SummarizedExperiment` inputs.
#' @param min_expr Minimum expression threshold defining an "expressed" gene in a
#'   sample (default `0`).
#' @param min_samples Minimum number of samples with `expr > min_expr` required to
#'   keep a gene (default `3L`).
#' @param min_prop Optional proportion of samples (`(0, 1]`) overriding
#'   `min_samples` when `ceiling(min_prop * M) > min_samples`.
#' @param normalize Normalization applied after filtering:
#'   - `"none"` (default).
#'   - `"deviance"`: negative binomial deviance residuals, for counts.
#'   - `"log1p_cpm"`: `log2(1 + CPM)`, library size from the total counts.
#'   - `"log2p1"`: `log2(1 + x)`, no depth correction.
#'   - `"vst"`: the `DESeq2` variance-stabilizing transform.
#' @param size_factors Optional size factors for `normalize = "deviance"`,
#'   one per sample. Estimated from all genes of `expr` by default.
#' @param max_noise_padj For `normalize = "deviance"`: keep only the genes
#'   whose biological variation is detected at this false discovery rate
#'   (`padj` of [gene_reliability()], default `0.05`). The other genes vary
#'   between samples by no more than counting noise explains. They carry no
#'   recoverable co-expression, and leaving them in worsens the modules of
#'   the other genes. The test gains power with the number of samples, so
#'   more low-count genes are kept in larger datasets. Dropped genes are
#'   reported in a message, or in a warning when more than half are dropped.
#'   `NULL` keeps every gene.
#' @param min_reliability Optional, for `normalize = "deviance"`: drop the
#'   genes whose `reliability` in [gene_reliability()] is below this value
#'   (between 0 and 1), whatever the number of samples.
#' @param check_design Optional nuisance formula or design matrix checked for
#'   rank deficiency and condition number (`kappa`).
#' @param signal Optional biological signal formula or matrix checked for
#'   collinearity with `check_design`.
#' @return An object of class `"gensbm_prepared"` containing `expr`, `col_data`,
#'   `kept_genes`, `n_input`, `n_kept`, `n_removed`, `normalize`, and
#'   `design_check`. With `normalize = "deviance"` also `size_factors`,
#'   `dispersion` and `reliability`: the [gene_reliability()] table of every
#'   gene that passed the expression filter, with a `kept` column. Use its
#'   genes, not only the kept ones, as the background of an enrichment test.
#' @export
#' @examples
#' data(example_expression)
#' prep <- prepare_expression(
#'   example_expression$expr,
#'   col_data = example_expression$col_data,
#'   check_design = ~ batch,
#'   signal = ~ condition
#' )
#' prep
prepare_expression <- function(expr,
                               col_data = NULL,
                               assay = NULL,
                               min_expr = 0,
                               min_samples = 3L,
                               min_prop = NULL,
                               normalize = c("none", "deviance", "log1p_cpm", "log2p1", "vst"),
                               check_design = NULL,
                               signal = NULL,
                               size_factors = NULL,
                               max_noise_padj = 0.05,
                               min_reliability = NULL) {
  normalize <- match.arg(normalize)
  if (normalize != "deviance") {
    if (!missing(max_noise_padj) && !is.null(max_noise_padj)) {
      stop("max_noise_padj is only used with normalize = 'deviance'", call. = FALSE)
    }
    max_noise_padj <- NULL
  }
  if (!is.null(max_noise_padj)) {
    if (!is.numeric(max_noise_padj) || length(max_noise_padj) != 1L ||
        !is.finite(max_noise_padj) || max_noise_padj <= 0 || max_noise_padj > 1) {
      stop("max_noise_padj must be a number in (0, 1]", call. = FALSE)
    }
  }
  if (!is.null(min_reliability)) {
    if (normalize != "deviance") {
      stop("min_reliability is only used with normalize = 'deviance'", call. = FALSE)
    }
    if (!is.numeric(min_reliability) || length(min_reliability) != 1L ||
        !is.finite(min_reliability) || min_reliability < 0 || min_reliability >= 1) {
      stop("min_reliability must be a number in [0, 1)", call. = FALSE)
    }
  }
  raw <- .extract_raw_matrix_or_sparse(expr, col_data = col_data, assay = assay)
  mat <- raw$mat
  col_data <- raw$col_data
  N_in <- nrow(mat)
  M <- ncol(mat)

  # Size factors come from all genes, before low-expression filtering.
  dispersion <- NULL
  reliability <- NULL
  if (normalize == "deviance") {
    if (is.null(size_factors)) {
      size_factors <- estimate_size_factors(mat)
    } else if (!is.numeric(size_factors) || length(size_factors) != M ||
               any(!is.finite(size_factors) | size_factors <= 0)) {
      stop("size_factors must be positive numbers, one per sample", call. = FALSE)
    }
  } else if (!is.null(size_factors)) {
    stop("size_factors is only used with normalize = 'deviance'", call. = FALSE)
  }

  thresh <- max(1L, min(M, as.integer(min_samples)))
  if (!is.null(min_prop)) {
    if (!is.numeric(min_prop) || length(min_prop) != 1L || min_prop <= 0 || min_prop > 1) {
      stop("min_prop must be in (0, 1]", call. = FALSE)
    }
    thresh <- max(thresh, as.integer(ceiling(min_prop * M)))
  }

  # Library sizes come from all genes, before low-expression filtering.
  lib_all <- if (isTRUE(raw$is_sparse)) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is required for sparse Matrix inputs", call. = FALSE)
    }
    as.numeric(Matrix::colSums(mat))
  } else {
    colSums(mat)
  }

  if (isTRUE(raw$is_sparse)) {
    n_det <- Matrix::rowSums(mat > min_expr)
    rm_m <- Matrix::rowMeans(mat)
    r_var <- Matrix::rowSums(mat^2) - M * rm_m^2
  } else {
    n_det <- rowSums(mat > min_expr)
    r_var <- rowSums((mat - rowMeans(mat))^2)
  }

  keep <- (n_det >= thresh) & is.finite(r_var) & (r_var > 1e-12)
  if (!any(keep)) {
    stop("No genes passed prepare_expression() filtering criteria", call. = FALSE)
  }

  mat_sub <- as.matrix(mat[keep, , drop = FALSE])
  storage.mode(mat_sub) <- "double"
  if (is.null(rownames(mat_sub))) {
    rownames(mat_sub) <- paste0("G", which(keep))
  }
  if (is.null(colnames(mat_sub))) {
    colnames(mat_sub) <- paste0("S", seq_len(M))
  }

  if (normalize == "deviance") {
    dev <- .deviance_transform(mat_sub, size_factors)
    dispersion <- dev$dispersion
    reliability <- data.frame(gene = rownames(mat_sub),
                              .count_reliability(mat_sub, as.numeric(size_factors), dispersion),
                              stringsAsFactors = FALSE)
    mat_sub <- dev$expr
    rel_ok <- .noise_filter(reliability, max_noise_padj, min_reliability)
    mat_sub <- mat_sub[rel_ok, , drop = FALSE]
  } else if (normalize == "log1p_cpm") {
    lib <- lib_all
    lib[lib <= 0] <- 1
    cpm <- sweep(pmax(mat_sub, 0), 2L, lib / 1e6, "/")
    mat_sub <- log2(1 + cpm)
  } else if (normalize == "log2p1") {
    mat_sub <- log2(pmax(mat_sub, 0) + 1)
  } else if (normalize == "vst") {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
      stop("Package 'DESeq2' is required for normalize = 'vst'", call. = FALSE)
    }
    cnt_mat <- round(pmax(mat_sub, 0))
    storage.mode(cnt_mat) <- "integer"
    cd_tmp <- data.frame(row.names = colnames(cnt_mat),
                         .dummy = factor(rep.int("A", M)))
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = cnt_mat,
                                          colData = cd_tmp,
                                          design = ~ 1)
    vsd <- tryCatch(
      DESeq2::vst(dds, blind = TRUE),
      error = function(e) DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
    )
    mat_sub <- as.matrix(SummarizedExperiment::assay(vsd))
    storage.mode(mat_sub) <- "double"
  }

  # Re-screen zero-variance genes after normalization/VST
  var_post <- rowSums((mat_sub - rowMeans(mat_sub))^2)
  ok_post <- is.finite(var_post) & (var_post > 1e-12)
  mat_sub <- mat_sub[ok_post, , drop = FALSE]
  if (!is.null(reliability)) reliability$kept <- reliability$gene %in% rownames(mat_sub)

  design_check <- NULL
  if (!is.null(check_design)) {
    X_nuis <- .build_design_matrix(check_design, col_data, M)
    qr_n <- qr(X_nuis)
    r_n <- qr_n$rank
    nc_n <- ncol(X_nuis)
    kap <- kappa(X_nuis)
    sig_coll <- FALSE
    if (!is.null(signal)) {
      X_sig <- .build_design_matrix(signal, col_data, M)
      X_full <- cbind(X_nuis, X_sig)
      r_full <- qr(X_full)$rank
      sig_coll <- (r_full <= r_n)
      if (isTRUE(sig_coll)) {
        warning("Biological signal design is completely collinear with nuisance design; project_fixed_effects() will remove signal variation.",
                call. = FALSE)
      }
    }
    if (r_n < nc_n) {
      warning(sprintf("Nuisance design matrix is rank-deficient (rank %d < %d columns).", r_n, nc_n),
              call. = FALSE)
    }
    design_check <- list(
      rank = r_n,
      ncol = nc_n,
      df_resid = M - r_n,
      rank_deficient = r_n < nc_n,
      kappa = kap,
      signal_collinear = sig_coll
    )
  }

  structure(
    list(
      expr = mat_sub,
      col_data = col_data,
      kept_genes = rownames(mat_sub),
      n_input = N_in,
      n_kept = nrow(mat_sub),
      n_removed = N_in - nrow(mat_sub),
      normalize = normalize,
      size_factors = size_factors,
      dispersion = dispersion,
      reliability = reliability,
      design_check = design_check
    ),
    class = "gensbm_prepared"
  )
}

#' @noRd
#' @export
print.gensbm_prepared <- function(x, ...) {
  cat(sprintf(
    "<gensbm_prepared: %d / %d genes kept (%d removed), %d samples, normalize = '%s'>\n",
    x$n_kept, x$n_input, x$n_removed, ncol(x$expr), x$normalize
  ))
  if (!is.null(x$reliability)) {
    cat(sprintf("  noise filter: %d genes dropped as counting noise; median reliability of kept genes %.2f\n",
                sum(!x$reliability$kept), stats::median(x$reliability$reliability[x$reliability$kept])))
  }
  if (!is.null(x$design_check)) {
    dc <- x$design_check
    cat(sprintf(
      "  design check: rank %d / %d (df_resid = %d, kappa = %.1f%s)\n",
      dc$rank, dc$ncol, dc$df_resid, dc$kappa,
      if (isTRUE(dc$signal_collinear)) ", signal collinear!" else ""
    ))
  }
  invisible(x)
}

#' Detect outlier samples
#'
#' Scores each sample by its robust distance on the top `n_pcs` principal
#' components (each centred by its median and scaled by its MAD) and by its
#' mean correlation with the other samples (`z_k`), and flags samples beyond
#' `z_threshold`.
#'
#' @param expr Expression matrix (`genes x samples`), `SummarizedExperiment`, or
#'   `DGEList`.
#' @param col_data,assay Passed to container extraction when `expr` is a
#'   Bioconductor object.
#' @param n_pcs Maximum number of principal components inspected (default `5L`).
#' @param z_threshold Robust MAD z-score cutoff for outlier flagging (default
#'   `3.5`).
#' @return An object of class `"gensbm_outliers"` containing `table`,
#'   `outliers` (character vector of flagged sample IDs), `scores` (PC coordinates),
#'   and `z_threshold`.
#' @export
#' @examples
#' data(example_expression)
#' qc <- detect_sample_outliers(example_expression$expr)
#' qc
detect_sample_outliers <- function(expr, col_data = NULL, assay = NULL,
                                   n_pcs = 5L, z_threshold = 3.5) {
  inp <- .extract_expr_input(expr, col_data = col_data, assay = assay)
  mat <- inp$expr
  M <- ncol(mat)
  if (M < 4L) {
    stop("At least 4 samples are required for outlier detection", call. = FALSE)
  }
  s_names <- if (!is.null(colnames(mat))) colnames(mat) else paste0("S", seq_len(M))

  Z <- .transform_rows(mat, transform = "zscore")
  r_ok <- rowSums(Z^2) > 1e-10
  if (!any(r_ok)) {
    stop("No variable genes available for sample outlier detection", call. = FALSE)
  }
  Z <- Z[r_ok, , drop = FALSE]

  k_pc <- min(max(1L, as.integer(n_pcs)), nrow(Z), M - 1L)
  sv <- svd(t(Z), nu = k_pc, nv = 0L)
  scores <- sv$u[, seq_len(k_pc), drop = FALSE] %*% diag(sv$d[seq_len(k_pc)], nrow = k_pc)
  rownames(scores) <- s_names
  colnames(scores) <- paste0("PC", seq_len(k_pc))

  z_pcs <- matrix(0, nrow = M, ncol = k_pc)
  for (j in seq_len(k_pc)) {
    med_j <- stats::median(scores[, j])
    mad_j <- max(stats::mad(scores[, j]), 1e-8)
    z_pcs[, j] <- (scores[, j] - med_j) / mad_j
  }
  pc_dist <- sqrt(rowSums(z_pcs^2))
  med_d <- stats::median(pc_dist)
  mad_d <- max(stats::mad(pc_dist), 1e-8)
  robust_z <- abs(pc_dist - med_d) / mad_d

  cor_mat <- stats::cor(Z)
  diag(cor_mat) <- NA_real_
  mean_cor <- apply(cor_mat, 1L, mean, na.rm = TRUE)
  median_cor <- apply(cor_mat, 1L, stats::median, na.rm = TRUE)
  z_k <- (mean_cor - stats::median(mean_cor)) / max(stats::mad(mean_cor), 1e-8)

  is_out <- (robust_z > z_threshold) | (z_k < -z_threshold)
  tbl <- data.frame(
    sample = s_names,
    pc_dist = pc_dist,
    robust_z = robust_z,
    mean_cor = mean_cor,
    median_cor = median_cor,
    connectivity_z = z_k,
    is_outlier = is_out,
    stringsAsFactors = FALSE
  )
  tbl <- tbl[order(!tbl$is_outlier, -tbl$robust_z), , drop = FALSE]
  rownames(tbl) <- NULL

  structure(
    list(
      table = tbl,
      outliers = s_names[is_out],
      scores = scores,
      z_threshold = z_threshold
    ),
    class = "gensbm_outliers"
  )
}

#' @noRd
#' @export
print.gensbm_outliers <- function(x, ...) {
  cat(sprintf(
    "<gensbm_outliers: %d samples tested, %d flagged (|z| > %.2f)>\n",
    nrow(x$table), length(x$outliers), x$z_threshold
  ))
  if (length(x$outliers) > 0L) {
    cat("  Flagged:", paste(x$outliers, collapse = ", "), "\n")
  }
  invisible(x)
}

#' Sum single-cell counts by donor and cell type
#'
#' Sums cell-level counts (matrices, sparse `Matrix` objects,
#' `SummarizedExperiment` / `SingleCellExperiment`, or `DGEList`) per donor,
#' and optionally per cell type, dropping groups with too few cells. The
#' `by_cell_type` matrices it returns go straight into
#' [fit_expression_network()] or [fit_layered_expression_network()].
#'
#' @param counts Single-cell count matrix (`genes x cells`), sparse `Matrix`,
#'   `SummarizedExperiment` / `SingleCellExperiment`, or `DGEList`.
#' @param sample_id Donor/sample identifier vector of length `ncol(counts)` or a
#'   column name in `col_data`.
#' @param cell_type Optional cell-type vector of length `ncol(counts)` or column
#'   name in `col_data`. When provided, aggregates each `(sample_id, cell_type)`
#'   combination and also populates `by_cell_type` for layered networks.
#' @param col_data Optional cell-level metadata `data.frame` (extracted
#'   automatically from `SummarizedExperiment` / `SingleCellExperiment` when
#'   omitted).
#' @param assay Assay name/index when `counts` is a `SummarizedExperiment`
#'   (default `"counts"`).
#' @param min_cells Minimum number of cells required to retain a pseudobulk
#'   sample/cell-type profile (default `10L`).
#' @param min_total_counts Minimum library count sum required to retain a
#'   pseudobulk profile (default `0`).
#' @param normalize Normalization applied to aggregated pseudobulk counts:
#'   `"none"` (default), `"deviance"` or `"log1p_cpm"`. Pseudobulk counts are
#'   often low and their depths differ a lot, which is where `"deviance"`
#'   matters most (see [prepare_expression()]). With `"deviance"`, size
#'   factors are estimated once from all pseudobulk profiles, and each matrix
#'   of `by_cell_type` holds residuals around that cell type's own gene
#'   means, so the mean differences between cell types are not in them.
#' @param max_noise_padj,min_reliability For `normalize = "deviance"`: the
#'   noise filter of [prepare_expression()] (default: keep genes that vary
#'   beyond counting noise at a false discovery rate of 0.05; `NULL` keeps
#'   every gene). With `cell_type`, the test is run within each cell type, so
#'   each matrix of `by_cell_type` keeps the genes detected in that cell type
#'   and the matrices can have different genes. A gene missing from a cell
#'   type could not be told from counting noise there, which says nothing
#'   about its co-expression: see `genes` in
#'   [build_layered_expression_graph()]. `expr` then keeps every gene, since
#'   it mixes the cell types. A message reports the genes kept per cell type,
#'   a warning when a cell type loses more than half (or all, in which case
#'   it is left out of `by_cell_type`).
#' @param match_depth If `TRUE`, thin the pseudobulk counts so that every
#'   cell type has the same distribution of depths, before normalizing (see
#'   [match_depth()]). Use it when the co-expression of cell types will be
#'   compared: cell types differ in cells per donor and reads per cell, and
#'   the shallower ones have weaker correlations for that reason alone.
#'   Default `FALSE`, with a message when the median depths of the cell
#'   types differ by more than 20%.
#' @param seed Optional integer seed for the thinning of `match_depth`.
#' @return An object of class `"gensbm_pseudobulk"` containing `expr`,
#'   `col_data`, `by_cell_type` (when `cell_type` is supplied), `depth` (the
#'   median depth of each cell type relative to the deepest), `depth_match`
#'   (the sample table of [match_depth()], when used), `n_cells`, and
#'   `normalize`. With `normalize = "deviance"` also `size_factors`,
#'   `dispersion` (for `expr`) and `reliability`, the table of
#'   [gene_reliability()] with a `kept` column (and a `cell_type` column, one
#'   block of rows per cell type, when `cell_type` is supplied). It includes
#'   the dropped genes.
#' @export
#' @examples
#' set.seed(1)
#' cnt <- matrix(rpois(20 * 120, lambda = 3), nrow = 20, ncol = 120,
#'               dimnames = list(paste0("G", 1:20), paste0("C", 1:120)))
#' meta <- data.frame(
#'   donor = rep(paste0("D", 1:6), each = 20),
#'   cell_type = rep(c("CD4", "CD8"), times = 60),
#'   condition = rep(c("ctrl", "stim"), each = 60),
#'   stringsAsFactors = FALSE
#' )
#' pb <- aggregate_pseudobulk(cnt, sample_id = "donor", cell_type = "cell_type",
#'                            col_data = meta, min_cells = 5L,
#'                            normalize = "log1p_cpm")
#' pb
aggregate_pseudobulk <- function(counts,
                                 sample_id,
                                 cell_type = NULL,
                                 col_data = NULL,
                                 assay = "counts",
                                 min_cells = 10L,
                                 min_total_counts = 0,
                                 normalize = c("none", "deviance", "log1p_cpm"),
                                 max_noise_padj = 0.05,
                                 min_reliability = NULL,
                                 match_depth = FALSE,
                                 seed = NULL) {
  normalize <- match.arg(normalize)
  if (isTRUE(match_depth) && is.null(cell_type)) {
    stop("match_depth = TRUE needs cell_type: depth is matched between cell types", call. = FALSE)
  }
  if (normalize != "deviance") {
    if ((!missing(max_noise_padj) && !is.null(max_noise_padj)) || !is.null(min_reliability)) {
      stop("max_noise_padj and min_reliability are only used with normalize = 'deviance'",
           call. = FALSE)
    }
    max_noise_padj <- NULL
  }
  if (!is.null(max_noise_padj) &&
      (!is.numeric(max_noise_padj) || length(max_noise_padj) != 1L ||
       !is.finite(max_noise_padj) || max_noise_padj <= 0 || max_noise_padj > 1)) {
    stop("max_noise_padj must be a number in (0, 1]", call. = FALSE)
  }
  if (!is.null(min_reliability) &&
      (!is.numeric(min_reliability) || length(min_reliability) != 1L ||
       !is.finite(min_reliability) || min_reliability < 0 || min_reliability >= 1)) {
    stop("min_reliability must be a number in [0, 1)", call. = FALSE)
  }
  filter_on <- !is.null(max_noise_padj) || !is.null(min_reliability)
  raw <- .extract_raw_matrix_or_sparse(counts, col_data = col_data, assay = assay)
  mat <- raw$mat
  cd <- raw$col_data
  n_cells_tot <- ncol(mat)

  resolve_vec <- function(arg, name) {
    if (is.character(arg) && length(arg) == 1L && !is.null(cd) && (arg %in% names(cd))) {
      return(as.character(cd[[arg]]))
    }
    if (length(arg) != n_cells_tot) {
      stop(sprintf("%s must have length %d matching ncol(counts) or name a column of col_data",
                   name, n_cells_tot), call. = FALSE)
    }
    as.character(arg)
  }

  sid <- resolve_vec(sample_id, "sample_id")
  ct <- if (!is.null(cell_type)) resolve_vec(cell_type, "cell_type") else NULL
  ok_cell <- !is.na(sid) & nzchar(sid)
  if (!is.null(ct)) ok_cell <- ok_cell & !is.na(ct) & nzchar(ct)
  if (!all(ok_cell)) {
    mat <- mat[, ok_cell, drop = FALSE]
    sid <- sid[ok_cell]
    if (!is.null(ct)) ct <- ct[ok_cell]
    if (!is.null(cd)) cd <- cd[ok_cell, , drop = FALSE]
  }

  # Group on integer codes of the (sample, cell type) pair: pasting the two
  # strings could merge different pairs (e.g. "a__b" + "c" and "a" + "b__c").
  s_code <- match(sid, unique(sid))
  pair_code <- if (is.null(ct)) s_code else {
    c_lev <- unique(ct)
    (s_code - 1) * length(c_lev) + match(ct, c_lev)
  }
  u_codes <- unique(pair_code)
  grp_idx <- match(pair_code, u_codes)
  G <- length(u_codes)
  first_cell <- match(u_codes, pair_code)
  u_grps <- if (is.null(ct)) sid[first_cell] else paste(sid[first_cell], ct[first_cell], sep = "__")
  if (anyDuplicated(u_grps)) {
    warning("Some sample_id / cell_type pairs give the same '__'-joined name; ",
            "the pseudobulk column names were made unique.", call. = FALSE)
    u_grps <- make.unique(u_grps)
  }

  if (isTRUE(raw$is_sparse)) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is required for sparse Matrix pseudobulk aggregation",
           call. = FALSE)
    }
    G_sp <- Matrix::sparseMatrix(i = seq_along(grp_idx), j = grp_idx,
                                 x = 1, dims = c(length(grp_idx), G))
    pb_mat <- as.matrix(mat %*% G_sp)
  } else {
    pb_mat <- t(rowsum(t(as.matrix(mat)), group = grp_idx, reorder = TRUE))
  }
  storage.mode(pb_mat) <- "double"
  colnames(pb_mat) <- u_grps
  if (is.null(rownames(pb_mat))) {
    rownames(pb_mat) <- paste0("G", seq_len(nrow(pb_mat)))
  }

  cell_counts <- as.integer(tabulate(grp_idx, nbins = G))
  tot_counts <- colSums(pb_mat)
  keep <- (cell_counts >= as.integer(min_cells)) & (tot_counts >= min_total_counts)
  if (!any(keep)) {
    stop("No pseudobulk groups passed min_cells / min_total_counts filters", call. = FALSE)
  }

  pb_mat <- pb_mat[, keep, drop = FALSE]
  u_kept <- u_grps[keep]
  cell_counts <- cell_counts[keep]
  names(cell_counts) <- u_kept

  first_idx <- first_cell[keep]
  depth <- depth_match <- NULL
  if (!is.null(ct)) {
    ct_kept <- ct[first_idx]
    if (isTRUE(match_depth)) {
      if (length(unique(ct_kept)) < 2L) {
        stop("match_depth = TRUE needs at least 2 cell types", call. = FALSE)
      }
      dm <- match_depth(pb_mat, ct_kept, seed = seed)
      pb_mat <- dm$counts
      depth_match <- dm$samples
    }
    # median depth of each cell type's profiles, relative to the deepest
    sf_d <- estimate_size_factors(pb_mat)
    depth <- vapply(split(sf_d, ct_kept)[unique(ct_kept)], stats::median, numeric(1))
    depth <- depth / max(depth)
    if (!isTRUE(match_depth) && min(depth) < 0.8) {
      message(structure(class = c("gensbm_depth", "message", "condition"), list(
        message = sprintf(paste0(
          "Cell types differ in depth (median, relative to the deepest: %s). A shallower cell ",
          "type has weaker correlations with no change in biology, which tests comparing ",
          "co-expression between cell types (differential_modularity()) report as a difference. ",
          "Use match_depth = TRUE before such comparisons.\n"),
          paste(sprintf("%s %.2f", names(depth), depth), collapse = ", ")), call = NULL)))
    }
  }

  pb_counts <- pb_mat
  size_factors <- NULL
  dispersion <- NULL
  reliability <- NULL
  if (normalize == "log1p_cpm") {
    lib <- colSums(pb_mat)
    lib[lib <= 0] <- 1
    pb_mat <- log2(1 + sweep(pmax(pb_mat, 0), 2L, lib / 1e6, "/"))
  } else if (normalize == "deviance") {
    size_factors <- estimate_size_factors(pb_counts)
    dev <- .deviance_transform(pb_counts, size_factors)
    pb_mat <- dev$expr
    dispersion <- dev$dispersion
    if (is.null(ct)) {
      # With cell types the test is run within each one (below): against one
      # mean per gene, differences between cell types would count as variation.
      reliability <- data.frame(gene = rownames(pb_counts),
                                .count_reliability(pb_counts, as.numeric(size_factors), dispersion),
                                stringsAsFactors = FALSE)
      rel_ok <- .noise_filter(reliability, max_noise_padj, min_reliability)
      reliability$kept <- rel_ok
      pb_mat <- pb_mat[rel_ok, , drop = FALSE]
    }
  }

  pb_cd <- data.frame(
    sample_id = sid[first_idx],
    n_cells = cell_counts,
    row.names = u_kept,
    stringsAsFactors = FALSE
  )
  if (!is.null(ct)) pb_cd$cell_type <- ct[first_idx]

  # Carry over invariant group-level covariates from cell-level col_data
  if (!is.null(cd) && ncol(cd) > 0L) {
    split_cells <- split(seq_along(grp_idx), factor(grp_idx, levels = seq_len(G)))[keep]
    for (nm in setdiff(names(cd), c("sample_id", "cell_type", "n_cells"))) {
      vals <- vector("list", length(u_kept))
      invariant <- TRUE
      for (j in seq_along(u_kept)) {
        v <- unique(cd[[nm]][split_cells[[j]]])
        if (length(v) != 1L) {
          invariant <- FALSE
          break
        }
        vals[[j]] <- v
      }
      if (invariant) {
        pb_cd[[nm]] <- unlist(vals, use.names = FALSE)
      }
    }
  }

  by_ct <- NULL
  if (!is.null(ct)) {
    ct_levels <- unique(pb_cd$cell_type)
    # Columns of every per-cell-type matrix are sorted by sample (donor) ID so
    # that the same donor sits in the same column position across cell types
    # (when the donor passed `min_cells` in each of them).
    rel_ct <- list()
    by_ct <- lapply(stats::setNames(ct_levels, ct_levels), function(ctl) {
      idx_ct <- which(pb_cd$cell_type == ctl)
      idx_ct <- idx_ct[order(as.character(pb_cd$sample_id[idx_ct]))]
      if (normalize == "deviance") {
        # residuals around this cell type's own gene means, and the noise
        # test against them: each cell type keeps the genes it can detect
        cnt_ct <- pb_counts[, idx_ct, drop = FALSE]
        dev_ct <- .deviance_transform(cnt_ct, size_factors[idx_ct])
        sub_m <- dev_ct$expr
        rel <- data.frame(cell_type = ctl, gene = rownames(cnt_ct),
                          .count_reliability(cnt_ct, as.numeric(size_factors[idx_ct]),
                                             dev_ct$dispersion),
                          stringsAsFactors = FALSE)
        rel$kept <- if (filter_on) .noise_filter_keep(rel, max_noise_padj, min_reliability) else TRUE
        rel_ct[[ctl]] <<- rel
        sub_m <- sub_m[rel$kept, , drop = FALSE]
      } else {
        sub_m <- pb_mat[, idx_ct, drop = FALSE]
      }
      colnames(sub_m) <- pb_cd$sample_id[idx_ct]
      sub_m
    })
    if (normalize == "deviance") {
      reliability <- do.call(rbind, rel_ct)
      rownames(reliability) <- NULL
      if (filter_on) {
        n_kept <- vapply(by_ct, nrow, integer(1))
        if (all(n_kept == 0L)) {
          stop("No gene shows variation beyond counting noise in any cell type ",
               "(max_noise_padj, min_reliability)", call. = FALSE)
        }
        .noise_filter_report_groups(
          stats::setNames(rep(nrow(pb_counts), length(by_ct)), names(by_ct)), n_kept,
          max_noise_padj, min_reliability)
        by_ct <- by_ct[n_kept > 0L]
      }
    }
  }

  structure(
    list(
      expr = pb_mat,
      col_data = pb_cd,
      by_cell_type = by_ct,
      n_cells = cell_counts,
      normalize = normalize,
      size_factors = size_factors,
      dispersion = dispersion,
      reliability = reliability,
      depth = depth,
      depth_match = depth_match
    ),
    class = "gensbm_pseudobulk"
  )
}

#' @noRd
#' @export
print.gensbm_pseudobulk <- function(x, ...) {
  ct_txt <- if (!is.null(x$by_cell_type)) {
    sprintf(" across %d cell types (%s)", length(x$by_cell_type),
            paste(names(x$by_cell_type), collapse = ", "))
  } else {
    ""
  }
  cat(sprintf(
    "<gensbm_pseudobulk: %d genes x %d pseudobulk profiles%s (median %d cells/profile, normalize = '%s')>\n",
    nrow(x$expr), ncol(x$expr), ct_txt,
    as.integer(stats::median(x$n_cells)), x$normalize
  ))
  invisible(x)
}
