test_that("prepare_expression, detect_sample_outliers, and aggregate_pseudobulk work end-to-end", {
  set.seed(77L)
  raw <- matrix(rpois(30L * 12L, lambda = 12), nrow = 30L, ncol = 12L,
                dimnames = list(paste0("G", 1:30), paste0("S", 1:12)))
  raw[1:4, ] <- 0 # silent genes

  cd <- data.frame(
    batch = rep(c("A", "B"), each = 6L),
    cond = rep(c("A", "B"), each = 6L),
    row.names = colnames(raw),
    stringsAsFactors = FALSE
  )
  expect_warning(
    prep <- prepare_expression(raw, col_data = cd, min_expr = 0, min_samples = 3L,
                               normalize = "log1p_cpm",
                               check_design = ~ batch, signal = ~ cond),
    "collinear"
  )
  expect_s3_class(prep, "gensbm_prepared")
  expect_equal(prep$n_kept, 26L)
  expect_true(prep$design_check$signal_collinear)

  if (requireNamespace("Matrix", quietly = TRUE)) {
    sp <- Matrix::Matrix(raw, sparse = TRUE)
    prep_sp <- prepare_expression(sp, min_samples = 3L, normalize = "log2p1")
    expect_equal(prep_sp$n_kept, 26L)
  }

  # Inject extreme sample outlier
  expr_out <- prep$expr
  expr_out[, 1L] <- expr_out[, 1L] + rep(c(12, -12), length.out = nrow(expr_out))
  qc <- detect_sample_outliers(expr_out, z_threshold = 3.0)
  expect_s3_class(qc, "gensbm_outliers")
  expect_true("S1" %in% qc$outliers)

  # Single-cell pseudobulk aggregation + layered graph bridge
  set.seed(88L)
  n_cells <- 160L
  sc <- matrix(rpois(20L * n_cells, lambda = 3), nrow = 20L, ncol = n_cells,
               dimnames = list(paste0("G", 1:20), paste0("Cell", seq_len(n_cells))))
  sc_meta <- data.frame(
    donor = rep(paste0("D", 1:8), each = 20L),
    cell_type = rep(c("CD4", "CD8"), times = n_cells / 2L),
    stringsAsFactors = FALSE
  )
  pb <- aggregate_pseudobulk(sc, sample_id = "donor", cell_type = "cell_type",
                             col_data = sc_meta, min_cells = 8L,
                             normalize = "log1p_cpm")
  expect_s3_class(pb, "gensbm_pseudobulk")
  expect_equal(length(pb$by_cell_type), 2L)
  expect_equal(ncol(pb$by_cell_type$CD4), 8L)

  if (requireNamespace("Matrix", quietly = TRUE)) {
    pb_sp <- aggregate_pseudobulk(Matrix::Matrix(sc, sparse = TRUE),
                                  sample_id = sc_meta$donor,
                                  cell_type = sc_meta$cell_type,
                                  min_cells = 8L, normalize = "log1p_cpm")
    expect_equal(pb_sp$expr, pb$expr)
  }

  lg <- build_layered_expression_graph(pb$by_cell_type, density = 0.2)
  expect_s3_class(lg, "gensbm_layered_graph")
  expect_equal(lg$n_layers, 2L)
})

test_that("aggregate_pseudobulk keeps (sample, cell type) pairs apart whatever their names", {
  counts <- matrix(1:12, nrow = 2, dimnames = list(c("g1", "g2"), NULL))
  # "a__b" + "c" and "a" + "b__c" both paste to "a__b__c"
  sid <- c("a__b", "a__b", "a", "a", "a", "a")
  ct <- c("c", "c", "b__c", "b__c", "d", "d")
  expect_warning(pb <- aggregate_pseudobulk(counts, sample_id = sid, cell_type = ct,
                                            min_cells = 1L, normalize = "none"),
                 "made unique")
  expect_equal(ncol(pb$expr), 3L)
  expect_equal(unname(pb$n_cells), c(2L, 2L, 2L))
  expect_equal(unname(pb$expr["g1", ]), c(1 + 3, 5 + 7, 9 + 11))
  expect_equal(pb$col_data$sample_id, c("a__b", "a", "a"))
  expect_equal(pb$col_data$cell_type, c("c", "b__c", "d"))
})

test_that("estimate_size_factors recovers depth and matches DESeq2", {
  set.seed(11L)
  N <- 400L; M <- 12L
  depth <- exp(rnorm(M, 0, 0.6))
  mu <- exp(rnorm(N, log(80), 1))
  cnt <- matrix(rpois(N * M, outer(mu, depth)), N, M,
                dimnames = list(paste0("G", seq_len(N)), paste0("S", seq_len(M))))
  s <- estimate_size_factors(cnt)
  expect_identical(attr(s, "method"), "ratio")
  expect_identical(names(s), colnames(cnt))
  expect_equal(mean(log(s)), 0, tolerance = 1e-12)
  expect_gt(cor(log(s), log(depth)), 0.999)
  expect_gt(cor(log(estimate_size_factors(cnt, "total")), log(depth)), 0.99)

  # sparse counts: no gene is positive everywhere, so "auto" uses poscounts
  low <- matrix(rpois(N * M, outer(mu / 80, depth)), N, M, dimnames = dimnames(cnt))
  s_low <- estimate_size_factors(low)
  expect_identical(attr(s_low, "method"), "poscounts")
  holes <- low
  holes[cbind(seq_len(N), sample.int(M, N, replace = TRUE))] <- 0   # a zero in every gene
  expect_error(estimate_size_factors(holes, "ratio"), "poscounts")
  expect_error(estimate_size_factors(-cnt), "non-negative")
  if (requireNamespace("Matrix", quietly = TRUE)) {
    for (m in list(cnt, low)) {
      sp <- Matrix::Matrix(m, sparse = TRUE)
      expect_equal(estimate_size_factors(sp), estimate_size_factors(m))
      expect_equal(estimate_size_factors(sp, "poscounts"), estimate_size_factors(m, "poscounts"))
    }
  }
  skip_if_not_installed("DESeq2")
  geo <- function(v) v / exp(mean(log(v)))
  expect_equal(as.numeric(s), geo(as.numeric(DESeq2::estimateSizeFactorsForMatrix(cnt))),
               tolerance = 1e-10)
  expect_equal(as.numeric(s_low),
               geo(as.numeric(DESeq2::estimateSizeFactorsForMatrix(low, type = "poscounts"))),
               tolerance = 1e-10)
})

test_that("deviance residuals have unit variance and no depth trend under the model", {
  set.seed(12L)
  N <- 600L; M <- 60L; alpha <- 0.1
  depth <- exp(rnorm(M, 0, 0.8))
  mu <- exp(rnorm(N, log(10), 1.5))   # many low-count genes
  cnt <- matrix(rnbinom(N * M, size = 1 / alpha, mu = outer(mu, depth)), N, M,
                dimnames = list(paste0("G", seq_len(N)), paste0("S", seq_len(M))))
  prep <- prepare_expression(cnt, normalize = "deviance", min_samples = 10L)
  expect_identical(prep$normalize, "deviance")
  expect_equal(prep$size_factors, estimate_size_factors(cnt))
  expect_equal(prep$dispersion, alpha, tolerance = 0.3)
  z <- prep$expr
  expect_true(all(is.finite(z)))
  expect_equal(stats::median(apply(z, 1L, stats::var)), 1, tolerance = 0.15)
  # the spread of a sample's residuals does not depend on its depth, and the
  # log transform's does
  sd_dev <- apply(z, 2L, stats::sd)
  sd_log <- apply(prepare_expression(cnt, normalize = "log1p_cpm", min_samples = 10L)$expr -
                    rowMeans(prepare_expression(cnt, normalize = "log1p_cpm",
                                                min_samples = 10L)$expr), 2L, stats::sd)
  expect_lt(abs(cor(sd_dev, log(depth))), 0.5)
  expect_gt(abs(cor(sd_log, log(depth))), 0.7)

  # size factors come from all genes, not from the genes that pass the filter
  keep_few <- prepare_expression(cnt[order(mu)[1:300], ], normalize = "deviance",
                                 size_factors = prep$size_factors, min_samples = 10L)
  expect_equal(keep_few$size_factors, prep$size_factors)
  expect_error(prepare_expression(cnt, normalize = "deviance", size_factors = 1), "one per sample")
  expect_error(prepare_expression(cnt, normalize = "log1p_cpm", size_factors = prep$size_factors),
               "only used")
  expect_error(prepare_expression(cnt - 5, normalize = "deviance"), "non-negative")
  if (requireNamespace("Matrix", quietly = TRUE)) {
    prep_sp <- prepare_expression(Matrix::Matrix(cnt, sparse = TRUE), normalize = "deviance",
                                  min_samples = 10L)
    expect_equal(prep_sp$expr, prep$expr)
  }
  # a silent gene gives zeros, not NaN
  z0 <- .deviance_transform(rbind(cnt[1:5, ], zero = 0), prep$size_factors)$expr
  expect_true(all(z0["zero", ] == 0))
})

test_that("aggregate_pseudobulk deviance residuals are centred within each cell type", {
  set.seed(13L)
  n_gene <- 80L; donors <- paste0("D", 1:10); cts <- c("A", "B")
  meta <- expand.grid(cell = 1:30, donor = donors, cell_type = cts, stringsAsFactors = FALSE)
  mu <- exp(rnorm(n_gene, 0, 1))
  shift <- ifelse(meta$cell_type == "B", 3, 1)   # cell type B expresses everything more
  cnt <- matrix(rpois(n_gene * nrow(meta), outer(mu, shift)), n_gene, nrow(meta),
                dimnames = list(paste0("G", seq_len(n_gene)), NULL))
  pb <- aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                             min_cells = 5L, normalize = "deviance")
  expect_identical(pb$normalize, "deviance")
  expect_length(pb$size_factors, 20L)
  expect_identical(colnames(pb$by_cell_type$A), sort(donors))
  for (ct in cts) {
    expect_lt(max(abs(rowMeans(pb$by_cell_type[[ct]]))), 0.5)
  }
  expect_true(all(is.finite(pb$expr)))
  expect_null(aggregate_pseudobulk(cnt, sample_id = meta$donor, min_cells = 5L)$size_factors)
})
