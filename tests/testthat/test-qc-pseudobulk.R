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
