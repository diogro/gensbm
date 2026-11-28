test_that("example_expression dataset loads with expected schema", {
  data("example_expression", package = "gensbm", envir = environment())
  expect_true(is.list(example_expression))
  expect_equal(dim(example_expression$expr), c(120L, 240L))
  expect_equal(nrow(example_expression$col_data), 240L)
  expect_equal(length(example_expression$gene_sets), 8L)
  expect_equal(length(example_expression$true_blocks), 120L)
})

test_that("enrich_modules recovers true modules on list and TERM2GENE inputs and plots", {
  data("example_expression", package = "gensbm", envir = environment())
  genes <- rownames(example_expression$expr)
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )

  # Exact enrichment against true blocks & fitted network
  enr_true <- enrich_modules(
    genes, example_expression$gene_sets,
    blocks = example_expression$true_blocks,
    min_set_size = 3L
  )
  expect_s3_class(enr_true, "gensbm_enrichment")
  expect_equal(enr_true$universe_size, 120L)
  top_m1 <- enr_true$table[enr_true$table$block == 1L & enr_true$table$term == "Ribosome_Biogenesis", ]
  expect_lt(top_m1$padj, 1e-6)

  # TERM2GENE data.frame equivalence
  t2g <- do.call(rbind, lapply(names(example_expression$gene_sets), function(nm) {
    data.frame(term = nm, gene = example_expression$gene_sets[[nm]], stringsAsFactors = FALSE)
  }))
  enr_df <- enrich_modules(net, t2g)
  enr_lst <- enrich_modules(net, example_expression$gene_sets)
  expect_equal(nrow(enr_df$table), nrow(enr_lst$table))
  expect_lt(min(enr_lst$table$padj), 0.05)

  skip_if_not_installed("ggplot2")
  p <- plot(enr_true)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("module_preservation distinguishes replicated vs permuted cohorts", {
  set.seed(101L)
  N <- 24L
  M <- 64L
  Om <- matrix(0, N, N)
  for (i in 1:11) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  for (i in 13:23) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.15

  e_ref <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  e_rep <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(e_ref) <- rownames(e_rep) <- sprintf("G%02d", seq_len(N))

  net_ref <- fit_expression_network(e_ref, method = "pcor_shrink", density = 0.08)
  pres_rep <- module_preservation(net_ref, e_rep, density = 0.08)
  expect_s3_class(pres_rep, "gensbm_preservation")
  expect_equal(pres_rep$n_common, N)
  expect_gt(pres_rep$global$mean_r2_test, 0.1)
  expect_true(all(c("block", "preservation_score", "tier", "pred_r2_test") %in% names(pres_rep$modules)))

  # Gene-shuffled null cohort has degraded predictive R^2 & edge Jaccard
  e_shuf <- e_rep
  rownames(e_shuf) <- sample(rownames(e_rep))
  pres_shuf <- module_preservation(net_ref, e_shuf, density = 0.08)
  expect_gt(pres_rep$global$edge_jaccard, pres_shuf$global$edge_jaccard)

})

test_that("module_preservation Z summaries separate replicated from shuffled modules", {
  set.seed(202L)
  n_per <- 15L
  N <- 3L * n_per
  M <- 250L
  Om <- matrix(0, N, N)
  for (b in 0:2) {
    g <- b * n_per + seq_len(n_per)
    for (k in seq_along(g)) for (sh in 1:2) {
      i <- g[k]; j <- g[((k - 1L + sh) %% n_per) + 1L]
      Om[i, j] <- Om[j, i] <- -0.4
    }
  }
  diag(Om) <- rowSums(abs(Om)) + 0.2
  sim <- function() {
    x <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
    rownames(x) <- sprintf("G%02d", seq_len(N))
    x
  }
  net_ref <- fit_expression_network(sim(), method = "pcor_shrink", density = 0.08,
                                    weight_model = "signed")
  skip_if(length(unique(net_ref$blocks)) < 2L, "reference fit found no modules")
  e_rep <- sim()
  pres_rep <- module_preservation(net_ref, e_rep, density = 0.08, weight_model = "signed",
                                  n_perm = 60L, seed = 1L)
  e_shuf <- e_rep
  rownames(e_shuf) <- sample(rownames(e_rep))
  pres_shuf <- module_preservation(net_ref, e_shuf, density = 0.08, weight_model = "signed",
                                   n_perm = 60L, seed = 1L)
  big <- pres_rep$modules$size_common >= 5L
  expect_gt(stats::median(pres_rep$modules$z_summary[big], na.rm = TRUE), 2)
  expect_lt(stats::median(pres_shuf$modules$z_summary[big], na.rm = TRUE), 2)
  expect_true(all(pres_rep$modules$hypergeom_pvalue <= 1))
})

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

test_that("as_data_frame and export_cytoscape export valid TSV and GraphML files", {
  data("example_expression", package = "gensbm", envir = environment())
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )

  g_df <- as_data_frame(net, "genes")
  e_df <- as_data_frame(net, "edges")
  m_df <- as_data_frame(net, "modules")
  expect_equal(nrow(g_df), 120L)
  expect_equal(nrow(e_df), nrow(net$edges))
  expect_true("same_block" %in% names(e_df))
  expect_equal(sum(m_df$size), 120L)

  pref <- tempfile("cyto_")
  out_tsv <- export_cytoscape(net, pref, format = "tsv")
  expect_true(all(file.exists(out_tsv)))
  on.exit(unlink(out_tsv), add = TRUE)

  out_gml <- export_cytoscape(net, pref, format = "graphml")
  expect_true(file.exists(out_gml))
  on.exit(unlink(out_gml), add = TRUE)
  gml_txt <- paste(readLines(out_gml, warn = FALSE), collapse = "\n")
  expect_true(grepl("<graphml", gml_txt, fixed = TRUE))
  expect_true(grepl("<node id=\"RPL1\"", gml_txt, fixed = TRUE))
  expect_true(grepl("<edge id=\"e1\"", gml_txt, fixed = TRUE))
})

test_that("enrich_modules adjusts over the full test family and flags ID mismatches", {
  genes <- paste0("g", 1:60)
  blk <- stats::setNames(rep(1:3, each = 20L), genes)
  gs <- list(A = genes[1:12], B = genes[21:25], C = genes[c(5, 45, 50)], D = genes[41:44])
  enr <- enrich_modules(blk, gs, min_set_size = 3L)
  # brute force: every (module, set) pair, including zero overlaps
  ref <- expand.grid(m = 1:3, s = names(gs), stringsAsFactors = FALSE)
  ref$q <- mapply(function(m, s) length(intersect(genes[blk == m], gs[[s]])), ref$m, ref$s)
  ref$p <- stats::phyper(ref$q - 1L, m = lengths(gs)[ref$s], n = 60L - lengths(gs)[ref$s],
                         k = 20L, lower.tail = FALSE)
  ref$padj <- stats::p.adjust(ref$p, "BH")
  expect_equal(enr$n_tests, nrow(ref))
  m <- match(paste(enr$table$block, enr$table$term), paste(ref$m, ref$s))
  expect_equal(enr$table$pvalue, ref$p[m])
  expect_equal(enr$table$padj, ref$padj[m])
  expect_true(all(enr$table$overlap >= 1L))
  expect_equal(enr$table$genes[enr$table$block == 1L & enr$table$term == "C"], "g5")

  ens <- list(X = paste0("ENSG", 1:10), Y = paste0("ENSG", 11:20))
  expect_warning(enrich_modules(blk, ens), "same identifiers")
})
