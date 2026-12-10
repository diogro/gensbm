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
  prep <- prepare_expression(cnt, normalize = "deviance", max_noise_padj = NULL, min_samples = 10L)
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
  keep_few <- prepare_expression(cnt[order(mu)[1:300], ], normalize = "deviance", max_noise_padj = NULL,
                                 size_factors = prep$size_factors, min_samples = 10L)
  expect_equal(keep_few$size_factors, prep$size_factors)
  expect_error(prepare_expression(cnt, normalize = "deviance", size_factors = 1), "one per sample")
  expect_error(prepare_expression(cnt, normalize = "log1p_cpm", size_factors = prep$size_factors),
               "only used")
  expect_error(prepare_expression(cnt - 5, normalize = "deviance"), "non-negative")
  if (requireNamespace("Matrix", quietly = TRUE)) {
    prep_sp <- prepare_expression(Matrix::Matrix(cnt, sparse = TRUE), normalize = "deviance", max_noise_padj = NULL,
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
                             min_cells = 5L, normalize = "deviance", max_noise_padj = NULL)
  expect_identical(pb$normalize, "deviance")
  expect_identical(nrow(pb$reliability), 2L * n_gene)
  expect_true(all(pb$reliability$kept))
  # these counts are pure counting noise: the default filter keeps next to nothing
  pb_f <- suppressWarnings(aggregate_pseudobulk(cnt, sample_id = meta$donor,
                                                cell_type = meta$cell_type,
                                                min_cells = 5L, normalize = "deviance"))
  expect_lt(sum(pb_f$reliability$kept), 8L)
  expect_error(aggregate_pseudobulk(cnt, sample_id = meta$donor, min_cells = 5L,
                                    max_noise_padj = 0.05), "only used with")
  expect_length(pb$size_factors, 20L)
  expect_identical(colnames(pb$by_cell_type$A), sort(donors))
  for (ct in cts) {
    expect_lt(max(abs(rowMeans(pb$by_cell_type[[ct]]))), 0.5)
  }
  expect_true(all(is.finite(pb$expr)))
  expect_null(aggregate_pseudobulk(cnt, sample_id = meta$donor, min_cells = 5L)$size_factors)
})

test_that("aggregate_pseudobulk filters counting noise within each cell type", {
  set.seed(21L)
  n_gene <- 120L; donors <- paste0("D", 1:24); cts <- c("A", "B", "C")
  meta <- expand.grid(cell = 1:20, donor = donors, cell_type = cts, stringsAsFactors = FALSE)
  grp <- paste(meta$donor, meta$cell_type)
  mu <- exp(rnorm(n_gene, 0.5, 0.5))
  # genes 1-60 vary between donors in A and B, genes 1-20 in C; the rest is noise
  bio <- matrix(0, n_gene, length(unique(grp)), dimnames = list(NULL, unique(grp)))
  is_c <- grepl(" C$", colnames(bio))
  bio[1:60, !is_c] <- rnorm(60 * sum(!is_c), 0, 0.6)
  bio[1:20, is_c] <- rnorm(20 * sum(is_c), 0, 0.6)
  cnt <- matrix(rpois(n_gene * nrow(meta), mu * exp(bio[, grp])), n_gene, nrow(meta),
                dimnames = list(paste0("G", seq_len(n_gene)), NULL))
  expect_warning(
    pb <- aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                               min_cells = 5L, normalize = "deviance"),
    "More than half were dropped in: C", class = "gensbm_noise_filter")
  n_kept <- vapply(pb$by_cell_type, nrow, integer(1))
  expect_true(all(n_kept[c("A", "B")] >= 55L & n_kept[c("A", "B")] <= 66L))
  expect_true(n_kept[["C"]] >= 18L && n_kept[["C"]] <= 24L)
  expect_true(mean(rownames(pb$by_cell_type$C) %in% paste0("G", 1:20)) > 0.9)
  # the table keeps every gene of every cell type; expr keeps every gene
  expect_identical(nrow(pb$reliability), 3L * n_gene)
  expect_identical(sum(pb$reliability$kept), sum(n_kept))
  expect_identical(nrow(pb$expr), n_gene)
  rel_c <- pb$reliability[pb$reliability$cell_type == "C", ]
  expect_identical(rel_c$gene[rel_c$kept], rownames(pb$by_cell_type$C))

  # gene_reliability(group = ) runs the same test within each group
  pbc <- aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                              min_cells = 5L)
  rg <- gene_reliability(pbc$expr, size_factors = pb$size_factors, group = pbc$col_data$cell_type)
  expect_identical(nrow(rg), 3L * n_gene)
  rg_c <- rg[rg$group == "C", ]
  expect_equal(rg_c$padj, rel_c$padj[match(rg_c$gene, rel_c$gene)])
  expect_error(gene_reliability(pbc$expr, group = "A"), "one value per sample")

  # the layered builders report conditions with different genes
  expect_warning(
    lg <- build_layered_expression_graph(pb$by_cell_type[c("A", "C")], density = 0.1),
    "'C' limits the set most", class = "gensbm_gene_sets")
  expect_identical(lg$n_genes, length(intersect(rownames(pb$by_cell_type$A),
                                                rownames(pb$by_cell_type$C))))
  expect_message(
    build_layered_expression_graph(pb$by_cell_type[c("A", "B")], density = 0.1),
    "present in every condition", class = "gensbm_gene_sets")
  expect_no_message(
    build_layered_expression_graph(pb$by_cell_type[c("A", "C")], density = 0.1, genes = "union"),
    class = "gensbm_gene_sets")

  # routine drops are a message; without cell types expr itself is filtered
  expect_message(
    pb1 <- aggregate_pseudobulk(cnt[, meta$cell_type == "A"],
                                sample_id = meta$donor[meta$cell_type == "A"],
                                min_cells = 5L, normalize = "deviance"),
    "genes dropped", class = "gensbm_noise_filter")
  expect_identical(nrow(pb1$expr), sum(pb1$reliability$kept))
  expect_identical(rownames(pb1$expr), rownames(pb$by_cell_type$A))

  # a cell type with no detected gene is left out, with a warning
  cnt2 <- cnt
  sel_c <- meta$cell_type == "C"
  cnt2[, sel_c] <- rpois(n_gene * sum(sel_c), mu)
  expect_warning(
    pb2 <- aggregate_pseudobulk(cnt2, sample_id = meta$donor, cell_type = meta$cell_type,
                                min_cells = 5L, normalize = "deviance"),
    "No gene passed in: C", class = "gensbm_noise_filter")
  expect_identical(names(pb2$by_cell_type), c("A", "B"))
})

test_that("gene_reliability separates biological variation from counting noise", {
  set.seed(11)
  M <- 120L; N <- 900L
  depth <- exp(rnorm(M, 0, 0.6))
  level <- exp(rnorm(N, log(20), 1.5))
  bio_sd <- rep(c(0, 0.3, 0.3), each = N / 3)
  bio <- matrix(rnorm(N * M), N, M) * bio_sd
  cnt <- matrix(rpois(N * M, outer(level, depth) * exp(bio)), N, M,
                dimnames = list(paste0("g", seq_len(N)), paste0("s", seq_len(M))))
  rel <- gene_reliability(cnt)
  expect_identical(rel$gene, rownames(cnt))
  flat <- bio_sd == 0 & rowSums(cnt) > 0
  # the test holds its level on genes with counting noise only
  expect_lt(mean(rel$pvalue[flat] < 0.05), 0.12)
  expect_lt(mean(rel$reliability[flat]), 0.08)
  # high-count genes with biological variation are detected and reliable
  high <- bio_sd > 0 & level > 50
  expect_gt(mean(rel$padj[high] < 0.05), 0.95)
  expect_gt(median(rel$reliability[high]), 0.6)
  # reliability rises with the count of a gene, at the same biological variation
  low <- bio_sd > 0 & level < 2
  expect_lt(median(rel$reliability[low]), 0.3)
  expect_true(all(rel$reliability >= 0 & rel$reliability < 1))
  # a gene with no counts is unreliable, not an error
  r0 <- gene_reliability(rbind(cnt[1:60, ], zero = 0), estimate_size_factors(cnt), 0.05)
  expect_identical(r0$reliability[61], 0)
  expect_true(is.na(r0$pvalue[61]))
  if (requireNamespace("Matrix", quietly = TRUE)) {
    sf <- estimate_size_factors(cnt)
    expect_equal(gene_reliability(Matrix::Matrix(cnt, sparse = TRUE), sf, 0.05),
                 gene_reliability(cnt, sf, 0.05))
  }
  expect_error(gene_reliability(cnt, size_factors = 1), "one per sample")

  prep <- prepare_expression(cnt, normalize = "deviance", min_samples = 10L, max_noise_padj = NULL)
  expect_identical(prep$reliability$gene, rownames(prep$expr))
  expect_true(all(prep$reliability$kept))
  expect_message(
    filt <- prepare_expression(cnt, normalize = "deviance", min_samples = 10L,
                               max_noise_padj = NULL, min_reliability = 0.25),
    "min_reliability = NULL", class = "gensbm_noise_filter")
  expect_lt(nrow(filt$expr), nrow(prep$expr))
  expect_identical(filt$reliability$gene, prep$reliability$gene)
  expect_identical(filt$reliability$gene[filt$reliability$kept], rownames(filt$expr))
  expect_true(all(filt$reliability$reliability[filt$reliability$kept] >= 0.25))
  expect_equal(filt$expr, prep$expr[rownames(filt$expr), ])
  expect_lt(mean(rownames(cnt)[bio_sd == 0] %in% rownames(filt$expr)), 0.05)
  expect_error(prepare_expression(cnt, normalize = "log1p_cpm", min_reliability = 0.2), "only used with")
  # the default filter: genes detected at FDR 0.05, reported in a message
  expect_message(det <- prepare_expression(cnt, normalize = "deviance", min_samples = 10L),
                 "no more than counting noise", class = "gensbm_noise_filter")
  expect_true(all(det$reliability$padj[det$reliability$kept] <= 0.05))
  expect_identical(det$reliability$gene[det$reliability$kept], rownames(det$expr))
  expect_identical(det$n_kept, nrow(det$expr))
  expect_lt(mean(rownames(cnt)[bio_sd == 0] %in% rownames(det$expr)), 0.1)
  expect_gt(mean(rownames(cnt)[high] %in% rownames(det$expr)), 0.95)
  expect_output(print(det), "noise filter")
  # more than half dropped: a warning
  mostly_flat <- cnt[c(which(bio_sd == 0), which(high)[1:40]), ]
  expect_warning(prepare_expression(mostly_flat, normalize = "deviance", min_samples = 10L,
                                    size_factors = estimate_size_factors(cnt)),
                 "genes dropped", class = "gensbm_noise_filter")
  # nothing detected: an error; other normalizations are not filtered
  expect_error(prepare_expression(cnt[bio_sd == 0 & level < 5, ], normalize = "deviance", min_samples = 10L,
                                  size_factors = estimate_size_factors(cnt)), "No gene")
  expect_silent(prepare_expression(cnt, normalize = "log1p_cpm", min_samples = 10L))
  expect_error(prepare_expression(cnt, normalize = "vst", max_noise_padj = 0.05), "only used with")
  expect_error(prepare_expression(cnt, normalize = "deviance", max_noise_padj = 0), "in \\(0, 1\\]")
  expect_error(prepare_expression(cnt, normalize = "deviance", min_reliability = 1), "in \\[0, 1\\)")
})

test_that("match_depth gives every condition the same depths", {
  set.seed(31L)
  n_gene <- 300L
  cond <- rep(c("a", "b", "c"), c(30L, 30L, 18L))
  depth <- exp(rnorm(length(cond), 0, 0.4)) * c(a = 1, b = 0.25, c = 0.6)[cond]
  level <- exp(rnorm(n_gene, 3, 1))
  counts <- matrix(rpois(n_gene * length(cond), outer(level, depth)), n_gene,
                   dimnames = list(paste0("G", seq_len(n_gene)), paste0("S", seq_along(cond))))
  expect_message(md <- match_depth(counts, cond, seed = 1L), "Reads kept",
                 class = "gensbm_depth_match")
  expect_identical(dim(md$counts), dim(counts))
  expect_true(all(md$counts <= counts))
  expect_true(all(md$samples$keep > 0 & md$samples$keep <= 1))
  # the shallowest condition is hardly touched, the deepest loses most
  kept <- tapply(colSums(md$counts), cond, sum) / tapply(colSums(counts), cond, sum)
  expect_gt(kept[["b"]], 0.9)
  expect_lt(kept[["a"]], 0.35)
  # depths now agree between conditions, in median and in spread
  sf <- estimate_size_factors(md$counts)
  med <- tapply(sf, cond, median)
  expect_lt(max(med) / min(med), 1.1)
  q <- sapply(split(sf, cond), quantile, c(0.1, 0.9))
  expect_lt(max(q[1, ]) / min(q[1, ]), 1.25)
  expect_lt(max(q[2, ]) / min(q[2, ]), 1.25)
  # relative expression is unchanged
  expect_gt(cor(log1p(rowSums(md$counts[, cond == "a"])), log1p(rowSums(counts[, cond == "a"]))), 0.99)

  # the seed fixes the thinning and leaves the generator alone
  set.seed(5L); u1 <- runif(1)
  set.seed(5L); md2 <- suppressMessages(match_depth(counts, cond, seed = 1L)); u2 <- runif(1)
  expect_identical(md2$counts, md$counts)
  expect_identical(u1, u2)

  if (requireNamespace("Matrix", quietly = TRUE)) {
    md_sp <- suppressMessages(match_depth(Matrix::Matrix(counts, sparse = TRUE), cond, seed = 1L))
    expect_s4_class(md_sp$counts, "sparseMatrix")
    expect_equal(md_sp$samples$keep, md$samples$keep)
    expect_true(all(as.matrix(md_sp$counts) <= counts))
  }
  expect_error(match_depth(counts + 0.5, cond), "integer read counts")
  expect_error(match_depth(counts, rep("a", ncol(counts))), "at least 2")
  expect_error(match_depth(counts, cond[-1]), "one value per sample")
})

test_that("aggregate_pseudobulk reports and matches depth between cell types", {
  set.seed(32L)
  n_gene <- 150L; donors <- paste0("D", 1:20)
  # cell type B has a quarter of the cells of A
  meta <- rbind(expand.grid(cell = 1:40, donor = donors, cell_type = "A", stringsAsFactors = FALSE),
                expand.grid(cell = 1:10, donor = donors, cell_type = "B", stringsAsFactors = FALSE))
  grp <- paste(meta$donor, meta$cell_type)
  bio <- matrix(rnorm(n_gene * length(unique(grp)), 0, 0.5), n_gene,
                dimnames = list(NULL, unique(grp)))
  cnt <- matrix(rpois(n_gene * nrow(meta), exp(rnorm(n_gene, 0.5, 0.5)) * exp(bio[, grp])),
                n_gene, dimnames = list(paste0("G", seq_len(n_gene)), NULL))
  expect_message(
    pb <- aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                               min_cells = 5L, normalize = "deviance"),
    "match_depth = TRUE", class = "gensbm_depth")
  expect_lt(pb$depth[["B"]], 0.35)
  expect_null(pb$depth_match)
  expect_message(
    pbm <- aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                                min_cells = 5L, normalize = "deviance", match_depth = TRUE,
                                seed = 1L),
    "Reads kept", class = "gensbm_depth_match")
  expect_gt(min(pbm$depth), 0.9)
  expect_identical(nrow(pbm$depth_match), 40L)
  expect_no_message(
    aggregate_pseudobulk(cnt, sample_id = meta$donor, cell_type = meta$cell_type,
                         min_cells = 5L, match_depth = TRUE, seed = 1L),
    class = "gensbm_depth")
  expect_error(aggregate_pseudobulk(cnt, sample_id = meta$donor, match_depth = TRUE),
               "needs cell_type")
})
