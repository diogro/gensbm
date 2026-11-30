.simulate_gmrf_de_fixture <- function(seed = 101L) {
  set.seed(seed)
  # 4 blocks x 12 genes = 48 genes, M = 140 samples
  # Chain topology within each block (tridiagonal inverse covariance -> strong propagation)
  B <- 4L
  p_b <- 12L
  N <- B * p_b
  M <- 140L

  Om <- matrix(0, N, N)
  for (b in seq_len(B)) {
    off <- (b - 1L) * p_b
    for (j in 1:(p_b - 1L)) {
      u <- off + j
      v <- off + j + 1L
      Om[u, v] <- Om[v, u] <- -0.46
      if (j <= p_b - 2L) {
        Om[u, v + 1L] <- Om[v + 1L, u] <- -0.15
      }
    }
  }
  diag(Om) <- rowSums(abs(Om)) + 0.15
  Sig <- solve(Om)

  cond <- factor(rep(c("control", "treated"), each = M / 2L),
                 levels = c("control", "treated"))
  batch <- factor(rep(c("B1", "B2"), length.out = M))
  meta <- data.frame(condition = cond, batch = batch, stringsAsFactors = FALSE)

  # Direct canonical perturbation delta_eta on:
  # - Gene 6 (hub in block 1 -> positive shift propagates to neighbors 4..8!)
  # - Gene 18 (hub in block 2 -> positive shift propagates across block 2)
  # - Discordant direct shifts in block 3: +1.6 on odds, -1.6 on evens -> zero mean/eigengene shift!
  # - Block 4: zero perturbation (true null block)
  delta_eta <- numeric(N)
  delta_eta[6L] <- 1.65
  delta_eta[18L] <- -1.55
  idx_b3 <- 25:36
  delta_eta[idx_b3] <- ifelse(seq_along(idx_b3) %% 2L == 1L, 1.5, -1.5)

  delta_mu <- as.numeric(Sig %*% delta_eta)
  Z <- t(matrix(rnorm(M * N), M, N) %*% chol(Sig))
  batch_eff <- rnorm(N, sd = 0.5)
  is_tr <- as.numeric(cond == "treated")
  is_b2 <- as.numeric(batch == "B2")

  expr <- Z + outer(delta_mu, is_tr) + outer(batch_eff, is_b2)
  rownames(expr) <- paste0("G", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))

  # Construct oracle network from true support of Om (exact chain edges + planted blocks)
  rc <- which(upper.tri(Om) & abs(Om) > 1e-6, arr.ind = TRUE)
  w <- -Om[rc] / sqrt(diag(Om)[rc[, 1L]] * diag(Om)[rc[, 2L]])
  g <- rgraphtool::graph_create(N, directed = FALSE)
  rgraphtool::graph_add_edges(g, rc, properties = list(weight = w))
  true_b <- rep(1:4, each = p_b)
  st <- rgraphtool::block_state(g, blocks = true_b)

  net <- structure(
    list(
      method = "pcor_shrink",
      block_structure = "general",
      model = "sbm_flat",
      is_modular = TRUE,
      n_genes = N,
      n_samples = M,
      df_resid = M - 3L,
      genes = rownames(expr),
      blocks = true_b,
      blocks_l1 = NULL,
      graph = g,
      edges = data.frame(
        from = rc[, 1L], to = rc[, 2L],
        from_gene = rownames(expr)[rc[, 1L]],
        to_gene = rownames(expr)[rc[, 2L]],
        weight = w, stringsAsFactors = FALSE
      ),
      state = st
    ),
    class = "gensbm_network"
  )

  list(expr = expr, col_data = meta, network = net,
       drivers = c(6L, 18L), discordant_block = 3L, null_block = 4L)
}

test_that("direct_vs_propagated_de separates GMRF drivers from propagated responders", {
  fx <- .simulate_gmrf_de_fixture()
  dde <- direct_vs_propagated_de(
    fx$expr, fx$network,
    design = ~ condition + batch,
    col_data = fx$col_data,
    contrast = c("condition", "treated", "control")
  )
  expect_s3_class(dde, "gensbm_direct_de")
  expect_s3_class(dde, "gensbm_de")

  g <- dde$genes
  # Planted canonical drivers in blocks 1 & 2 must be detected as 'driver'
  expect_equal(g$de_class[6L], "driver")
  expect_equal(g$de_class[18L], "driver")
  expect_gt(abs(g$direct_effect[6L]), 1.0)
  expect_lt(g$direct_effect[18L], -0.9)

  # Direct neighbors of driver 6 (genes 5, 7) show strong marginal DE via propagation
  # but far weaker direct effect after conditioning on their Markov blanket
  expect_lt(g$marginal_padj[5L], 0.05)
  expect_lt(g$marginal_padj[7L], 0.05)
  expect_true(all(g$de_class[c(5L, 7L)] == "propagated"))
  expect_gt(g$direct_fraction[6L], 0.35)
  expect_gt(g$direct_fraction[6L], g$direct_fraction[5L] + 0.25)
  expect_lt(g$direct_fraction[5L], 0.25)

  # Null block 4 has zero direct driver/masked calls
  expect_true(all(g$direct_padj[37:48] > 0.05))
  expect_equal(sum(g$de_class[37:48] %in% c("driver", "masked")), 0L)

  # Contrast forms match identically (NULL vs colname vs 3-char vs index)
  dde_null <- direct_vs_propagated_de(fx$expr, fx$network, ~ condition + batch, fx$col_data)
  expect_equal(dde_null$genes$direct_effect, g$direct_effect, tolerance = 1e-12)
})

test_that("differential_expression block_eb moderates variance and borrows block strength", {
  fx <- .simulate_gmrf_de_fixture()
  de_marg <- differential_expression(
    fx$expr, fx$network,
    design = ~ condition + batch, col_data = fx$col_data,
    method = "marginal"
  )
  de_eb <- differential_expression(
    fx$expr, fx$network,
    design = ~ condition + batch, col_data = fx$col_data,
    method = "block_eb"
  )
  expect_s3_class(de_eb, "gensbm_de")
  expect_gt(de_eb$df_post, de_eb$df_resid)
  expect_equal(nrow(de_eb$blocks), 4L)
  expect_equal(de_eb$genes$effect_marginal, de_marg$genes$effect, tolerance = 1e-12)

  # Null calibration under pure noise
  set.seed(7)
  null_expr <- matrix(rnorm(48 * 80), 48, 80, dimnames = list(fx$network$genes, paste0("N", 1:80)))
  cd_n <- data.frame(condition = factor(rep(c("A", "B"), each = 40)), batch = factor(rep(1:2, 40)))
  de_null <- differential_expression(null_expr, fx$network, ~ condition + batch, cd_n)
  expect_equal(sum(de_null$genes$padj <= 0.05), 0L)
})

test_that("block_differential_expression distinguishes coherent, discordant, and null blocks", {
  set.seed(202)
  N <- 45L
  M <- 80L
  cond <- factor(rep(c("ctrl", "tr"), each = M / 2L), levels = c("ctrl", "tr"))
  meta <- data.frame(cond = cond, stringsAsFactors = FALSE)
  is_tr <- as.numeric(cond == "tr")

  expr <- matrix(rnorm(N * M), N, M)
  # Block 1 (1..15): coherent positive shift across all genes
  f_b1 <- rnorm(M)
  expr[1:15, ] <- expr[1:15, ] * 0.5 + outer(rep(1, 15), 0.7 * f_b1 + 1.0 * is_tr)
  # Block 2 (16..30): discordant shift (half +1.2, half -1.2 -> eigengene cancels!)
  expr[16:22, ] <- expr[16:22, ] + outer(rep(1.2, 7), is_tr)
  expr[23:30, ] <- expr[23:30, ] + outer(rep(-1.2, 8), is_tr)
  # Block 3 (31..45): pure null
  rownames(expr) <- paste0("G", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))

  g <- rgraphtool::graph_create(N, directed = FALSE)
  rgraphtool::graph_add_edges(g, cbind(c(1:14, 16:29, 31:44), c(2:15, 17:30, 32:45)),
                              properties = list(weight = rep(0.5, 42)))
  net <- structure(
    list(method = "pcor_shrink", block_structure = "general", model = "sbm_flat",
         n_genes = N, genes = rownames(expr), blocks = rep(1:3, each = 15L),
         graph = g, edges = data.frame(from = c(1:14, 16:29, 31:44), to = c(2:15, 17:30, 32:45), weight = rep(0.5, 42)),
         state = rgraphtool::block_state(g, blocks = rep(1:3, each = 15L))),
    class = "gensbm_network"
  )

  bde <- block_differential_expression(
    expr, net, design = ~ cond, col_data = meta, n_rot = 399L, seed = 1L
  )
  expect_s3_class(bde, "gensbm_block_de")
  m <- bde$modules
  pat <- stats::setNames(m$pattern, m$module)
  expect_equal(unname(pat[["M1"]]), "coherent")
  expect_equal(unname(pat[["M2"]]), "discordant")
  expect_equal(unname(pat[["M3"]]), "unchanged")

  # Summarize external DESeq2-like table
  ext_tbl <- data.frame(
    row.names = bde$genes$gene,
    log2FoldChange = bde$genes$effect,
    stat = bde$genes$t_stat,
    padj = bde$genes$padj
  )
  blk_sum <- summarize_de_by_block(ext_tbl, net)
  expect_true(all(c("block", "module", "n_sig", "frac_sig", "enrichment_padj") %in% names(blk_sum)))
  expect_gt(blk_sum$frac_sig[blk_sum$module == "M1"], 0.8)
  expect_lt(blk_sum$frac_sig[blk_sum$module == "M3"], 0.2)
})

test_that("Network DE works end-to-end on real tcga_brca_example and renders all plots", {
  skip_if_not_installed("ggplot2")
  data(tcga_brca_example)
  expect_equal(dim(tcga_brca_example$expr), c(150L, 200L))

  net <- fit_expression_network(
    tcga_brca_example$expr,
    col_data = tcga_brca_example$col_data,
    design = ~ sample_type + age + tissue_site,
    method = "pcor_shrink",
    density = 0.03
  )
  dde <- direct_vs_propagated_de(
    tcga_brca_example$expr, net,
    design = ~ sample_type + age + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = c("sample_type", "tumor", "normal")
  )
  de_eb <- differential_expression(
    tcga_brca_example$expr, net,
    design = ~ sample_type + age + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = "sample_typetumor",
    method = "block_eb"
  )
  bde <- block_differential_expression(
    tcga_brca_example$expr, net,
    design = ~ sample_type + age + tissue_site,
    col_data = tcga_brca_example$col_data,
    contrast = "sample_typetumor",
    n_rot = 299L
  )

  expect_gt(sum(dde$genes$de_class == "driver"), 5L)
  expect_true(any(bde$modules$mv_padj <= 0.05))
  expect_match(paste(capture.output(print(dde)), collapse = "\n"), "gensbm_direct_de")
  expect_match(paste(capture.output(print(de_eb)), collapse = "\n"), "gensbm_de")
  expect_match(paste(capture.output(print(bde)), collapse = "\n"), "gensbm_block_de")

  p1 <- plot(dde, type = "direct_vs_marginal")
  p2 <- plot(de_eb, type = "volcano")
  p3 <- plot(bde, type = "blocks")
  for (p in list(p1, p2, p3)) {
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot_network_de(dde, type = "hierarchy", label_top = 8L, engine = "base"))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot_network_de(dde, type = "hierarchy", label_top = 8L), "ggplot")
  }
})

test_that("contrast names resolve through design terms, not column-name prefixes", {
  cd <- data.frame(
    sample = paste0("id", 1:20),
    sample_type = factor(rep(c("normal", "tumor"), each = 10L)),
    age = seq(40, 78, by = 2),
    stringsAsFactors = FALSE
  )
  # "sample" is a col_data column but not a design variable: must not
  # silently resolve to sample_typetumor
  expect_error(
    gensbm:::.resolve_contrast_vector(~ sample_type + age, cd, 20L, contrast = "sample"),
    "not a variable in the design"
  )
  lm_ok <- gensbm:::.resolve_contrast_vector(~ sample_type + age, cd, 20L,
                                             contrast = "sample_type")
  expect_equal(lm_ok$name, "sample_typetumor")
})

test_that("c(var, num, den) contrasts average over observed covariates", {
  set.seed(1L)
  cd <- data.frame(
    grp = factor(rep(c("a", "b"), each = 15L)),
    age = runif(30L, 20, 80),
    site = rep(c("x", "y", "z"), length.out = 30L),  # character covariate
    stringsAsFactors = FALSE
  )
  lm_i <- gensbm:::.resolve_contrast_vector(~ grp * age + site, cd, 30L,
                                            contrast = c("grp", "b", "a"))
  X <- lm_i$X
  expect_equal(unname(lm_i$c_vec[colnames(X) == "grpb"]), 1)
  expect_equal(unname(lm_i$c_vec[colnames(X) == "grpb:age"]), mean(cd$age))
  expect_true(all(lm_i$c_vec[!colnames(X) %in% c("grpb", "grpb:age")] == 0))

  # data-dependent bases are evaluated on the full data, not a 2-row copy
  lm_s <- gensbm:::.resolve_contrast_vector(~ grp + scale(age), cd, 30L,
                                            contrast = c("grp", "b", "a"))
  expect_equal(unname(lm_s$c_vec[colnames(lm_s$X) == "grpb"]), 1)
})

test_that("summarize_de_by_block gives p = 1 to blocks without hits and errors on no matches", {
  genes <- paste0("G", 1:12)
  g <- rgraphtool::graph_create(12L, directed = FALSE)
  net <- structure(
    list(genes = genes, n_genes = 12L, blocks = rep(1:3, each = 4L), graph = g,
         edges = data.frame(from = integer(0), to = integer(0)),
         state = list(blocks = rep(1:3, each = 4L))),
    class = "gensbm_network"
  )
  tbl <- data.frame(gene = genes, effect = rnorm(12),
                    padj = c(rep(0.001, 4L), rep(0.9, 8L)))
  out <- summarize_de_by_block(tbl, net)
  expect_equal(out$enrichment_pvalue[out$n_sig == 0L], c(1, 1))

  tbl_bad <- data.frame(effect = rnorm(12), padj = runif(12))  # default rownames
  expect_error(summarize_de_by_block(tbl_bad, net), "No de_table genes match")
})

test_that("block_eb local false sign rates do not collapse under the null", {
  N <- 120L; M <- 30L
  blocks <- rep(1:4, each = 30L)
  genes <- paste0("G", seq_len(N))
  net <- structure(
    list(genes = genes, n_genes = N, blocks = blocks,
         graph = rgraphtool::graph_create(N, directed = FALSE),
         edges = data.frame(from = integer(0), to = integer(0)),
         state = list(blocks = blocks)),
    class = "gensbm_network"
  )
  cd <- data.frame(cond = factor(rep(c("a", "b"), each = M / 2)))
  fr <- vapply(1:4, function(s) {
    set.seed(s)
    expr <- matrix(rnorm(N * M), N, M, dimnames = list(genes, NULL))
    de <- differential_expression(expr, net, ~ cond, cd, method = "block_eb")$genes
    expect_true(all(de$se_eb > 1e-3))
    mean(de$eb_lfsr < 0.05)
  }, numeric(1))
  expect_lt(mean(fr), 0.25)  # was ~0.5 when tau2 = 0 collapsed se_eb
})

test_that("direct effects with collinear neighbours use the exact conditional SE", {
  set.seed(12L)
  M <- 40L
  cond <- factor(rep(c("a", "b"), each = M / 2))
  nb <- rnorm(M) + 1.5 * (cond == "b")           # strongly DE neighbour
  y <- 0.6 * nb + rnorm(M) + 0.4 * (cond == "b")
  iso <- rnorm(M) + 2 * (cond == "b")             # significant, no neighbours
  expr <- rbind(G1 = y, G2 = nb, G3 = nb, G4 = iso)  # G2 and G3 identical
  g <- rgraphtool::graph_create(4L, directed = FALSE)
  rgraphtool::graph_add_edges(g, cbind(c(1L, 1L), c(2L, 3L)),
                              properties = list(weight = c(0.5, 0.5)))
  net <- structure(
    list(genes = rownames(expr), n_genes = 4L, blocks = c(1L, 1L, 1L, 2L), graph = g,
         edges = data.frame(from = c(1L, 1L), to = c(2L, 3L), weight = c(0.5, 0.5)),
         state = list(blocks = c(1L, 1L, 1L, 2L))),
    class = "gensbm_network"
  )
  dde <- direct_vs_propagated_de(expr, net, ~ cond, data.frame(cond = cond), cross_fit = FALSE)
  ref <- summary(stats::lm(y ~ cond + nb))$coefficients["condb", ]
  g1 <- dde$genes[dde$genes$gene == "G1", ]
  expect_equal(g1$direct_effect, unname(ref["Estimate"]), tolerance = 1e-8)
  expect_equal(g1$direct_se, unname(ref["Std. Error"]), tolerance = 1e-8)
  expect_equal(g1$n_neighbors, 1L)
  expect_equal(dde$genes$de_class[dde$genes$gene == "G4"], "unconditioned")
})

test_that("direct_vs_propagated_de cross-fits the conditioning neighbours", {
  set.seed(11)
  N <- 30L; M <- 80L
  cond <- factor(rep(c("a", "b"), each = M / 2L))
  cd <- data.frame(cond = cond)
  shift <- c(rep(2, 10L), rep(0, 20L))
  expr <- matrix(rnorm(N * M), N, M, dimnames = list(paste0("G", seq_len(N)), paste0("S", seq_len(M)))) +
    outer(shift, as.numeric(cond == "b"))
  # chains of linked genes, so that the network has edges to re-select
  for (i in 2:N) if (i %% 5L != 1L) expr[i, ] <- expr[i, ] + 0.7 * expr[i - 1L, ]
  net <- fit_expression_network(expr, col_data = cd, design = ~ cond, method = "pcor_shrink",
                                density = 0.1, nested = FALSE)

  cf <- direct_vs_propagated_de(expr, net, ~ cond, cd)
  expect_true(cf$cross_fit)
  expect_equal(cf$folds, 2L)
  # reproducible for a seed, and the caller's random state is left alone
  set.seed(3); r1 <- runif(1)
  set.seed(3); cf2 <- direct_vs_propagated_de(expr, net, ~ cond, cd); r2 <- runif(1)
  expect_equal(cf2$genes$direct_effect, cf$genes$direct_effect)
  expect_equal(r1, r2)
  expect_false(isTRUE(all.equal(
    direct_vs_propagated_de(expr, net, ~ cond, cd, seed = 2L)$genes$direct_pvalue,
    cf$genes$direct_pvalue
  )))

  # the marginal test does not depend on cross-fitting
  plain <- direct_vs_propagated_de(expr, net, ~ cond, cd, cross_fit = FALSE)
  expect_false(plain$cross_fit)
  expect_equal(plain$genes$marginal_effect, cf$genes$marginal_effect)
  expect_false(isTRUE(all.equal(plain$genes$direct_effect, cf$genes$direct_effect)))

  # a design that cannot be estimated in every fold is an error, not a fallback
  cd$rare <- factor(c("x", rep("y", M - 1L)))
  expect_error(direct_vs_propagated_de(expr, net, ~ cond + rare, cd), "could not split")
  expect_error(direct_vs_propagated_de(expr, net, ~ cond, cd, folds = 1L), "at least 2")
  expect_error(direct_vs_propagated_de(expr, net, ~ cond, cd, edge_factor = 0.5), "at least 1")

  # the test is Stouffer's z over the folds, and more edges change the fit
  expect_equal(cf$edge_factor, 2)
  expect_equal(cf$genes$direct_pvalue, 2 * stats::pnorm(-abs(cf$genes$direct_t)))
  one <- direct_vs_propagated_de(expr, net, ~ cond, cd, edge_factor = 1)
  expect_true(mean(one$genes$n_neighbors) < mean(cf$genes$n_neighbors))
})
