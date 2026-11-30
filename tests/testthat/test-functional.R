sim_functional <- function(N = 180L, M = 100L, flip = FALSE) {
  g <- matrix(rnorm(3 * M), 3, M)
  a <- runif(9, 0.6, 0.9)
  if (flip) a <- a * rep(c(1, -1, 1), 3)
  f <- a * g[rep(1:3, each = 3), ] + sqrt(1 - a^2) * matrix(rnorm(9 * M), 9, M)
  b <- rep(1:9, each = N / 9)
  lam <- runif(N, 0.6, 0.85)
  X <- lam * f[b, ] + sqrt(1 - lam^2) * matrix(rnorm(N * M), N, M)
  rownames(X) <- sprintf("g%03d", seq_len(N)); colnames(X) <- sprintf("s%03d", seq_len(M))
  list(X = X, blocks = b, programs = rep(1:3, each = N / 3))
}

test_that("fit_functional_modules recovers planted modules and programs", {
  set.seed(1)
  sim <- sim_functional()
  fm <- fit_functional_modules(sim$X, chains = 4, sweeps = 100, thin = 5)
  expect_s3_class(fm, "gensbm_functional_modules")
  expect_equal(nrow(fm$genes), 180L)
  expect_gt(rgraphtool::partition_overlap(fm$genes$module, sim$blocks), 0.95)
  expect_gt(rgraphtool::partition_overlap(fm$modules, sim$blocks), 0.95)
  expect_gte(sum(fm$levels$level1$robust), 8L)
  expect_gt(fm$summary$genes_in_robust[1], 0.85)
  expect_gt(fm$shared, 0.95)
  # programs join modules of the same top factor
  prog <- fm$genes$level2
  ok <- !is.na(prog)
  expect_gt(mean(ok), 0.6)
  expect_true(all(tapply(sim$programs[ok], prog[ok], function(v) length(unique(v))) == 1L))
  # too few programs to score
  expect_true(is.na(fm$summary$genes_in_robust[2]))
  # eigengenes and loadings of the reported modules
  expect_equal(ncol(fm$eigengenes$eigengenes), nrow(fm$levels$level1))
  expect_equal(rownames(fm$eigengenes$eigengenes), colnames(sim$X))
  expect_true(all(abs(fm$genes$loading[!is.na(fm$genes$module)]) > 0.3))
  expect_output(print(fm), "robust across chains")
  # the reported modules are the consensus pooled over the chains
  pooled <- rgraphtool::block_factor_labels(fm$posterior, level = 1L, chain = "all", sample = "consensus")
  expect_equal(rgraphtool::partition_overlap(fm$modules, pooled), 1)
  # per-chain diagnostics over the kept sweeps
  cd <- fm$chain_diagnostics
  expect_equal(cd$chain, 1:4)
  expect_named(cd, c("chain", "log_posterior", "rise", "sd", "blocks", "agreement"))
  expect_equal(max(cd$log_posterior), 0)
  expect_true(all(cd$sd > 0) && all(is.finite(cd$rise)))
  expect_true(all(cd$agreement > 0.9))
  expect_null(fm$reference_chain)
  expect_output(print(fm), "log posterior spread")
  # a chain that was still climbing is said so
  rising <- fm
  rising$chain_diagnostics$rise <- 10 * rising$chain_diagnostics$sd
  expect_output(print(rising), "still improving")
  # enrichment takes the fit directly, keeping module ids
  sets <- list(prog1 = rownames(sim$X)[sim$programs == 1], mod2 = rownames(sim$X)[sim$blocks == 2])
  en <- enrich_modules(fm, sets)
  top <- en$table[en$table$term == "mod2", ][1, ]
  expect_equal(top$module, paste0("M", fm$genes$module[sim$blocks == 2][1]))
  expect_equal(en$universe_size, 180L)
  enp <- enrich_modules(fm, sets, level = 1L)
  expect_equal(enp$table$module[enp$table$term == "prog1"][1], paste0("M", fm$genes$level2[1]))
  expect_error(enrich_modules(fm, sets, level = 5L), "not in the fit")
  expect_error(enrich_modules(fm, sets, blocks = fm$modules), "cannot be combined")
  # the block vector feeds other functions
  me <- module_eigengenes(sim$X, fm$modules, min_module_size = 5L)
  expect_equal(ncol(me$eigengenes), 9L)
})

test_that("fit_functional_modules finds nothing in noise and reports matched noise", {
  set.seed(2)
  X <- matrix(rnorm(200 * 15), 200, 15, dimnames = list(sprintf("g%03d", 1:200), NULL))
  fm <- fit_functional_modules(X, chains = 4, sweeps = 60, thin = 5)
  expect_equal(nrow(fm$levels$level1), 0L)
  expect_true(all(is.na(fm$genes$module)))
  expect_true(is.finite(fm$noise_shared))      # 200 genes on 14 df: checked by default
  expect_lt(fm$shared, 3 * fm$noise_shared + 0.05)
  expect_output(print(fm), "no shared structure")
  expect_equal(ncol(fm$eigengenes$eigengenes), 0L)
})

test_that("positive loadings split anti-correlated genes, joined by a program", {
  set.seed(3); M <- 100L
  f <- rnorm(M)
  X <- rbind(t(replicate(20, 0.8 * f + 0.6 * rnorm(M))), t(replicate(20, -0.8 * f + 0.6 * rnorm(M))))
  rownames(X) <- sprintf("g%02d", 1:40)
  side <- rep(1:2, each = 20)
  free <- fit_functional_modules(X, chains = 3, sweeps = 60, thin = 5, null_check = FALSE)
  pos <- fit_functional_modules(X, positive = TRUE, chains = 3, sweeps = 60, thin = 5, null_check = FALSE)
  expect_equal(length(unique(free$genes$module)), 1L)
  expect_true(all(free$genes$loading[side == 1] * free$genes$loading[side == 2][1] < 0))
  # Every module lies on one side. The two sides are exact mirror images, so
  # each module's driver is almost its program's driver, and the posterior
  # also holds states that split a side into two such modules.
  tab <- table(pos$genes$module, side) > 0
  expect_true(all(rowSums(tab) == 1L))
  expect_true(all(colSums(tab) >= 1L))
  expect_equal(length(unique(pos$genes$level2)), 1L)
  expect_true(is.na(free$noise_shared))
})

test_that("fit_functional_modules validates its arguments and uses the design", {
  set.seed(4)
  sim <- sim_functional(N = 90L, M = 60L)
  expect_error(fit_functional_modules(sim$X, chains = 1), "at least 2")
  expect_error(fit_functional_modules(sim$X, sweeps = 10, thin = 10), "at least 2 samples")
  X0 <- sim$X; X0[1, ] <- 1
  expect_error(fit_functional_modules(X0, chains = 2, sweeps = 20), "zero variance")
  # a batch effect shared by all genes is removed by the design
  batch <- rep(c(0, 1), each = 30)
  Xb <- sim$X + 3 * matrix(batch, 90, 60, byrow = TRUE)
  cd <- data.frame(batch = factor(batch), row.names = colnames(Xb))
  fm <- fit_functional_modules(Xb, col_data = cd, design = ~ batch, chains = 3, sweeps = 80, thin = 5)
  expect_equal(fm$df_resid, 58L)
  expect_gt(rgraphtool::partition_overlap(fm$modules, sim$blocks), 0.9)
})

test_that("block-level DE and CILP take functional modules as blocks", {
  set.seed(5)
  sim <- sim_functional(N = 90L, M = 80L)
  X <- sim$X
  grp <- rep(c(0, 1), each = 40)
  up <- sim$blocks == sim$blocks[1]
  X[up, ] <- X[up, ] + outer(rep(1.5, sum(up)), grp)
  # three genes on a driver of their own: a module too small to be reported
  small <- rnorm(80)
  X <- rbind(X, t(replicate(3, 0.9 * small + sqrt(1 - 0.81) * rnorm(80))))
  rownames(X)[91:93] <- sprintf("small%d", 1:3)
  cd <- data.frame(grp = factor(grp), row.names = colnames(X))
  fm <- fit_functional_modules(X, col_data = cd, design = ~ grp, chains = 3, sweeps = 80, thin = 5,
                               null_check = FALSE)
  reported <- sort(unique(stats::na.omit(fm$genes$module)))
  expect_true(any(is.na(fm$genes$module)))

  # unassigned genes get labels of their own and never form a block
  lab <- gensbm:::.functional_block_vector(fm)
  expect_false(anyNA(lab))
  expect_equal(sort(unique(lab[!is.na(fm$genes$module)])), reported)
  expect_true(all(table(lab[is.na(fm$genes$module)]) == 1L))
  expect_error(gensbm:::.functional_block_vector(fm, genes = c("nope", rownames(X))), "not in the functional")

  bde <- block_differential_expression(X, fm, design = ~ grp, col_data = cd, n_rot = 499L,
                                       min_module_size = 5L)
  expect_setequal(bde$modules$block, reported)
  up_mod <- unique(fm$genes$module[up]); up_mod <- up_mod[!is.na(up_mod)]
  expect_true(all(bde$modules$pattern[bde$modules$block %in% up_mod] == "coherent"))

  de <- differential_expression(X, fm, design = ~ grp, col_data = cd, method = "block_eb")
  expect_equal(de$genes$gene, fm$genes$gene)
  expect_equal(de$genes$block, as.integer(fm$genes$module))
  expect_setequal(de$blocks$block, reported)
  sm <- summarize_de_by_block(de, fm)
  expect_setequal(sm$block, reported)
  expect_error(direct_vs_propagated_de(X, fm, design = ~ grp, col_data = cd), "no edges")

  # CILP matches genes by name, whatever the row order of expr
  cl <- fit_cilp(X, blocks = fm, formula = ~ grp, col_data = cd, scope = "blocks",
                 pair_source = "all", strata = "grp")
  expect_setequal(cl$results$block, reported)
  perm <- sample(nrow(X))
  cl2 <- fit_cilp(X[perm, ], blocks = fm, formula = ~ grp, col_data = cd, scope = "blocks",
                  pair_source = "all", strata = "grp")
  expect_equal(cl2$results$estimate[order(cl2$results$block)],
               cl$results$estimate[order(cl$results$block)])
})

test_that("fit_layered_functional_modules shares modules and describes them per condition", {
  set.seed(1)
  M <- 100L
  cond <- rep(c("a", "b"), each = M / 2L)
  f <- matrix(rnorm(3 * M), 3, M)
  # module 3 holds together in condition "a" only; "b" has a higher mean and variance
  strength <- rbind(rep(0.8, M), rep(0.8, M), ifelse(cond == "a", 0.85, 0))
  b <- rep(1:3, each = 12L)
  expr <- strength[b, ] * f[b, ] + sqrt(1 - strength[b, ]^2) * matrix(rnorm(36L * M), 36L, M)
  expr[, cond == "b"] <- 2 * expr[, cond == "b"] + 3
  dimnames(expr) <- list(sprintf("g%02d", 1:36), sprintf("s%03d", 1:M))
  cd <- data.frame(cond = cond, row.names = colnames(expr))

  lfm <- fit_layered_functional_modules(expr, condition = "cond", col_data = cd,
                                        chains = 3, sweeps = 80, thin = 5)
  expect_s3_class(lfm, c("gensbm_layered_functional_modules", "gensbm_functional_modules"))
  expect_equal(lfm$layer_names, c("a", "b"))
  expect_equal(unname(lfm$layer_df), c(49L, 49L))
  expect_equal(lfm$df_resid, 98L)
  # the module that holds together in one condition only is kept whole:
  # every gene has one loading per condition
  expect_gt(rgraphtool::partition_overlap(lfm$modules, b), 0.95)
  expect_equal(rownames(lfm$eigengenes$eigengenes), unlist(lfm$layer_samples, use.names = FALSE))

  # the condition-specific module is coherent in "a" only
  cm <- lfm$condition_modules
  m3 <- as.integer(names(which.max(table(lfm$genes$module[b == 3L]))))
  row3 <- cm[cm$module == m3, ]
  expect_gt(row3$coherence_a, 0.5)
  # below the share of variance on the first principal component, not zero
  i3 <- which(lfm$genes$module == m3)
  sv3 <- svd(lfm$layer_residuals$b[i3, ] - rowMeans(lfm$layer_residuals$b[i3, ]))$d
  expect_lt(row3$coherence_b, sv3[1]^2 / sum(sv3^2))
  expect_lt(row3$coherence_b, 0.2)
  expect_true(all(cm$coherence_a[cm$module != m3] > 0.4))
  expect_true(all(cm$coherence_b[cm$module != m3] > 0.4))
  # loadings come from the model, per condition; kme from the eigengenes
  expect_true(all(c("loading_a", "loading_b", "kme_a", "kme_b", "kme") %in% names(lfm$genes)))
  expect_false("loading" %in% names(lfm$genes))
  expect_equal(lfm$genes$loading_a, unname(lfm$factor_loadings$loading[, "a"]))
  in1 <- which(lfm$genes$module != m3)
  expect_gt(stats::cor(lfm$genes$loading_a[in1], lfm$genes$kme_a[in1]), 0.5)
  expect_lt(mean(abs(lfm$genes$loading_b[b == 3L & lfm$genes$module %in% m3])),
            mean(abs(lfm$genes$kme_b[b == 3L & lfm$genes$module %in% m3])))
  g3 <- lfm$genes[b == 3L & lfm$genes$module %in% m3, ]
  expect_gt(mean(abs(g3$loading_a)), 0.7)
  expect_lt(mean(abs(g3$loading_b)), 0.25)
  expect_gt(row3$found_a, 0.5)
  # condition "a" is the more modular one
  cs <- lfm$condition_summary
  expect_equal(cs$condition, c("a", "b"))
  expect_gt(cs$modularity[1], cs$modularity[2] + 0.05)
  expect_lt(abs(row3$modularity_b), 0.02)
  expect_gt(row3$modularity_a, 0.05)
  # contributions sum to Q, and match the dense definition on squared correlations
  expect_equal(sum(cm$modularity_a) - sum(is.na(lfm$genes$module)) * 0, cs$modularity[1],
               tolerance = if (anyNA(lfm$genes$module)) 0.01 else 1e-10)
  Ra <- stats::cor(t(expr[, cond == "a"]))^2
  diag(Ra) <- 0
  lab <- lfm$genes$module
  q_dense <- vapply(cm$module, function(id) {
    i <- which(lab == id)
    sum(Ra[i, i]) / sum(Ra) - (sum(Ra[i, ]) / sum(Ra))^2
  }, numeric(1))
  expect_equal(cm$modularity_a, q_dense, tolerance = 1e-8)
  expect_gt(cs$variance_explained[1], cs$variance_explained[2] + 0.1)
  expect_equal(lfm$posterior$layer_names, c("a", "b"))
  expect_equal(dim(lfm$module_cor$a), c(nrow(cm), nrow(cm)))
  expect_output(print(lfm), "across 2 conditions")

  # the difference in modularity: global and for the one-condition module
  dm <- differential_modularity(lfm, n_perm = 199L, seed = 1L)
  expect_s3_class(dm, "gensbm_differential_modularity")
  expect_equal(dm$layers, c("a", "b"))
  expect_equal(dm$global$modularity_a, cs$modularity[1])
  expect_equal(dm$global$delta, cs$modularity[2] - cs$modularity[1])
  expect_lt(dm$global$pvalue, 0.05)
  r3 <- dm$modules[dm$modules$module == m3, ]
  expect_lt(r3$delta, 0)
  expect_lte(r3$padj, 0.05)
  expect_equal(r3$modularity_b - r3$modularity_a, r3$delta)
  expect_setequal(dm$modules$module, cm$module)
  # reproducible, the caller's random state untouched, direction follows `layers`
  set.seed(3); u1 <- runif(1)
  set.seed(3); dm2 <- differential_modularity(lfm, n_perm = 199L, seed = 1L); u2 <- runif(1)
  expect_equal(dm2$modules$pvalue, dm$modules$pvalue)
  expect_equal(u1, u2)
  rev <- differential_modularity(lfm, layers = c("b", "a"), n_perm = 199L, seed = 1L)
  expect_equal(rev$global$delta, -dm$global$delta)
  expect_output(print(dm), "b against a")
  # split-sample test of the global difference
  sp <- differential_modularity(lfm, n_perm = 99L, seed = 1L, split = TRUE)
  expect_equal(nrow(sp$halves), 2L)
  expect_true(all(sp$halves$delta < 0))
  expect_lt(sp$global$z_split, 0)
  expect_equal(sp$global$pvalue_split, 2 * stats::pnorm(-abs(sp$global$z_split)))
  expect_equal(sp$global$z_split, sum(sp$halves$z) / sqrt(2))
  expect_setequal(sp$modules$module, cm$module)
  expect_null(dm$halves)
  expect_output(print(sp), "split-sample test")
  old <- lfm; old$settings <- NULL
  expect_error(differential_modularity(old, split = TRUE), "no settings")

  # same condition twice: no difference
  same <- lfm
  same$layer_residuals$b <- same$layer_residuals$a[, sample(ncol(same$layer_residuals$a))]
  expect_equal(differential_modularity(same, n_perm = 49L, seed = 1L)$global$delta, 0)
  expect_error(differential_modularity(lfm, layers = c("a", "z")), "two different conditions")
  expect_error(differential_modularity(lfm, n_perm = 5L), "at least 19")
  no_res <- lfm; no_res$layer_residuals <- NULL
  expect_error(differential_modularity(no_res), "keep_residuals")
  expect_error(differential_modularity(list()), "fit_layered_functional_modules")

  # a list of matrices gives the same layers; the fit works as blocks
  lst <- list(a = expr[, cond == "a"], b = expr[, cond == "b"])
  l2 <- fit_layered_functional_modules(lst, chains = 2, sweeps = 40, thin = 5, independent = FALSE)
  expect_null(l2$independent)
  expect_false(any(grepl("^found_", names(l2$condition_modules))))
  expect_equal(unname(l2$layer_df), c(49L, 49L))
  cl <- fit_cilp(expr, blocks = lfm, formula = ~ cond, col_data = cd, strata = "cond",
                 scope = "blocks", pair_source = "all")
  expect_equal(cl$results$direction[cl$results$block == m3], "decoherent")

  expect_error(fit_layered_functional_modules(unname(expr), condition = cond, chains = 2, sweeps = 40),
               "gene names")
  expect_error(fit_layered_functional_modules(expr[, c(1:3, 51:100)], condition = cond[c(1:3, 51:100)],
                                              chains = 2, sweeps = 40), "fewer than 3")
})

test_that("functional modules have table and plot methods", {
  set.seed(4)
  sim <- sim_functional(N = 90L, M = 80L)
  fm <- fit_functional_modules(sim$X, chains = 2, sweeps = 60, thin = 5)
  expect_identical(as_data_frame(fm, "genes"), fm$genes)
  expect_identical(as_data_frame(fm, "modules"), fm$levels$level1)
  expect_identical(as_data_frame(fm, "modules", level = 1L), fm$levels$level2)
  expect_error(as_data_frame(fm, "edges"), "no edges")
  expect_error(as_data_frame(fm, "modules", level = 9L), "level must be")

  cond <- rep(c("a", "b"), each = 40L)
  lfm <- fit_layered_functional_modules(sim$X, condition = cond, chains = 2, sweeps = 60,
                                        thin = 5, independent = FALSE)
  mods <- as_data_frame(lfm, "modules")
  expect_equal(mods$group, lfm$levels$level1$group)
  expect_true(all(c("coherence_a", "coherence_b", "modularity_a", "modularity_b") %in% names(mods)))
  expect_equal(mods$coherence_a,
               lfm$condition_modules$coherence_a[match(mods$group, lfm$condition_modules$module)])

  skip_if_not_installed("ggplot2")
  for (type in c("correlation", "loadings", "eigengenes")) {
    expect_s3_class(plot(fm, type = type), "ggplot")
  }
  # the heatmap holds one cell per pair of drawn genes, and thins large fits
  n_mod <- sum(!is.na(fm$genes$module))
  expect_equal(nrow(plot(fm, type = "correlation")$data), n_mod^2)
  small <- plot(fm, type = "correlation", max_genes = 30L)$data
  expect_lt(nrow(small), n_mod^2)
  expect_true(all(abs(small$cor) <= 1 + 1e-12))
  bare <- fit_functional_modules(sim$X, chains = 2, sweeps = 20, thin = 5, keep_residuals = FALSE)
  expect_null(bare$residuals)
  expect_error(plot(bare, type = "correlation"), "keep_residuals")
  expect_s3_class(plot(lfm, type = "correlation"), "ggplot")
  expect_error(plot(fm, type = "coherence"), "layered")
  for (type in c("coherence", "loadings", "eigengenes")) {
    expect_s3_class(plot(lfm, type = type), "ggplot")
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (type in c("correlation", "loadings", "eigengenes")) {
    expect_false(inherits(plot(fm, type = type, engine = "base"), "ggplot"))
  }
  for (type in c("correlation", "loadings", "eigengenes", "coherence")) {
    before <- graphics::par(c("mar", "mfrow", "oma"))
    expect_false(inherits(plot(lfm, type = type, engine = "base"), "ggplot"))
    expect_identical(graphics::par(c("mar", "mfrow", "oma")), before)
  }
  p <- plot_functional_modules(lfm, type = "coherence", layers = "b")
  expect_equal(levels(p$data$condition), "b")
  expect_error(plot(lfm, type = "loadings", layers = "a"), "two conditions")
  expect_error(plot(lfm, layers = "zzz"), "conditions of the fit")
})
