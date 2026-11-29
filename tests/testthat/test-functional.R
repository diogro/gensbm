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
  me <- module_eigengenes(sim$X, fm$modules, min_size = 5L)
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
  expect_equal(as.integer(table(pos$genes$module, side) > 0), c(1L, 0L, 0L, 1L))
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
