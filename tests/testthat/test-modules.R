test_that("module_eigengenes tracks block factors for states and vectors", {
  set.seed(99)
  N <- 30L
  M <- 40L
  f1 <- rnorm(M)
  f2 <- rnorm(M)
  expr <- rbind(
    matrix(rep(f1, each = 10L), nrow = 10L) + matrix(rnorm(10L * M, sd = 0.3), nrow = 10L),
    matrix(rep(f2, each = 10L), nrow = 10L) + matrix(rnorm(10L * M, sd = 0.3), nrow = 10L),
    matrix(rnorm(10L * M), nrow = 10L)
  )
  # Flip sign of first gene in block 1 to verify sign alignment
  expr[1L, ] <- -expr[1L, ]
  rownames(expr) <- paste0("G", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))

  blocks <- c(rep(1L, 10L), rep(2L, 10L), rep(3L, 10L))
  me <- module_eigengenes(expr, blocks, min_module_size = 5L)
  expect_equal(dim(me$eigengenes), c(M, 3L))
  expect_gt(abs(cor(me$eigengenes[, "ME1"], f1)), 0.95)
  expect_gt(abs(cor(me$eigengenes[, "ME2"], f2)), 0.95)
  expect_gt(me$pve[["ME1"]], 0.7)

  # Also works directly with rgraphtool dynamics reconstruction
  g <- rgraphtool::graph_create(20L, directed = FALSE)
  rgraphtool::graph_add_edges(g, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
  S <- rgraphtool::simulate_normal_dynamics(g, weights = 0.4, sigma = 0.8,
                                            n_samples = 60L, burnin = 80L,
                                            mode = "equilibrium")
  st <- rgraphtool::pseudo_normal_block_state(S, positive = TRUE, nested = TRUE)
  rec <- rgraphtool::reconstruct_dynamics(st, niter = 8L, sbm = TRUE)
  me_rec <- module_eigengenes(S, rec, min_module_size = 1L)
  expect_equal(nrow(me_rec$eigengenes), 60L)
  expect_gte(ncol(me_rec$eigengenes), 1L)
})

test_that("hub_genes computes exact intramodular strength and caps top_n per block", {
  edges <- data.frame(
    from = c(1L, 1L, 2L, 4L, 4L, 5L, 1L),
    to   = c(2L, 3L, 3L, 5L, 6L, 6L, 4L),
    weight = c(0.8, 0.7, 0.6, 0.9, 0.8, 0.7, 0.2)
  )
  blocks <- c(1L, 1L, 1L, 2L, 2L, 2L)

  hubs <- hub_genes(edges, blocks = blocks)
  expect_equal(nrow(hubs), 6L)

  g1 <- hubs[hubs$gene == "G1", ]
  expect_equal(g1$k_in, 1.5, tolerance = 1e-12)
  expect_equal(g1$k_out, 0.2, tolerance = 1e-12)
  expect_equal(g1$k_total, 1.7, tolerance = 1e-12)
  expect_equal(g1$k_in_frac, 1.5 / 1.7, tolerance = 1e-12)
  expect_equal(g1$deg_in, 2L)
  expect_equal(g1$deg_total, 3L)

  top1 <- hub_genes(edges, blocks = blocks, top_n = 1L)
  expect_equal(nrow(top1), 2L)
  expect_equal(top1$gene, c("G1", "G4"))
})

test_that("correlate_eigengenes associates modules with numeric and binary traits", {
  set.seed(11)
  M <- 30L
  me <- matrix(rnorm(M * 2L), nrow = M, ncol = 2L,
               dimnames = list(paste0("S", seq_len(M)), c("ME1", "ME2")))
  traits <- data.frame(
    cont = me[, 1L] * 2 + rnorm(M, sd = 0.25),
    cond = factor(ifelse(me[, 2L] > 0, "high", "low")),
    flag = me[, 1L] > 0,
    ignored = factor(rep(c("A", "B", "C"), length.out = M))
  )

  expect_warning(
    assoc <- correlate_eigengenes(me, traits),
    "Skipped non-binary non-numeric trait columns"
  )
  expect_s3_class(assoc, "gensbm_eigengene_traits")
  expect_equal(dim(assoc$cor), c(2L, 3L))
  expect_gt(abs(assoc$cor["ME1", "cont"]), 0.9)
  expect_lt(assoc$padj["ME1", "cont"], 1e-6)
  expect_lt(assoc$padj["ME2", "cond"], 1e-3)
  expect_equal(nrow(assoc$table), 6L)
})

test_that("module_eigengenes tolerates a block of constant genes", {
  set.seed(3L)
  expr <- matrix(rnorm(9 * 20), 9, 20)
  expr[7:9, ] <- 5
  me <- module_eigengenes(expr, rep(1:3, each = 3L))
  expect_equal(ncol(me$eigengenes), 3L)
  expect_true(all(is.finite(me$eigengenes)))
})

test_that("correlate_eigengenes aligns trait rows and keeps trait names", {
  set.seed(4L)
  me <- matrix(rnorm(40), 20, 2, dimnames = list(paste0("S", 1:20), c("ME1", "ME2")))
  tr <- data.frame(`my trait` = me[, 1] + rnorm(20, sd = 0.1), check.names = FALSE,
                   row.names = rownames(me))
  res <- correlate_eigengenes(me, tr)
  res_perm <- correlate_eigengenes(me, tr[rev(rownames(tr)), , drop = FALSE])
  expect_true("my trait" %in% colnames(res$cor))
  expect_equal(res_perm$cor, res$cor)
  expect_gt(res$cor["ME1", "my trait"], 0.9)
  bad <- tr
  rownames(bad) <- paste0("X", 1:20)
  expect_error(correlate_eigengenes(me, bad), "do not match")
})
