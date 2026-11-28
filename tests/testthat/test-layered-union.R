# Layered graphs over the union of genes measured in each condition.

union_sim <- function(n_a = 80L, n_b = 80L, seed = 11L) {
  set.seed(seed)
  N <- 36L  # 24 shared, 6 only in "ctrl", 6 only in "treat"
  Om <- matrix(0, N, N)
  for (g in list(1:12, 13:24, 25:36)) {
    for (k in seq_along(g)) {
      i <- g[k]
      j <- g[(k %% length(g)) + 1L]
      Om[i, j] <- Om[j, i] <- -0.35
    }
  }
  Om[3, 27] <- Om[27, 3] <- -0.35
  Om[15, 33] <- Om[33, 15] <- -0.35
  diag(Om) <- rowSums(abs(Om)) + 0.3
  sim <- function(n) {
    x <- t(matrix(stats::rnorm(n * N), n) %*% chol(solve(Om)))
    rownames(x) <- paste0("G", seq_len(N))
    x
  }
  list(ctrl = sim(n_a)[-(31:36), ], treat = sim(n_b)[-(25:30), ])
}

test_that("union graphs keep every gene and record where it was measured", {
  x <- union_sim()
  lg <- build_layered_expression_graph(x, density = 0.1, genes = "union")
  expect_equal(lg$n_genes, 36L)
  expect_identical(lg$genes_mode, "union")
  gp <- lg$gene_present
  expect_equal(dim(gp), c(36L, 2L))
  expect_equal(colSums(gp), c(ctrl = 30, treat = 30))
  expect_equal(sum(rowSums(gp) == 2), 24L)
  expect_equal(lg$layer_stats$n_genes, c(30L, 30L))
  # every edge joins genes measured in its layer
  ed <- lg$edges
  expect_true(all(gp[cbind(ed$from, ed$layer)] & gp[cbind(ed$to, ed$layer)]))
  # union-edge values are NA where a layer does not measure both genes
  ue <- lg$union_edges
  meas <- gp[ue$from, , drop = FALSE] & gp[ue$to, , drop = FALSE]
  expect_identical(unname(is.na(ue$z)), unname(!meas))
  expect_false(any(ue$present & !meas))
  expect_output(print(lg), "union; 24 in all layers")

  lg_i <- build_layered_expression_graph(x, density = 0.1)
  expect_equal(lg_i$n_genes, 24L)
  expect_true(all(lg_i$gene_present))
})

test_that("union and intersect agree when every gene is shared", {
  x <- union_sim()
  shared <- lapply(x, function(m) m[intersect(rownames(x$ctrl), rownames(x$treat)), ])
  a <- build_layered_expression_graph(shared, density = 0.1)
  b <- build_layered_expression_graph(shared, density = 0.1, genes = "union")
  expect_identical(a$edges, b$edges)
  expect_identical(a$union_edges, b$union_edges)
  expect_error(build_layered_expression_graph(lapply(x, unname), genes = "union"),
               "gene names")
})

test_that("the shared-gene view re-estimates both layers on the shared genes", {
  x <- union_sim()
  lg <- build_layered_expression_graph(x, density = 0.1, genes = "union")
  sv <- gensbm:::.shared_view(lg)
  expect_equal(sv$n_genes, 24L)
  expect_identical(sv$genes, lg$genes[sv$map])
  expect_true(all(sv$gene_present))
  # same as building on the shared genes directly with the same intensity
  shared <- lapply(x, function(m) m[sv$genes, ])
  direct <- gensbm:::.assemble_layered_graph(
    genes = sv$genes, layer_names = names(x), gidx = list(1:24, 1:24),
    z_list = sv$residuals, r_list = sv$scaled_residuals, e_list = sv$residual_matrices,
    raw_mats = sv$raw_matrices, df_vec = sv$layer_stats$df_resid,
    method_all = "pcor_shrink", density = 0.1, shrinkage = "common", dyn = list(),
    lambda = lg$layer_stats$lambda[1L])
  expect_identical(sv$edges, direct$edges)
  expect_identical(nrow(sv$scaled_residuals$ctrl), 24L)
})

test_that("differential_edges flags edges of one-condition genes as new or dropped", {
  x <- union_sim()
  lg <- build_layered_expression_graph(x, density = 0.1, genes = "union")
  de <- differential_edges(lg, n_perm = 30L, seed = 1L)
  gp <- lg$gene_present
  both <- de$measured == "both"
  expect_true(all(gp[de$from[both], ] & gp[de$to[both], ]))
  expect_true(all(is.finite(de$pvalue[both])))
  new <- de$status == "new"
  dropped <- de$status == "dropped"
  expect_true(any(new) && any(dropped))
  expect_true(all(de$measured[new] == "b_only") && all(de$measured[dropped] == "a_only"))
  expect_true(all(is.na(de$padj[new | dropped])))
  # a new edge touches a gene not measured in ctrl, and is an edge of treat
  expect_true(all(!gp[de$from[new], "ctrl"] | !gp[de$to[new], "ctrl"]))
  treat_keys <- with(lg$edges[lg$edges$layer == 2L, ], paste(from, to))
  expect_true(all(paste(de$from[new], de$to[new]) %in% treat_keys))
  expect_equal(sum(new | dropped), sum(!both))
  expect_identical(de$from_gene, lg$genes[de$from])
  expect_equal(p.adjust(de$pvalue[both], "BH"), de$padj[both])
})

test_that("differential_hubs and module_rewiring report shared and one-sided genes", {
  x <- union_sim()
  lg <- build_layered_expression_graph(x, density = 0.1, genes = "union")
  blocks <- rep(1:3, each = 12L)
  dh <- differential_hubs(lg, blocks = blocks, n_perm = 20L, seed = 2L)
  expect_equal(nrow(dh), 36L)
  expect_equal(as.vector(table(dh$measured)[c("a_only", "b_only", "both")]), c(6L, 6L, 24L))
  a_only <- dh$measured == "a_only"
  expect_true(all(is.na(dh$k_in_b[a_only])) && all(is.finite(dh$k_in_a[a_only])))
  expect_true(all(is.na(dh$pvalue_k_in[!dh$measured == "both"])))
  expect_setequal(dh$gene[a_only], paste0("G", 25:30))

  mr <- module_rewiring(lg, blocks = blocks, n_perm = 20L, seed = 3L)
  expect_true(all(c("size", "size_shared", "n_measured_ctrl", "n_measured_treat") %in% names(mr)))
  # module 3 has no gene measured in both conditions, so no overlap to measure
  expect_false(3L %in% mr$block)
  m1 <- mr[mr$block == 1L, ]
  expect_equal(c(m1$size, m1$size_shared, m1$n_measured_ctrl, m1$n_measured_treat),
               c(12L, 12L, 12L, 12L))
})

test_that("union fits pass gene presence to the independent-layers model", {
  x <- union_sim()
  lg <- build_layered_expression_graph(x, density = 0.1, genes = "union")
  set.seed(4L)
  fit <- fit_layered_expression_network(lg, blocks = "general", layers_mode = "independent",
                                        nested = FALSE, nruns = 2L)
  expect_length(fit$blocks, 36L)
  expect_false(is.null(fit$state$present))
  expect_equal(colSums(fit$state$present), c(30, 30))
  expect_equal(fit$entropy, rgraphtool::layered_description_length(fit$state))
  expect_equal(nrow(fit$eigengenes$ctrl$eigengenes), ncol(x$ctrl))

  set.seed(5L)
  fit_ec <- fit_layered_expression_network(lg, blocks = "general", layers_mode = "conserved",
                                           nested = FALSE, nruns = 2L)
  expect_null(fit_ec$state$present)

  set.seed(6L)
  cmp <- compare_condition_networks(lg, blocks = "general", nested = FALSE, nruns = 2L)
  expect_length(cmp$shared_genes, 24L)
  expect_equal(rgraphtool::graph_num_vertices(cmp$best_state$graph), 24L)
  set.seed(7L)
  fit_auto <- fit_layered_expression_network(lg, blocks = "general", nested = FALSE,
                                             nruns = 2L)
  expect_identical(fit_auto$model, fit_auto$comparison$best_model)
  expect_length(fit_auto$blocks, 36L)
})
