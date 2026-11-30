.mixed_role_graph <- function() {
  # 5 blocks:
  #   1 (1..12): dense assortative clique-like community
  #   2 (13..24): dense assortative clique-like community (1 bridge to 1)
  #   3 (25..36) & 4 (37..48): purely disassortative bipartite pair (0 internal edges)
  #   5 (49..52): isolated 4-node block (0 edges)
  N <- 52L
  b <- c(rep(1L, 12L), rep(2L, 12L), rep(3L, 12L), rep(4L, 12L), rep(5L, 4L))
  g <- rgraphtool::graph_create(N, directed = FALSE)

  edges <- list()
  for (i in 1:11) {
    for (j in (i + 1L):min(12L, i + 4L)) {
      edges[[length(edges) + 1L]] <- c(i, j)
    }
  }
  for (i in 13:23) {
    for (j in (i + 1L):min(24L, i + 4L)) {
      edges[[length(edges) + 1L]] <- c(i, j)
    }
  }
  edges[[length(edges) + 1L]] <- c(12L, 13L)

  # Bipartite cross edges between block 3 and block 4
  for (u in 25:36) {
    for (off in 0:3) {
      v <- 37L + ((u - 25L + off) %% 12L)
      edges[[length(edges) + 1L]] <- c(u, v)
    }
  }
  edges[[length(edges) + 1L]] <- c(24L, 25L)

  el <- do.call(rbind, edges)
  w <- seq(0.4, 1.2, length.out = nrow(el))
  rgraphtool::graph_add_edges(g, el, properties = list(weight = w))
  list(graph = g, blocks = b, edges = el, weights = w)
}

test_that("block_assortativity satisfies exact global identities and matches rgraphtool", {
  # 1. Undirected unweighted & weighted
  fx <- .mixed_role_graph()
  ba_u <- block_assortativity(fx$graph, blocks = fx$blocks)
  r_rgt <- rgraphtool::assortativity(fx$graph, fx$blocks, categorical = TRUE)
  q_rgt <- rgraphtool::modularity(fx$graph, fx$blocks)

  expect_s3_class(ba_u, "gensbm_block_assortativity")
  expect_equal(ba_u$global$assortativity, r_rgt, tolerance = 1e-12)
  expect_equal(ba_u$global$modularity, q_rgt, tolerance = 1e-12)
  expect_equal(sum(ba_u$modules$modularity_contrib), q_rgt, tolerance = 1e-12)

  # Exact weighted-average identity: sum(a_r * (1 - a_r) * r_r) / sum(a_r * (1 - a_r)) == global r
  m <- ba_u$modules
  ok <- !is.na(m$assortativity)
  wt_id <- m$stub_share[ok] * (1 - m$stub_share[ok])
  expect_equal(sum(wt_id * m$assortativity[ok]) / sum(wt_id),
               ba_u$global$assortativity, tolerance = 1e-12)
  expect_equal(sum(m$stub_share * ifelse(is.na(m$stub_fraction), 0, m$stub_fraction)),
               ba_u$global$fraction_in, tolerance = 1e-12)

  # Undirected weighted
  ba_w <- block_assortativity(fx$graph, blocks = fx$blocks, weighted = TRUE)
  r_rgt_w <- rgraphtool::assortativity(fx$graph, fx$blocks, categorical = TRUE, weights = "weight")
  q_rgt_w <- rgraphtool::modularity(fx$graph, fx$blocks, weights = "weight")
  expect_equal(ba_w$global$assortativity, r_rgt_w, tolerance = 1e-12)
  expect_equal(ba_w$global$modularity, q_rgt_w, tolerance = 1e-12)

  # 2. Directed unweighted & weighted
  gd <- rgraphtool::graph_create(8L, directed = TRUE)
  el_d <- rbind(
    c(1L, 2L), c(2L, 3L), c(3L, 1L), c(1L, 4L),
    c(5L, 6L), c(6L, 7L), c(7L, 8L), c(8L, 5L),
    c(4L, 5L), c(7L, 2L)
  )
  wd <- seq(0.5, 2.3, length.out = nrow(el_d))
  rgraphtool::graph_add_edges(gd, el_d, properties = list(weight = wd))
  bd <- c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L)

  ba_du <- block_assortativity(gd, blocks = bd)
  expect_equal(ba_du$global$assortativity,
               rgraphtool::assortativity(gd, bd, categorical = TRUE),
               tolerance = 1e-12)
  expect_equal(ba_du$global$modularity, rgraphtool::modularity(gd, bd), tolerance = 1e-12)

  ba_dw <- block_assortativity(gd, blocks = bd, weighted = TRUE)
  expect_equal(ba_dw$global$assortativity,
               rgraphtool::assortativity(gd, bd, categorical = TRUE, weights = "weight"),
               tolerance = 1e-12)
  expect_equal(ba_dw$global$modularity,
               rgraphtool::modularity(gd, bd, weights = "weight"),
               tolerance = 1e-12)

  # 3. Exact configuration-model expectation & variance (K = 3 internal stubs out of M = 6)
  g_ana <- rgraphtool::graph_create(4L, directed = FALSE)
  rgraphtool::graph_add_edges(g_ana, rbind(c(1L, 2L), c(1L, 3L), c(3L, 4L)))
  ba_ana <- block_assortativity(g_ana, blocks = c(1L, 1L, 2L, 2L))
  # Block 1 has k_r = 3 stubs out of M = 6 total stubs: E[E_in] = 3*2/(2*5) = 0.6;
  # Var[E_in] = (3*2*3*2)/(2*25*3) = 36/150 = 0.24
  expect_equal(ba_ana$modules$expected_edges_in[1L], 0.6, tolerance = 1e-12)
  expect_equal(ba_ana$modules$z_score[1L], (1 - 0.6) / sqrt(0.24), tolerance = 1e-12)
})

test_that("block_assortativity distinguishes assortative, disassortative, and isolated blocks", {
  fx <- .mixed_role_graph()
  ba <- block_assortativity(fx$graph, blocks = fx$blocks)
  m <- ba$modules

  expect_equal(nrow(m), 5L)
  expect_true(all(m$role[1:2] == "assortative"))
  expect_true(all(m$assortativity[1:2] > 0.7))
  expect_true(all(m$z_score[1:2] > 3))

  expect_true(all(m$role[3:4] == "disassortative"))
  expect_true(all(m$edges_in[3:4] == 0L))
  expect_true(all(m$assortativity[3:4] < 0))
  expect_true(all(m$z_score[3:4] < -2))
  expect_equal(m$log2_affinity[3:4], c(-Inf, -Inf))

  expect_equal(m$role[5L], "isolated")
  expect_true(is.na(m$assortativity[5L]))
  expect_true(is.na(m$stub_fraction[5L]))
})

test_that("block_assortativity works across gensbm, rgraphtool states, matrices, and edge cases", {
  data(example_expression)
  set.seed(1L)
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )
  ba_net <- block_assortativity(net)
  expect_equal(sum(ba_net$modules$size), net$n_genes)
  expect_equal(ba_net$global$n_edges, nrow(net$edges))
  expect_gt(ba_net$global$assortativity, 0.5)

  # Weighted + min_module_size + custom factor/character blocks override
  ba_w <- block_assortativity(net, weighted = TRUE, min_module_size = 5L)
  expect_true(ba_w$global$weighted)
  expect_true(all(ba_w$modules$size >= 5L))

  fac_blk <- factor(paste0("G_", net$blocks))
  ba_fac <- block_assortativity(net, blocks = fac_blk)
  expect_equal(ba_fac$global$assortativity, ba_net$global$assortativity, tolerance = 1e-12)

  # Nested rgraphtool state across levels
  st_nest <- rgraphtool::minimize_nested_blockmodel_dl(net$graph)
  ba_l0 <- block_assortativity(st_nest, level = 0L)
  ba_l1 <- block_assortativity(st_nest, level = 1L)
  expect_gte(ba_l0$global$n_blocks, ba_l1$global$n_blocks)

  # Layered gensbm network (aggregated and per-layer)
  lnet <- fit_layered_expression_network(
    example_expression$expr,
    condition = "condition",
    col_data = example_expression$col_data,
    design = ~ batch,
    method = "pcor_shrink",
    density = 0.025
  )
  ba_l_all <- block_assortativity(lnet)
  ba_l_ctrl <- block_assortativity(lnet, layer = "control")
  ba_l_idx <- block_assortativity(lnet, layer = 2L, weighted = TRUE)
  expect_equal(ba_l_ctrl$layer, "control")
  expect_equal(ba_l_idx$layer, lnet$layer_names[2L])
  expect_gt(ba_l_all$global$n_edges, ba_l_ctrl$global$n_edges)

  # Adjacency matrix input (symmetric weighted)
  adj <- matrix(0, 6L, 6L)
  adj[1:3, 1:3] <- 0.8
  adj[4:6, 4:6] <- 0.6
  diag(adj) <- 0
  ba_mat <- block_assortativity(adj, blocks = c("A", "A", "A", "B", "B", "B"), weighted = TRUE)
  expect_equal(ba_mat$modules$module, c("A", "B"))
  expect_equal(ba_mat$global$assortativity, 1, tolerance = 1e-12)

  # Edge cases: empty graph & single-block partition
  g_empty <- rgraphtool::graph_create(6L, directed = FALSE)
  ba_empty <- block_assortativity(g_empty, blocks = rep(1:2, each = 3L))
  expect_equal(ba_empty$global$n_edges, 0L)
  expect_true(all(ba_empty$modules$role == "isolated"))

  fx <- .mixed_role_graph()
  ba_one <- block_assortativity(fx$graph, blocks = rep(1L, 52L))
  expect_equal(ba_one$global$n_blocks, 1L)
  expect_true(is.na(ba_one$global$assortativity))

  # Errors
  expect_error(block_assortativity(fx$graph), "blocks must be supplied")
  expect_error(block_assortativity(fx$graph, blocks = 1:5), "must have length")
  expect_error(block_assortativity(lnet, layer = "nonexistent"), "layer must be one of")
})

test_that("print and plot_block_assortativity render all views without warnings or errors", {
  skip_if_not_installed("ggplot2")
  fx <- .mixed_role_graph()
  ba <- block_assortativity(fx$graph, blocks = fx$blocks)

  txt <- paste(capture.output(print(ba)), collapse = "\n")
  expect_match(txt, "gensbm_block_assortativity")
  expect_match(txt, "Global Newman r")

  for (met in c("assortativity", "stub_fraction", "edge_fraction",
                "log2_affinity", "modularity_contrib", "z_score")) {
    p <- plot_block_assortativity(ba, type = "profile", metric = met)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }

  for (mmet in c("prop", "log2_affinity", "count")) {
    pm <- plot_block_assortativity(ba, type = "mixing", mixing_metric = mmet)
    expect_s3_class(pm, "ggplot")
    expect_no_error(ggplot2::ggplot_build(pm))
  }

  ps <- plot_block_assortativity(ba, type = "scatter")
  expect_s3_class(ps, "ggplot")
  expect_no_error(ggplot2::ggplot_build(ps))

  # Direct S3 dispatch on gensbm_block_assortativity & gensbm_network
  p_s3 <- plot(ba)
  expect_s3_class(p_s3, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_s3))

  data(example_expression)
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )
  p_net <- plot(net, type = "assortativity")
  expect_s3_class(p_net, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_net))
})
