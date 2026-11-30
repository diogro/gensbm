.plot_test_fixture <- function(seed = 42L) {
  set.seed(seed)
  N <- 18L
  M <- 48L
  Om <- diag(1, N)
  for (i in 1:8) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  for (i in 10:17) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.35
  expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(expr) <- paste0("Gene", seq_len(N))
  colnames(expr) <- paste0("S", seq_len(M))
  expr
}

.layered_plot_fixture <- function(seed = 11L) {
  set.seed(seed)
  N <- 16L
  M <- 40L
  Om1 <- diag(1, N)
  for (i in 1:7) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.45
  for (i in 9:15) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.45
  diag(Om1) <- rowSums(abs(Om1)) + 0.35

  Om2 <- Om1
  Om2[9, 10] <- Om2[10, 9] <- 0.45
  Om2[10, 11] <- Om2[11, 10] <- 0.45

  e1 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om1)))
  e2 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om2)))
  rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
  list(ctrl = e1, treat = e2)
}

test_that("plot_expression_hierarchy renders across nested, flat, dynamics, and layered states", {
  expr <- .plot_test_fixture()
  net_nested <- fit_expression_network(expr, method = "pcor_shrink", blocks = "general",
                                       nested = TRUE, density = 0.25)
  net_flat <- fit_expression_network(expr, method = "pcor_shrink", blocks = "modular",
                                     density = 0.25)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  lay1 <- plot_expression_hierarchy(net_nested, engine = "base", label_top = 4L)
  expect_true(is.list(lay1))
  expect_equal(nrow(lay1$vertices), nrow(expr))

  lay2 <- plot(net_flat, type = "hierarchy", engine = "base", vertex_attr = seq_len(nrow(expr)))
  expect_equal(nrow(lay2$vertices), nrow(expr))

  # Dynamics state hierarchy (bs)
  set.seed(7)
  Om_d <- diag(1, 16)
  for (i in 1:7) Om_d[i, i + 1L] <- Om_d[i + 1L, i] <- -0.45
  for (i in 9:15) Om_d[i, i + 1L] <- Om_d[i + 1L, i] <- -0.45
  diag(Om_d) <- rowSums(abs(Om_d)) + 0.35
  expr_d <- t(matrix(rnorm(90 * 16), 90, 16) %*% chol(solve(Om_d)))
  rownames(expr_d) <- paste0("D", seq_len(16))
  net_dyn <- fit_expression_network(expr_d, method = "shrink_cov", xl1 = 0.1)
  lay_dyn <- plot_expression_hierarchy(net_dyn, engine = "base")
  expect_equal(nrow(lay_dyn$vertices), 16L)

  # Layered state hierarchy + file export
  cohorts <- .layered_plot_fixture()
  lnet <- fit_layered_expression_network(cohorts, method = "pcor_shrink", density = 0.25)
  tmp_pdf <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp_pdf), add = TRUE)
  plot(lnet, type = "hierarchy", engine = "base", output = tmp_pdf)
  expect_true(file.exists(tmp_pdf))
  expect_gt(file.info(tmp_pdf)$size, 0)
})

test_that("plot_block_network and plot_gene_network work for ggplot and base engines", {
  skip_if_not_installed("ggplot2")
  expr <- .plot_test_fixture()
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)

  p_blk <- plot(net, type = "blocks", engine = "ggplot")
  expect_s3_class(p_blk, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_blk))

  # Custom named numeric node_color (e.g. ME1..MEB)
  B <- length(unique(net$blocks))
  nc <- stats::setNames(seq(-0.6, 0.6, length.out = B), paste0("ME", sort(unique(net$blocks))))
  p_blk_col <- plot_block_network(net, node_color = nc, engine = "ggplot")
  expect_s3_class(p_blk_col, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_blk_col))

  p_gene <- plot(net, type = "network", top_genes = 12L, highlight_hubs = 3L,
                 vertex_attr = stats::setNames(seq_len(nrow(expr)), rownames(expr)),
                 engine = "ggplot")
  expect_s3_class(p_gene, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_gene))

  # Module filter
  m1 <- net$blocks[1L]
  p_mod <- plot_gene_network(net, module = m1, engine = "ggplot")
  expect_s3_class(p_mod, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_mod))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  res_blk <- plot_block_network(net, engine = "base")
  expect_equal(nrow(res_blk$nodes), B)

  res_gene <- plot_gene_network(net, engine = "base")
  expect_equal(length(res_gene$genes), nrow(expr))
})

test_that("plot_module_marginals, explore_network, and plot_bipartite_modules work cleanly", {
  expr <- .plot_test_fixture()
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
  post <- sample_module_posterior(net, nsamples = 12L, thin = 2L, burnin = 5L)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  marg_res <- plot(post, max_genes = 14L, engine = "base")
  expect_true(is.matrix(marg_res$probabilities))
  expect_lte(nrow(marg_res$probabilities), 14L)

  marg_sub <- plot_module_marginals(post, genes = rownames(expr)[1:8], engine = "base")
  expect_equal(nrow(marg_sub$probabilities), 8L)

  # Interactive BFS HTML5 explorer + static snapshot
  out_html <- tempfile(fileext = ".html")
  on.exit(unlink(out_html), add = TRUE)
  ex_html <- explore_network(net, gene = "Gene1", max_dist = 2L, mode = "html",
                             output = out_html)
  expect_s3_class(ex_html, "rgraphtool_interactive_bfs")
  expect_true(file.exists(out_html))
  html_txt <- paste(readLines(out_html, warn = FALSE), collapse = "\n")
  expect_true(grepl("<canvas", html_txt, fixed = TRUE))

  ex_snap <- explore_network(net, mode = "snapshot", max_dist = 2L)
  expect_s3_class(ex_snap, "rgraphtool_interactive_bfs")

  # Bipartite gene x pathway integration
  gs <- list(
    PathA = rownames(expr)[1:9],
    PathB = rownames(expr)[10:18]
  )
  bp1 <- plot_bipartite_modules(net, gs, type = "matrix", fit_sbm = FALSE, engine = "base")
  expect_s3_class(bp1$state, "rgraphtool_bipartite_block_state")
  bp2 <- plot_bipartite_modules(net, gs, type = "meso", fit_sbm = TRUE, engine = "base")
  expect_s3_class(bp2$state, "rgraphtool_bipartite_block_state")
})

test_that("ggplot2 diagnostic and rewiring plots build without errors", {
  skip_if_not_installed("ggplot2")
  expr <- .plot_test_fixture()
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)

  traits <- data.frame(
    pheno = net$eigengenes$eigengenes[, 1L] + rnorm(ncol(expr), sd = 0.25),
    batch = factor(rep(c("A", "B"), length.out = ncol(expr)))
  )
  assoc <- correlate_eigengenes(net, traits)
  p_tr <- plot(assoc)
  expect_s3_class(p_tr, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_tr))

  cmp <- compare_expression_models(net)
  p_cmp1 <- plot(cmp, metric = "posterior_weight")
  p_cmp2 <- plot_model_comparison(cmp, metric = "log_bf_vs_null")
  expect_s3_class(p_cmp1, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_cmp1))
  expect_no_error(ggplot2::ggplot_build(p_cmp2))

  cv_res <- cv_expression_network(expr[, 1:36], k = 3L, method = "pcor_shrink",
                                  density = c(0.12, 0.25))
  p_cv1 <- plot(cv_res, show_stability = TRUE)
  p_cv2 <- plot_cv(cv_res, show_stability = FALSE)
  expect_no_error(ggplot2::ggplot_build(p_cv1))
  expect_no_error(ggplot2::ggplot_build(p_cv2))

  cohorts <- .layered_plot_fixture()
  lnet <- fit_layered_expression_network(cohorts, method = "pcor_shrink", density = 0.25)
  ccmp <- compare_condition_networks(lnet, blocks = "general")
  p_ccmp <- plot(ccmp)
  expect_no_error(ggplot2::ggplot_build(p_ccmp))

  p_mod <- plot(lnet, type = "rewiring")
  p_hub <- plot_rewiring(lnet, type = "hubs")
  p_edg <- plot_rewiring(lnet, type = "edges")
  p_edg_sep <- plot_rewiring(lnet, type = "edges",
                             edge_status = c("gained", "lost"),
                             separate = TRUE, ncol = 2L)
  expect_no_error(ggplot2::ggplot_build(p_mod))
  expect_no_error(ggplot2::ggplot_build(p_hub))
  expect_no_error(ggplot2::ggplot_build(p_edg))
  expect_no_error(ggplot2::ggplot_build(p_edg_sep))

  expect_error(
    plot_rewiring(lnet, type = "hierarchy", edge_status = "bogus"),
    "Unknown edge_status"
  )

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  lay_rw <- plot_rewiring(lnet, type = "hierarchy", engine = "base", label_top = 4L)
  expect_equal(nrow(lay_rw$vertices), 16L)

  lay_sub <- plot_rewiring(lnet, type = "hierarchy", engine = "base",
                           edge_status = c("gained", "lost"),
                           separate = FALSE, label_top = 4L)
  expect_equal(lay_sub$vertices, lay_rw$vertices)

  lays_sep <- plot_rewiring(lnet, type = "hierarchy", engine = "base",
                            edge_status = c("gained", "sign_flipped"),
                            separate = TRUE, ncol = 2L, label_top = 4L)
  expect_type(lays_sep, "list")
  expect_named(lays_sep, c("gained", "sign_flipped"))
  expect_equal(lays_sep$gained$vertices, lay_rw$vertices)
  expect_equal(lays_sep$sign_flipped$vertices, lay_rw$vertices)

  lays_all_sep <- plot_rewiring(lnet, type = "hierarchy", engine = "base", separate = TRUE, label_top = 4L)
  expect_type(lays_all_sep, "list")
  expect_true(length(lays_all_sep) >= 1L)

  out_png <- tempfile(fileext = ".png")
  on.exit(unlink(out_png), add = TRUE)
  plot_rewiring(lnet, type = "hierarchy", engine = "base", separate = TRUE,
                label_top = 4L, output = out_png, width = 8, height = 4)
  expect_true(file.exists(out_png) && file.info(out_png)$size > 0)
})

test_that("base-engine plot_gene_network colours edges in canonical graph order", {
  expr <- .plot_test_fixture()
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.3)
  # pcor_shrink stores edges by |pcor|, not in rgraphtool's canonical order
  captured <- NULL
  local_mocked_bindings(
    plot_graph = function(g, ..., edge_color) {
      captured <<- list(graph = g, edge_color = edge_color)
      invisible(NULL)
    },
    .package = "rgraphtool"
  )
  plot_gene_network(net, engine = "base")
  w_graph <- rgraphtool::graph_edge_property(captured$graph, "weight")
  expect_length(captured$edge_color, length(w_graph))
  # viridis by weight, so a misaligned colour vector would not match
  expect_identical(captured$edge_color, gensbm:::.edge_scale_colours(w_graph, gensbm:::.edge_colour_scale(w_graph, net$weight_model), alpha = 0.6))
  expect_false(isTRUE(all.equal(captured$edge_color, rev(captured$edge_color))))
})

test_that("plot_rewiring hierarchy overlay colours each edge by its own status", {
  lst <- .layered_plot_fixture()
  lnet <- fit_layered_expression_network(lst, density = 0.25)
  de <- differential_edges(lnet)
  de <- de[de$from != de$to, , drop = FALSE]
  skip_if(length(unique(de$status)) < 2L, "fixture produced a single edge status")

  captured <- list()
  local_mocked_bindings(
    plot_expression_hierarchy = function(network, edge_col = NULL, ...) {
      captured[[length(captured) + 1L]] <<- list(graph = network$graph, edge_col = edge_col)
      graphics::plot.new()
      invisible(NULL)
    }
  )
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot_rewiring(lnet, type = "hierarchy", engine = "base", separate = FALSE)

  cap <- captured[[1L]]
  ed <- rgraphtool::graph_edges(cap$graph)
  key_g <- paste(pmin(ed[, 1L], ed[, 2L]), pmax(ed[, 1L], ed[, 2L]))
  key_d <- paste(pmin(de$from, de$to), pmax(de$from, de$to))
  status_g <- de$status[match(key_g, key_d)]
  # Each status maps to exactly one colour, and each colour to one status.
  tab <- unique(data.frame(status = status_g, col = cap$edge_col))
  expect_equal(anyDuplicated(tab$status), 0L)
  expect_equal(anyDuplicated(tab$col), 0L)
})

test_that("edge colour scales follow the weight model", {
  w <- c(-0.4, -0.1, 0.1, 0.4)
  cols <- function(wm) .edge_scale_colours(w, .edge_colour_scale(w, wm), alpha = 1)
  # magnitude: sign ignored
  expect_identical(cols("magnitude")[1:2], rev(cols("magnitude")[3:4]))
  # topology: one colour
  expect_length(unique(cols("topology")), 1L)
  # sign: two hues, red for negative, blue for positive, darker with |w|
  rgb_s <- grDevices::col2rgb(cols("sign"))
  expect_true(all(rgb_s["red", 1:2] > rgb_s["blue", 1:2]))
  expect_true(all(rgb_s["blue", 3:4] > rgb_s["red", 3:4]))
  expect_lt(sum(rgb_s[, 4]), sum(rgb_s[, 3]))
  expect_lt(sum(rgb_s[, 1]), sum(rgb_s[, 2]))
  # signed: diverging, distinct for each weight; non-negative weights fall back to viridis
  expect_length(unique(cols("signed")), 4L)
  expect_identical(.edge_colour_scale(abs(w), "signed")$scheme, "nonneg")
  expect_identical(.edge_colour_scale(w, NULL)$scheme, "signed")
})

test_that("edge widths scale with |weight| except under topology", {
  w <- c(-0.4, -0.1, 0.1, 0.25)
  lw <- .edge_widths(w, "signed", range = c(0.5, 2))
  expect_equal(range(lw), c(0.5, 2))
  expect_equal(lw[2], lw[3])
  expect_equal(order(abs(w)), order(lw))
  expect_true(all(.edge_widths(w, "topology", c(0.5, 2)) == 1.25))
  expect_true(all(.edge_widths(rep(0.3, 3), "magnitude", c(0.5, 2)) == 1.25))
})

test_that("plot_expression_hierarchy draws module arcs at a chosen level", {
  set.seed(42)
  N <- 20L
  Om <- matrix(0, N, N)
  for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
  for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
  diag(Om) <- rowSums(abs(Om)) + 0.4
  expr <- t(matrix(rnorm(60 * N), 60, N) %*% chol(solve(Om)))
  net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  lay <- plot_expression_hierarchy(net, engine = "base", arc_level = 0, label_top = 3)
  expect_equal(sort(lay$arcs$size), sort(as.integer(table(net$blocks))))
  expect_setequal(lay$arcs$label, paste0("M", unique(net$blocks)))
  expect_true(all(lay$arcs$end > lay$arcs$start))
  expect_null(plot_expression_hierarchy(net, engine = "base")$arcs)
  expect_error(plot_expression_hierarchy(net, arc_level = 50), "arc_level")
})

test_that("every statistical figure has a base and a ggplot version, with positive blue", {
  # one shared diverging scale: negative red, positive blue
  cols <- .diverging_cols(3L)
  rgbm <- grDevices::col2rgb(cols)
  expect_gt(rgbm["red", 1L], rgbm["blue", 1L])
  expect_gt(rgbm["blue", 3L], rgbm["red", 3L])
  expect_equal(.value_cols(c(-1, 1, NA), cols, c(-1, 1)), c(cols[1L], cols[3L], "#E2E8F0"))
  expect_equal(.plot_engine("base", "f"), "base")
  if (requireNamespace("ggplot2", quietly = TRUE)) expect_equal(.plot_engine("auto", "f"), "ggplot")

  data(example_expression)
  ex <- example_expression
  set.seed(1)
  net <- fit_expression_network(ex$expr, col_data = ex$col_data, design = ~ batch,
                                method = "pcor_shrink", density = 0.03, nruns = 1L)
  des <- ~ condition + batch
  dde <- direct_vs_propagated_de(ex$expr, net, design = des, col_data = ex$col_data,
                                 contrast = "conditiontreated")
  cb <- fit_cilp(ex$expr, net, formula = des, col_data = ex$col_data,
                 contrast = "conditiontreated", strata = "condition", scope = "blocks")
  ba <- block_assortativity(net)
  set.seed(2)
  lg <- build_layered_expression_graph(ex$expr, condition = "condition", col_data = ex$col_data,
                                       design = ~ batch, density = 0.04)
  lnet <- fit_layered_expression_network(lg, nruns = 1L)
  figs <- list(
    list(correlate_eigengenes(net, traits = ex$col_data[, c("growth_rate", "stress_index")]), list()),
    list(compare_expression_models(net, models = c("sbm_flat", "null"), nruns = 1L), list()),
    list(ba, list(type = "profile")), list(ba, list(type = "mixing", mixing_metric = "log2_affinity")),
    list(ba, list(type = "scatter")),
    list(enrich_modules(net, ex$gene_sets), list()),
    list(dde, list(type = "direct_vs_marginal")), list(dde, list(type = "volcano")),
    list(dde, list(type = "blocks")),
    list(block_differential_expression(ex$expr, net, design = des, col_data = ex$col_data,
                                       contrast = "conditiontreated", n_rot = 49L),
         list(type = "blocks")),
    list(cb, list(type = "blocks")), list(cb, list(type = "trajectory")),
    list(fit_cilp(ex$expr, net, formula = des, col_data = ex$col_data,
                  contrast = "conditiontreated", strata = "condition", scope = "block_pairs"),
         list(type = "matrix")),
    list(fit_cilp(ex$expr, net, formula = des, col_data = ex$col_data,
                  contrast = "conditiontreated", strata = "condition", scope = "edges"),
         list(type = "edges")),
    list(lnet, list(.fn = "plot_rewiring", type = "hubs", n_perm = 10L, seed = 1L)),
    list(lnet, list(.fn = "plot_rewiring", type = "modules")),
    list(lnet, list(.fn = "plot_rewiring", type = "edges", n_perm = 10L, seed = 1L, separate = TRUE)),
    list(net, list(type = "blocks")), list(net, list(type = "network"))
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  has_gg <- requireNamespace("ggplot2", quietly = TRUE)
  for (f in figs) {
    args <- f[[2L]]
    fn <- if (is.null(args$.fn)) "plot" else args$.fn
    args$.fn <- NULL
    before <- graphics::par(c("mar", "mfrow", "oma"))
    expect_no_error(base <- do.call(fn, c(list(f[[1L]]), args, list(engine = "base"))))
    expect_false(inherits(base, "ggplot"))
    # the base engine leaves the graphics settings as it found them
    expect_identical(graphics::par(c("mar", "mfrow", "oma")), before)
    if (has_gg) {
      expect_s3_class(do.call(fn, c(list(f[[1L]]), args, list(engine = "ggplot"))), "ggplot")
      expect_s3_class(do.call(fn, c(list(f[[1L]]), args)), "ggplot")
    }
  }
})

test_that("hierarchy, marginal and bipartite figures have ggplot versions", {
  skip_if_not_installed("ggplot2")
  expr <- .plot_test_fixture()
  net <- fit_expression_network(expr, method = "pcor_shrink", blocks = "general",
                                nested = TRUE, density = 0.25)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  base <- plot_expression_hierarchy(net, engine = "base", arc_level = 0, label_top = 3)
  p <- plot_expression_hierarchy(net, arc_level = 0, label_top = 3)
  expect_s3_class(p, "ggplot")
  # same layout, and one text layer with the three hub labels
  expect_equal(attr(p, "graph_layout")$vertices, base$vertices)
  labs <- unlist(lapply(seq_along(p@layers), function(i) ggplot2::layer_data(p, i)$label))
  hubs <- net$genes[order(gensbm:::.gene_k_in(net), decreasing = TRUE)[1:3]]
  expect_true(all(hubs %in% labs))
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  expect_s3_class(plot(net, type = "hierarchy", output = tmp), "ggplot")
  expect_gt(file.info(tmp)$size, 0)

  lyr <- .layered_plot_fixture()
  lnet <- fit_layered_expression_network(lyr, density = 0.3, nruns = 1L)
  pr <- plot_rewiring(lnet, type = "hierarchy", n_perm = 20L, seed = 1L)
  expect_s3_class(pr, "ggplot")
  expect_no_error(ggplot2::ggplot_build(pr))
  de <- differential_edges(lnet, n_perm = 20L, seed = 1L)
  de <- de[de$from != de$to, ]
  ps <- plot_rewiring(lnet, type = "hierarchy", separate = TRUE, n_perm = 20L, seed = 1L)
  expect_s3_class(ps, "ggplot")
  # one panel per status, each holding the edges of that status only
  d <- ggplot2::layer_data(ps, 1L)
  per_panel <- as.integer(table(unique(d[, c("group", "PANEL")])$PANEL))
  expect_equal(sort(per_panel), sort(as.integer(table(de$status))))

  set.seed(3)
  post <- sample_module_posterior(net, nsamples = 12L, thin = 2L, burnin = 6L, chains = 2L)
  expect_s3_class(plot(post, max_genes = 14L), "ggplot")
  gs <- list(a = rownames(expr)[1:6], b = rownames(expr)[10:16])
  for (type in c("matrix", "meso", "network")) {
    expect_s3_class(plot_bipartite_modules(net, gs, type = type), "ggplot")
  }
})
