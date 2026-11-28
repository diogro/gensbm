# Native rgraphtool + ggplot2 network, hierarchy, marginal, and BFS visualizations.

.assert_gensbm_network_obj <- function(network) {
  if (!inherits(network, "gensbm_network") &&
      !inherits(network, "gensbm_layered_network")) {
    stop("network must be a gensbm_network or gensbm_layered_network object",
         call. = FALSE)
  }
  invisible(network)
}

.gene_k_in <- function(network, level = 0L) {
  .assert_gensbm_network_obj(network)
  b_vec <- .resolve_block_vector(network, level = level)
  N <- length(b_vec)
  if (inherits(network, "gensbm_network")) {
    hg <- hub_genes(network, level = level)
    ord <- match(network$genes, hg$gene)
    return(hg$k_in[ord])
  }
  ed <- if (nrow(network$edges) > 0L) {
    network$edges[, intersect(c("from", "to", "weight"), names(network$edges)), drop = FALSE]
  } else {
    data.frame(from = integer(0), to = integer(0), weight = numeric(0))
  }
  hg <- hub_genes(ed, blocks = b_vec)
  ord <- match(paste0("G", seq_len(N)), hg$gene)
  hg$k_in[ord]
}

.network_edges_summary <- function(network) {
  .assert_gensbm_network_obj(network)
  if (inherits(network, "gensbm_layered_network")) {
    ue <- network$union_edges
    if (length(ue$from) == 0L) {
      return(data.frame(from = integer(0), to = integer(0), weight = numeric(0)))
    }
    w <- if (ncol(ue$weight) > 0L) rowMeans(ue$weight) else rep(1, length(ue$from))
    u <- pmin(as.integer(ue$from), as.integer(ue$to))
    v <- pmax(as.integer(ue$from), as.integer(ue$to))
  } else {
    ed <- network$edges
    if (is.null(ed) || nrow(ed) == 0L) {
      return(data.frame(from = integer(0), to = integer(0), weight = numeric(0)))
    }
    u <- pmin(as.integer(ed$from), as.integer(ed$to))
    v <- pmax(as.integer(ed$from), as.integer(ed$to))
    w <- if ("weight" %in% names(ed)) as.numeric(ed$weight) else rep(1, nrow(ed))
  }
  keep <- (u != v) & !is.na(u) & !is.na(v)
  data.frame(from = u[keep], to = v[keep], weight = w[keep], stringsAsFactors = FALSE)
}

.extract_edge_weights_for_plot <- function(network) {
  g <- network$graph
  ed <- rgraphtool::graph_edges(g)
  keep <- ed[, 1L] != ed[, 2L]
  if (!any(keep)) return(NULL)
  props <- rgraphtool::graph_edge_properties(g)
  w <- NULL
  if ("weight" %in% props) {
    w <- as.numeric(rgraphtool::graph_edge_property(g, "weight"))
  } else if ("z_pcor" %in% props) {
    w <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
  } else if (!is.null(network$edges$weight) &&
             nrow(network$edges) == nrow(ed)) {
    w <- .align_edge_weights_to_graph(
      g, network$edges$from, network$edges$to, network$edges$weight
    )
  }
  if (is.null(w) || length(w) != nrow(ed)) return(NULL)
  w[keep]
}

.resolve_vertex_attr <- function(vertex_attr, genes) {
  N <- length(genes)
  if (!is.null(names(vertex_attr)) && all(genes %in% names(vertex_attr))) {
    return(vertex_attr[genes])
  }
  if (length(vertex_attr) != N) {
    stop(sprintf("vertex_attr must have length %d matching network genes (or be named by gene)", N),
         call. = FALSE)
  }
  vertex_attr
}

.as_nested_hierarchy_state <- function(network) {
  st <- network$state
  if (inherits(st, "rgraphtool_nested_block_state") ||
      inherits(st, "rgraphtool_nested_weighted_block_state") ||
      inherits(st, "rgraphtool_nested_layered_block_state") ||
      inherits(st, "rgraphtool_nested_ranked_block_state")) {
    return(st)
  }
  if (inherits(st, "rgraphtool_dynamics_block_state")) {
    bs <- st$bs
    u_prev <- sort(unique(as.integer(bs[[1L]])))
    lv <- list(match(as.integer(bs[[1L]]), u_prev))
    if (length(bs) >= 2L && length(u_prev) > 1L) {
      for (l in seq.int(2L, length(bs))) {
        raw_l <- as.integer(bs[[l]])[u_prev]
        u_cur <- sort(unique(raw_l))
        lv[[length(lv) + 1L]] <- match(raw_l, u_cur)
        u_prev <- u_cur
        if (length(u_cur) <= 1L) break
      }
    }
    if (max(lv[[length(lv)]]) > 1L) {
      lv[[length(lv) + 1L]] <- rep.int(1L, max(lv[[length(lv)]]))
    }
    return(rgraphtool::nested_block_state(network$graph, lv))
  }
  b <- as.integer(network$blocks)
  b <- match(b, sort(unique(b)))
  lv <- if (max(b) > 1L) list(b, rep.int(1L, max(b))) else list(b)
  rgraphtool::nested_block_state(network$graph, lv)
}

.safe_sfdp_layout <- function(graph, groups = NULL, mu = 0.35) {
  n <- rgraphtool::graph_num_vertices(graph)
  if (n == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = 2L, dimnames = list(NULL, c("x", "y"))))
  }
  if (n == 1L) {
    return(matrix(c(0, 0), nrow = 1L, ncol = 2L, dimnames = list(NULL, c("x", "y"))))
  }
  rgraphtool::sfdp_layout(graph, groups = groups, mu = mu)
}

.induced_subgraph_from_network <- function(network, idx) {
  idx <- sort(unique(as.integer(idx)))
  ed <- .network_edges_summary(network)
  in_sub <- (ed$from %in% idx) & (ed$to %in% idx) & (ed$from != ed$to)
  sub_ed <- ed[in_sub, , drop = FALSE]
  n_sub <- length(idx)
  g_sub <- rgraphtool::graph_create(n_sub, directed = FALSE)
  if (nrow(sub_ed) > 0L) {
    rc <- cbind(match(sub_ed$from, idx), match(sub_ed$to, idx))
    rgraphtool::graph_add_edges(g_sub, rc, properties = list(weight = sub_ed$weight))
  }
  b_vec <- .resolve_block_vector(network, level = 0L)[idx]
  list(
    graph = g_sub,
    edges = sub_ed,
    genes = network$genes[idx],
    blocks = b_vec,
    idx = idx
  )
}

.select_gene_indices <- function(network, module = NULL, top_genes = NULL, k_in = NULL) {
  N <- network$n_genes
  idx <- seq_len(N)
  if (!is.null(module)) {
    b_vec <- .resolve_block_vector(network, level = 0L)
    idx <- idx[b_vec[idx] %in% as.integer(module)]
  }
  if (!is.null(top_genes)) {
    if (is.character(top_genes)) {
      keep_genes <- intersect(top_genes, network$genes[idx])
      idx <- match(keep_genes, network$genes)
    } else if (is.numeric(top_genes) && length(top_genes) == 1L && top_genes >= 1) {
      k <- min(length(idx), as.integer(top_genes))
      ord <- order(k_in[idx], decreasing = TRUE)
      idx <- idx[ord[seq_len(k)]]
    } else {
      stop("top_genes must be a positive integer or a character vector of gene names",
           call. = FALSE)
    }
  }
  if (length(idx) == 0L) {
    stop("No genes matched the requested module / top_genes filter", call. = FALSE)
  }
  sort(unique(idx))
}

#' Plot a radial edge-bundled co-expression SBM hierarchy
#'
#' Wraps [rgraphtool::plot_hierarchy()] for fitted `"gensbm_network"` or
#' `"gensbm_layered_network"` objects (across nested SBMs, flat/PP models,
#' `mdl_cov`/`shrink_cov` block hierarchies, and multilayer SBMs). Edges are
#' colored by partial-correlation sign by default, vertices by module or custom
#' gene attribute, and top hub genes can be labeled around the perimeter.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param vertex_attr Optional vector of length `N` (numeric or discrete, or
#'   named by gene) coloring genes via [rgraphtool::map_colors()]. When `NULL`,
#'   genes are colored by module.
#' @param palette Palette name passed to [rgraphtool::map_colors()] when
#'   `vertex_attr` is numeric (default `"Viridis"`).
#' @param pos_col,neg_col Colors for positive and negative partial-correlation
#'   edges when `edge_col = NULL`.
#' @param edge_col Optional explicit edge color vector or scalar overriding
#'   sign-based coloring.
#' @param beta Edge bundling strength in `[0, 1]` (default `0.8`).
#' @param vertex_cex Vertex point size passed to [rgraphtool::plot_hierarchy()].
#' @param show_tree Logical; whether to draw the overlaid SBM dendrogram tree.
#' @param label_top Integer number of top hub genes (by `k_in`) to label around
#'   the perimeter (`0L` suppresses labels).
#' @param label_cex Text size multiplier for perimeter gene labels.
#' @param main Optional plot title.
#' @param output Optional file path exported via [rgraphtool::save_graph_plot()].
#' @param width,height,dpi Output device dimensions passed to
#'   [rgraphtool::save_graph_plot()].
#' @param ... Additional arguments forwarded to [rgraphtool::plot_hierarchy()].
#' @return The hierarchy layout coordinates invisibly.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- diag(1, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' plot_expression_hierarchy(net, label_top = 4L)
plot_expression_hierarchy <- function(network,
                                      vertex_attr = NULL,
                                      palette = "Viridis",
                                      pos_col = grDevices::adjustcolor("#2563EB", 0.35),
                                      neg_col = grDevices::adjustcolor("#DC2626", 0.35),
                                      edge_col = NULL,
                                      beta = 0.8,
                                      vertex_cex = 0.7,
                                      show_tree = TRUE,
                                      label_top = 0L,
                                      label_cex = 0.65,
                                      main = NULL,
                                      output = NULL,
                                      width = 7,
                                      height = 7,
                                      dpi = 150,
                                      ...) {
  .assert_gensbm_network_obj(network)
  label_top <- max(0L, as.integer(label_top))
  nst <- .as_nested_hierarchy_state(network)

  b_vec <- as.integer(nst$levels[[1L]])
  if (is.null(vertex_attr)) {
    pal_b <- grDevices::hcl.colors(max(b_vec, 2L), "Dynamic")
    v_col <- pal_b[b_vec]
  } else {
    va <- .resolve_vertex_attr(vertex_attr, network$genes)
    if (is.numeric(va)) {
      v_col <- as.character(rgraphtool::map_colors(va, palette = palette))
    } else {
      f <- factor(va)
      pal_f <- grDevices::hcl.colors(max(nlevels(f), 2L), "Dynamic")
      v_col <- pal_f[as.integer(f)]
    }
  }

  if (is.null(edge_col)) {
    w_edge <- .extract_edge_weights_for_plot(network)
    if (is.null(w_edge)) {
      e_col <- grDevices::adjustcolor("grey35", 0.3)
    } else {
      e_col <- ifelse(w_edge >= 0, pos_col, neg_col)
    }
  } else {
    e_col <- edge_col
  }

  if (is.null(main)) {
    b0 <- length(unique(network$blocks))
    main <- sprintf("Co-expression Hierarchy (%s, B0 = %d)", network$model, b0)
  }

  k_vec <- if (label_top > 0L) .gene_k_in(network) else NULL

  draw_fn <- function() {
    lay <- rgraphtool::plot_hierarchy(
      nst,
      beta = beta,
      vertex_col = v_col,
      edge_col = e_col,
      vertex_cex = vertex_cex,
      show_tree = show_tree,
      main = main,
      ...
    )
    if (label_top > 0L && network$n_genes > 0L) {
      top_idx <- order(k_vec, decreasing = TRUE)[seq_len(min(label_top, network$n_genes))]
      xy <- lay$vertices[top_idx, , drop = FALSE]
      graphics::text(
        1.07 * xy[, 1L], 1.07 * xy[, 2L],
        labels = network$genes[top_idx],
        cex = label_cex, xpd = NA, col = "#0F172A"
      )
    }
    lay
  }

  if (!is.null(output)) {
    rgraphtool::save_graph_plot(draw_fn(), output = output, width = width,
                                height = height, dpi = dpi)
    return(invisible(NULL))
  }
  invisible(draw_fn())
}

#' Plot the coarse-grained B x B module meso-graph
#'
#' Contracts all genes into their SBM modules and renders module sizes,
#' internal vs. inter-module connectivity, and optional continuous module
#' attributes (e.g., module–trait correlations) using
#' [rgraphtool::sfdp_layout()] and `ggplot2` (or base [rgraphtool::plot_graph()]).
#' Designed to remain readable even when networks contain thousands of genes.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param level Hierarchy level (`0L` = finest) at which to contract modules.
#' @param node_color Optional numeric or discrete vector (length equal to the
#'   number of kept modules, or named e.g. `"ME1"`, `"M1"`, or `"1"`) coloring
#'   module nodes.
#' @param min_size Minimum number of genes required to include a module
#'   (default `1L`).
#' @param palette Palette name for continuous `node_color` (default `"RdBu"`).
#' @param engine Rendering backend: `"ggplot"` (default) or `"base"`.
#' @param show_labels Logical; whether to label modules (`M<block> (n=<size>)`).
#' @param main Optional plot title.
#' @param output Optional file path exported via [rgraphtool::save_graph_plot()].
#' @param width,height,dpi Output device dimensions passed to
#'   [rgraphtool::save_graph_plot()].
#' @param ... Additional arguments forwarded to [rgraphtool::plot_graph()] when
#'   `engine = "base"`.
#' @return A `ggplot2` object when `engine = "ggplot"`, or an invisible summary
#'   list (`graph`, `pos`, `nodes`, `edges`) when `engine = "base"`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- diag(1, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_block_network(net)
#' }
plot_block_network <- function(network,
                               level = 0L,
                               node_color = NULL,
                               min_size = 1L,
                               palette = "RdBu",
                               engine = c("ggplot", "base"),
                               show_labels = TRUE,
                               main = NULL,
                               output = NULL,
                               width = 7,
                               height = 5,
                               dpi = 150,
                               ...) {
  .assert_gensbm_network_obj(network)
  engine <- match.arg(engine)
  min_size <- max(1L, as.integer(min_size))
  if (engine == "ggplot") .require_ggplot2("plot_block_network")

  b_vec <- .resolve_block_vector(network, level = level)
  tab <- table(b_vec)
  kept_blocks <- sort(as.integer(names(tab)[tab >= min_size]))
  B <- length(kept_blocks)
  if (B == 0L) {
    stop("No modules satisfy min_size = ", min_size, call. = FALSE)
  }

  sizes <- as.integer(tab[as.character(kept_blocks)])
  ed <- .network_edges_summary(network)
  edges_in <- integer(B)
  edges_tot <- integer(B)
  edge_df <- data.frame(
    from = integer(0), to = integer(0),
    from_block = integer(0), to_block = integer(0),
    count = integer(0), mean_weight = numeric(0),
    stringsAsFactors = FALSE
  )

  if (nrow(ed) > 0L) {
    m_u <- match(b_vec[ed$from], kept_blocks)
    m_v <- match(b_vec[ed$to], kept_blocks)
    ok <- !is.na(m_u) & !is.na(m_v)
    if (any(ok)) {
      mu <- m_u[ok]
      mv <- m_v[ok]
      w <- ed$weight[ok]
      for (i in seq_along(mu)) {
        edges_tot[mu[i]] <- edges_tot[mu[i]] + 1L
        if (mu[i] == mv[i]) {
          edges_in[mu[i]] <- edges_in[mu[i]] + 1L
        } else {
          edges_tot[mv[i]] <- edges_tot[mv[i]] + 1L
        }
      }
      inter <- mu != mv
      if (any(inter)) {
        p_u <- pmin(mu[inter], mv[inter])
        p_v <- pmax(mu[inter], mv[inter])
        keys <- paste(p_u, p_v, sep = "_")
        sp_w <- split(w[inter], keys)
        uk <- !duplicated(keys)
        k_vec <- keys[uk]
        cnt <- vapply(sp_w[k_vec], length, integer(1))
        mw <- vapply(sp_w[k_vec], mean, numeric(1))
        edge_df <- data.frame(
          from = as.integer(p_u[uk]),
          to = as.integer(p_v[uk]),
          from_block = kept_blocks[p_u[uk]],
          to_block = kept_blocks[p_v[uk]],
          count = unname(cnt),
          mean_weight = unname(mw),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  node_df <- data.frame(
    id = seq_len(B),
    block = kept_blocks,
    label = sprintf("M%d (n=%d)", kept_blocks, sizes),
    size = sizes,
    edges_in = edges_in,
    edges_total = edges_tot,
    assortativity = ifelse(edges_tot > 0L, edges_in / edges_tot, 1),
    stringsAsFactors = FALSE
  )

  g_blk <- rgraphtool::graph_create(B, directed = FALSE)
  if (nrow(edge_df) > 0L) {
    rgraphtool::graph_add_edges(
      g_blk,
      cbind(edge_df$from, edge_df$to),
      properties = list(count = edge_df$count, mean_weight = edge_df$mean_weight)
    )
  }
  pos <- .safe_sfdp_layout(g_blk, mu = 0)

  col_vals <- NULL
  col_label <- "Module"
  if (is.null(node_color)) {
    col_vals <- factor(paste0("M", kept_blocks), levels = paste0("M", kept_blocks))
  } else {
    nms <- names(node_color)
    if (!is.null(nms)) {
      cand_keys <- list(
        paste0("ME", kept_blocks),
        paste0("M", kept_blocks),
        as.character(kept_blocks)
      )
      matched <- NULL
      for (ck in cand_keys) {
        if (all(ck %in% nms)) {
          matched <- node_color[ck]
          break
        }
      }
      if (!is.null(matched)) {
        col_vals <- matched
      } else if (length(node_color) == B) {
        col_vals <- node_color
      } else {
        stop("Named node_color must cover all kept modules (ME*/M*/block id)", call. = FALSE)
      }
    } else if (length(node_color) == B) {
      col_vals <- node_color
    } else {
      stop(sprintf("node_color must have length %d matching kept modules", B), call. = FALSE)
    }
    col_label <- "Attribute"
  }

  if (is.null(main)) {
    main <- sprintf("Module Meso-Graph (%d modules, level %d)", B, as.integer(level))
  }

  if (engine == "base") {
    v_col <- if (is.numeric(col_vals)) {
      as.character(rgraphtool::map_colors(as.numeric(col_vals), palette = palette))
    } else {
      grDevices::hcl.colors(max(B, 2L), "Dynamic")[seq_len(B)]
    }
    v_siz <- as.numeric(rgraphtool::prop_to_size(sizes, mi = 1.6, ma = 3.8))
    e_lwd <- if (nrow(edge_df) > 0L) {
      as.numeric(rgraphtool::prop_to_size(edge_df$count, mi = 0.8, ma = 4.2))
    } else {
      1
    }
    e_col <- if (nrow(edge_df) > 0L) {
      ifelse(edge_df$mean_weight >= 0,
             grDevices::adjustcolor("#2563EB", 0.55),
             grDevices::adjustcolor("#DC2626", 0.55))
    } else {
      "#64748B"
    }
    rgraphtool::plot_graph(
      g_blk, pos = pos,
      vertex_color = v_col, vertex_size = v_siz,
      vertex_label = if (isTRUE(show_labels)) node_df$label else NULL,
      edge_color = e_col, edge_lwd = e_lwd,
      main = main, output = output, width = width, height = height, dpi = dpi,
      ...
    )
    return(invisible(list(graph = g_blk, pos = pos, nodes = node_df, edges = edge_df)))
  }

  dfs <- rgraphtool::graph_to_data_frames(g_blk, pos = pos, vertex_data = node_df)
  vdf <- dfs$vertices
  edf <- dfs$edges
  vdf$fill_val <- col_vals

  x <- y <- xend <- yend <- count <- mean_weight <- fill_val <- size <- label <- NULL
  p <- ggplot2::ggplot()
  if (nrow(edf) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = edf,
      mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend,
                             linewidth = count, colour = mean_weight),
      alpha = 0.72
    ) +
      ggplot2::scale_linewidth_continuous(range = c(0.6, 3.0), name = "Edges") +
      ggplot2::scale_colour_gradient2(
        low = "#DC2626", mid = "#94A3B8", high = "#2563EB", midpoint = 0,
        name = "Mean weight"
      )
  }

  p <- p + ggplot2::geom_point(
    data = vdf,
    mapping = ggplot2::aes(x = x, y = y, fill = fill_val, size = size),
    shape = 21L, colour = "#0F172A", stroke = 0.7
  ) +
    ggplot2::scale_size_continuous(range = c(4, 12), name = "Genes")

  if (is.numeric(col_vals)) {
    lim <- max(abs(range(col_vals, finite = TRUE)))
    if (!is.finite(lim) || lim <= 0) lim <- 1
    p <- p + ggplot2::scale_fill_gradient2(
      low = "#2563EB", mid = "#F8FAFC", high = "#DC2626",
      midpoint = 0, limits = c(-lim, lim), name = col_label
    )
  } else {
    pal_b <- grDevices::hcl.colors(max(B, 2L), "Dynamic")[seq_len(B)]
    p <- p + ggplot2::scale_fill_manual(values = stats::setNames(pal_b, levels(col_vals)),
                                        name = col_label)
  }

  if (isTRUE(show_labels)) {
    p <- p + ggplot2::geom_text(
      data = vdf,
      mapping = ggplot2::aes(x = x, y = y, label = label),
      size = 3.1, vjust = -1.2, check_overlap = TRUE
    )
  }

  p <- p + ggplot2::coord_equal(clip = "off") +
    ggplot2::labs(title = main) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(plot.margin = ggplot2::margin(12, 16, 12, 16))

  if (!is.null(output)) {
    rgraphtool::save_graph_plot(p, output = output, width = width,
                                height = height, dpi = dpi)
  }
  p
}

#' Plot a group-attracted co-expression gene network or module subnetwork
#'
#' Computes a module-attracted layout with [rgraphtool::sfdp_layout()] and
#' renders nodes scaled by intramodular connectivity (`k_in`), colored by
#' module or gene-level attribute, and optionally highlighting top hub genes.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param module Optional integer vector of module IDs to focus on.
#' @param top_genes Optional positive integer selecting the top `k_in` hubs,
#'   or a character vector of gene symbols to plot.
#' @param vertex_attr Optional vector of length `N` (or named by gene) coloring
#'   vertices via [rgraphtool::map_colors()] / `ggplot2`.
#' @param highlight_hubs Integer number of top `k_in` hubs in the plotted
#'   subnetwork to highlight with halos and labels (default `5L`).
#' @param palette Palette name for continuous `vertex_attr` (default `"Viridis"`).
#' @param mu Module-attraction strength passed to [rgraphtool::sfdp_layout()]
#'   (default `0.35`).
#' @param engine Rendering backend: `"ggplot"` (default) or `"base"`.
#' @param show_labels Logical; whether to label vertices (hubs only when
#'   `n > 35`, all vertices when smaller).
#' @param main Optional plot title.
#' @param output Optional file path exported via [rgraphtool::save_graph_plot()].
#' @param width,height,dpi Output device dimensions passed to
#'   [rgraphtool::save_graph_plot()].
#' @param ... Additional arguments forwarded to [rgraphtool::plot_graph()] when
#'   `engine = "base"`.
#' @return A `ggplot2` object when `engine = "ggplot"`, or an invisible list
#'   (`graph`, `pos`, `genes`, `hubs`) when `engine = "base"`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- diag(1, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_gene_network(net)
#' }
plot_gene_network <- function(network,
                              module = NULL,
                              top_genes = NULL,
                              vertex_attr = NULL,
                              highlight_hubs = 5L,
                              palette = "Viridis",
                              mu = 0.35,
                              engine = c("ggplot", "base"),
                              show_labels = TRUE,
                              main = NULL,
                              output = NULL,
                              width = 7,
                              height = 5,
                              dpi = 150,
                              ...) {
  .assert_gensbm_network_obj(network)
  engine <- match.arg(engine)
  highlight_hubs <- max(0L, as.integer(highlight_hubs))
  if (engine == "ggplot") .require_ggplot2("plot_gene_network")

  k_in_all <- .gene_k_in(network)
  idx <- .select_gene_indices(network, module = module, top_genes = top_genes,
                              k_in = k_in_all)
  sub <- .induced_subgraph_from_network(network, idx)
  pos <- .safe_sfdp_layout(sub$graph, groups = sub$blocks, mu = mu)

  n_sub <- length(idx)
  k_sub <- k_in_all[idx]
  is_hub <- logical(n_sub)
  if (highlight_hubs > 0L && n_sub > 0L) {
    hub_ord <- order(k_sub, decreasing = TRUE)[seq_len(min(highlight_hubs, n_sub))]
    is_hub[hub_ord] <- TRUE
  }

  if (is.null(vertex_attr)) {
    v_col_gg <- factor(paste0("M", sub$blocks))
    u_b <- sort(unique(sub$blocks))
    pal_b <- grDevices::hcl.colors(max(length(u_b), 2L), "Dynamic")[seq_along(u_b)]
    v_col_base <- pal_b[match(sub$blocks, u_b)]
    clab <- "Module"
  } else {
    va <- .resolve_vertex_attr(vertex_attr, network$genes)[idx]
    if (is.numeric(va)) {
      v_col_gg <- as.numeric(va)
      v_col_base <- as.character(rgraphtool::map_colors(v_col_gg, palette = palette))
    } else {
      f <- factor(va)
      v_col_gg <- f
      pal_f <- grDevices::hcl.colors(max(nlevels(f), 2L), "Dynamic")[seq_len(nlevels(f))]
      v_col_base <- pal_f[as.integer(f)]
    }
    clab <- "Attribute"
  }

  vlab <- NULL
  if (isTRUE(show_labels)) {
    if (n_sub <= 35L) {
      vlab <- sub$genes
    } else if (any(is_hub)) {
      vlab <- ifelse(is_hub, sub$genes, "")
    }
  }

  if (is.null(main)) {
    main <- sprintf("Co-expression Gene Network (%d genes, %d edges)",
                    n_sub, rgraphtool::graph_num_edges(sub$graph))
  }

  if (engine == "base") {
    # Read weights from the graph (canonical edge order), not sub$edges.
    w_e <- if (rgraphtool::graph_num_edges(sub$graph) > 0L) {
      as.numeric(rgraphtool::graph_edge_property(sub$graph, "weight"))
    } else {
      numeric(0)
    }
    e_col <- if (length(w_e) > 0L) {
      ifelse(w_e >= 0,
             grDevices::adjustcolor("#2563EB", 0.45),
             grDevices::adjustcolor("#DC2626", 0.45))
    } else {
      "#64748B"
    }
    v_siz <- as.numeric(rgraphtool::prop_to_size(k_sub, mi = 0.85, ma = 2.4))
    rgraphtool::plot_graph(
      sub$graph, pos = pos,
      vertex_color = v_col_base,
      vertex_size = v_siz,
      vertex_halo = is_hub,
      vertex_halo_color = grDevices::adjustcolor("#DC2626", 0.42),
      vertex_halo_size = v_siz * 1.6,
      vertex_label = vlab,
      edge_color = e_col,
      main = main, output = output, width = width, height = height, dpi = dpi,
      ...
    )
    return(invisible(list(graph = sub$graph, pos = pos, genes = sub$genes,
                          hubs = sub$genes[is_hub])))
  }

  e_arg <- if (rgraphtool::graph_num_edges(sub$graph) > 0L) {
    as.numeric(rgraphtool::graph_edge_property(sub$graph, "weight"))
  } else {
    "#64748B"
  }
  p <- rgraphtool::ggplot_graph(
    sub$graph, pos = pos,
    vertex_color = v_col_gg,
    vertex_size = k_sub,
    vertex_label = vlab,
    edge_color = e_arg,
    palette = palette,
    color_label = clab,
    size_label = "k_in",
    main = main
  )
  if (any(is_hub)) {
    hub_df <- data.frame(x = pos[is_hub, 1L], y = pos[is_hub, 2L])
    x <- y <- NULL
    p <- p + ggplot2::geom_point(
      data = hub_df,
      mapping = ggplot2::aes(x = x, y = y),
      shape = 21L, fill = NA, colour = "#DC2626", size = 6.2, stroke = 1.1,
      inherit.aes = FALSE
    )
  }
  if (!is.null(output)) {
    rgraphtool::save_graph_plot(p, output = output, width = width,
                                height = height, dpi = dpi)
  }
  p
}

#' Plot posterior module membership uncertainty as pie-chart vertices
#'
#' Wraps [rgraphtool::plot_marginals()] on a `"gensbm_posterior"` object returned
#' by [sample_module_posterior()], drawing each gene as a pie chart of its
#' posterior block probabilities so core vs. bridge genes are immediately visible.
#'
#' @param posterior A `"gensbm_posterior"` object from [sample_module_posterior()].
#' @param genes Optional character vector of gene symbols or integer indices to
#'   plot.
#' @param module Optional integer consensus module ID(s) to subset.
#' @param max_genes Maximum number of genes to display when `genes` and `module`
#'   are both `NULL` (default `60L`); larger networks prioritize bridge genes and
#'   top hub genes.
#' @param radius Pie-chart vertex radius passed to [rgraphtool::plot_marginals()].
#' @param palette Optional module color vector passed to
#'   [rgraphtool::plot_marginals()].
#' @param mu Module-attraction strength passed to [rgraphtool::sfdp_layout()].
#' @param label_bridges Logical; whether to label bridge genes (or all genes
#'   when `<= 30` genes are shown).
#' @param label_cex Text size multiplier for gene labels.
#' @param main Optional plot title.
#' @param output Optional file path exported via [rgraphtool::save_graph_plot()].
#' @param width,height,dpi Output device dimensions passed to
#'   [rgraphtool::save_graph_plot()].
#' @param ... Additional arguments forwarded to [rgraphtool::plot_marginals()].
#' @return The list returned by [rgraphtool::plot_marginals()] invisibly.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' M <- 40L
#' Om <- diag(1, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' post <- sample_module_posterior(net, nsamples = 15L, thin = 2L, burnin = 10L)
#' plot_module_marginals(post)
plot_module_marginals <- function(posterior,
                                  genes = NULL,
                                  module = NULL,
                                  max_genes = 60L,
                                  radius = 0.04,
                                  palette = NULL,
                                  mu = 0.35,
                                  label_bridges = TRUE,
                                  label_cex = 0.65,
                                  main = NULL,
                                  output = NULL,
                                  width = 7,
                                  height = 6,
                                  dpi = 150,
                                  ...) {
  if (!inherits(posterior, "gensbm_posterior")) {
    stop("posterior must be a gensbm_posterior object from sample_module_posterior()",
         call. = FALSE)
  }
  net <- posterior$network
  N <- net$n_genes
  max_genes <- max(2L, as.integer(max_genes))

  if (!is.null(genes)) {
    if (is.character(genes)) {
      idx <- match(genes, net$genes)
      idx <- idx[!is.na(idx)]
    } else {
      idx <- as.integer(genes)
      idx <- idx[!is.na(idx) & idx >= 1L & idx <= N]
    }
  } else if (!is.null(module)) {
    idx <- which(posterior$consensus %in% as.integer(module))
  } else if (N > max_genes) {
    gc <- posterior$gene_certainty
    gc_idx <- match(net$genes, gc$gene)
    roles <- gc$role[gc_idx]
    mprob <- gc$max_prob[gc_idx]
    k_in <- .gene_k_in(net)
    ord <- order(roles != "bridge", mprob, -k_in)
    idx <- ord[seq_len(max_genes)]
  } else {
    idx <- seq_len(N)
  }
  idx <- sort(unique(idx))
  if (length(idx) == 0L) {
    stop("No genes matched the selection criteria for plot_module_marginals()", call. = FALSE)
  }

  sub <- .induced_subgraph_from_network(net, idx)
  probs <- posterior$marginals[idx, , drop = FALSE]
  pos <- .safe_sfdp_layout(sub$graph, groups = posterior$consensus[idx], mu = mu)

  lbl <- NULL
  if (isTRUE(label_bridges)) {
    gc <- posterior$gene_certainty
    gc_idx <- match(sub$genes, gc$gene)
    is_br <- gc$role[gc_idx] == "bridge"
    if (length(idx) <= 30L) {
      lbl <- sub$genes
    } else if (any(is_br)) {
      lbl <- ifelse(is_br, sub$genes, "")
    }
  }

  if (is.null(main)) {
    main <- sprintf("Posterior Module Marginals (%d genes, %d mode%s)",
                    length(idx), posterior$n_modes,
                    if (posterior$n_modes == 1L) "" else "s")
  }

  draw_fn <- function() {
    rgraphtool::plot_marginals(
      sub$graph, probs, positions = pos,
      radius = radius, palette = palette,
      labels = lbl, label_cex = label_cex, main = main, ...
    )
  }

  if (!is.null(output)) {
    rgraphtool::save_graph_plot(draw_fn(), output = output, width = width,
                                height = height, dpi = dpi)
    return(invisible(NULL))
  }
  invisible(draw_fn())
}

#' Launch an interactive HTML5 BFS co-expression neighborhood explorer
#'
#' Wraps [rgraphtool::interactive_bfs()] on a `"gensbm_network"` or
#' `"gensbm_layered_network"` using a module-grouped SFDP layout, letting users
#' hover or click any gene to inspect its multi-hop co-expression neighborhood.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param gene Seed gene symbol (or vertex index). When `NULL`, defaults to the
#'   highest-`k_in` hub gene in `network`.
#' @param max_dist Maximum BFS hop distance highlighted (default `2L`).
#' @param mode Output mode passed to [rgraphtool::interactive_bfs()]: `"html"`
#'   (default, self-contained interactive HTML5 Canvas), `"snapshot"`, or
#'   `"locator"`.
#' @param output Output file path for `"html"` or `"snapshot"` modes.
#' @param width,height Canvas/image dimensions in pixels.
#' @param open Logical; whether to open HTML output in a browser when
#'   interactive (default `FALSE`).
#' @param mu Module-attraction strength passed to [rgraphtool::sfdp_layout()].
#' @param main Optional explorer title.
#' @param ... Additional arguments forwarded to [rgraphtool::interactive_bfs()].
#' @return The `"rgraphtool_interactive_bfs"` object invisibly, augmented with
#'   `source_genes` and `genes`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 20L
#' Om <- diag(1, N)
#' for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
#' rownames(expr) <- paste0("Gene", seq_len(N))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' out_html <- tempfile(fileext = ".html")
#' explore_network(net, gene = "Gene1", mode = "html", output = out_html)
explore_network <- function(network,
                            gene = NULL,
                            max_dist = 2L,
                            mode = c("html", "snapshot", "locator"),
                            output = NULL,
                            width = 760L,
                            height = 560L,
                            open = FALSE,
                            mu = 0.35,
                            main = NULL,
                            ...) {
  .assert_gensbm_network_obj(network)
  mode <- match.arg(mode)
  N <- network$n_genes
  if (N == 0L) stop("network has no genes", call. = FALSE)

  if (is.null(gene)) {
    k_in <- .gene_k_in(network)
    src <- which.max(k_in)
  } else if (is.character(gene)) {
    src <- match(gene, network$genes)
    if (anyNA(src)) {
      stop("Unknown gene(s): ", paste(gene[is.na(src)], collapse = ", "), call. = FALSE)
    }
  } else if (is.numeric(gene)) {
    src <- as.integer(gene)
    if (length(src) < 1L || anyNA(src) || any(src < 1L | src > N)) {
      stop(sprintf("gene indices must lie between 1 and %d", N), call. = FALSE)
    }
  } else {
    stop("gene must be a gene symbol, integer index, or NULL", call. = FALSE)
  }

  pos <- .safe_sfdp_layout(network$graph, groups = network$blocks, mu = mu)
  if (is.null(main)) {
    main <- sprintf("Co-expression Neighborhood Explorer (%s)", network$genes[src[1L]])
  }

  res <- rgraphtool::interactive_bfs(
    network$graph,
    pos = pos,
    source = src,
    max_dist = max_dist,
    directed = FALSE,
    mode = mode,
    output = output,
    width = width,
    height = height,
    open = open,
    main = main,
    ...
  )
  res$genes <- network$genes
  res$source_genes <- network$genes[src]
  invisible(res)
}

#' Plot gene-by-pathway / regulator bipartite module structure
#'
#' Builds a bipartite gene x gene-set incidence graph from a fitted `"gensbm_network"`
#' or `"gensbm_layered_network"` and a named collection of pathways or regulons,
#' and renders it with [rgraphtool::plot_bipartite()].
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param gene_sets Either a named list of character vectors (pathway -> genes)
#'   or a numeric/logical `genes x pathways` incidence matrix with row names.
#' @param type Plot type passed to [rgraphtool::plot_bipartite()]: `"matrix"`
#'   (default), `"meso"`, or `"network"`.
#' @param fit_sbm Logical; if `TRUE`, fits a joint bipartite SBM via
#'   [rgraphtool::minimize_bipartite_blockmodel_dl()]; if `FALSE` (default),
#'   orders genes by their inferred co-expression modules.
#' @param min_overlap Minimum number of network genes required in a pathway to
#'   include it (default `1L`).
#' @param dim_labels Length-2 labels for rows and columns (default
#'   `c("Gene", "Pathway")`).
#' @param main Optional plot title.
#' @param output Optional file path exported via [rgraphtool::save_graph_plot()].
#' @param width,height,dpi Output device dimensions passed to
#'   [rgraphtool::save_graph_plot()].
#' @param ... Additional arguments forwarded to [rgraphtool::plot_bipartite()].
#' @return A list with `state` (the bipartite state) and `incidence` (the
#'   filtered gene x pathway matrix) invisibly.
#' @export
#' @examples
#' set.seed(42)
#' N <- 16L
#' Om <- diag(1, N)
#' for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.35
#' diag(Om) <- rowSums(abs(Om)) + 0.4
#' expr <- t(matrix(rnorm(30 * N), 30, N) %*% chol(solve(Om)))
#' rownames(expr) <- paste0("G", seq_len(N))
#' net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
#' gs <- list(PathwayA = paste0("G", 1:8), PathwayB = paste0("G", 9:16))
#' plot_bipartite_modules(net, gs, type = "matrix")
plot_bipartite_modules <- function(network,
                                   gene_sets,
                                   type = c("matrix", "meso", "network"),
                                   fit_sbm = FALSE,
                                   min_overlap = 1L,
                                   dim_labels = c("Gene", "Pathway"),
                                   main = NULL,
                                   output = NULL,
                                   width = 7,
                                   height = 5,
                                   dpi = 150,
                                   ...) {
  .assert_gensbm_network_obj(network)
  type <- match.arg(type)
  min_overlap <- max(1L, as.integer(min_overlap))
  genes <- network$genes

  if (is.list(gene_sets) && !is.data.frame(gene_sets)) {
    if (is.null(names(gene_sets)) || any(!nzchar(names(gene_sets)))) {
      names(gene_sets) <- paste0("Set", seq_along(gene_sets))
    }
    inc <- matrix(0, nrow = length(genes), ncol = length(gene_sets),
                  dimnames = list(genes, names(gene_sets)))
    for (j in seq_along(gene_sets)) {
      hits <- intersect(as.character(gene_sets[[j]]), genes)
      if (length(hits) > 0L) inc[hits, j] <- 1
    }
  } else if (is.matrix(gene_sets)) {
    if (is.null(rownames(gene_sets))) {
      stop("gene_sets matrix must have gene rownames", call. = FALSE)
    }
    common <- intersect(genes, rownames(gene_sets))
    inc <- matrix(0, nrow = length(genes), ncol = ncol(gene_sets),
                  dimnames = list(genes, colnames(gene_sets)))
    if (length(common) > 0L) {
      inc[common, ] <- ifelse(gene_sets[common, , drop = FALSE] != 0, 1, 0)
    }
  } else {
    stop("gene_sets must be a named list of gene vectors or an incidence matrix",
         call. = FALSE)
  }

  keep_cols <- which(colSums(inc > 0) >= min_overlap)
  if (length(keep_cols) == 0L) {
    stop("No gene sets meet min_overlap = ", min_overlap, call. = FALSE)
  }
  inc <- inc[, keep_cols, drop = FALSE]
  keep_rows <- which(rowSums(inc > 0) > 0L)
  if (length(keep_rows) == 0L) {
    stop("No genes overlap the supplied gene_sets", call. = FALSE)
  }
  inc <- inc[keep_rows, , drop = FALSE]

  b_row_raw <- as.integer(.resolve_block_vector(network, level = 0L))[keep_rows]
  b_g <- match(b_row_raw, sort(unique(b_row_raw)))

  if (isTRUE(fit_sbm)) {
    bp_state <- rgraphtool::minimize_bipartite_blockmodel_dl(inc, dim_labels = dim_labels)
  } else {
    init_b <- c(b_g, max(b_g) + seq_len(ncol(inc)))
    bp_state <- rgraphtool::bipartite_block_state(inc, blocks = init_b, dim_labels = dim_labels)
  }

  draw_fn <- function() {
    rgraphtool::plot_bipartite(bp_state, type = type, main = main, ...)
  }
  if (!is.null(output)) {
    rgraphtool::save_graph_plot(draw_fn(), output = output, width = width,
                                height = height, dpi = dpi)
    return(invisible(list(state = bp_state, incidence = inc)))
  }
  draw_fn()
  invisible(list(state = bp_state, incidence = inc))
}
