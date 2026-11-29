# Statistical & differential co-expression ggplot2 panels and S3 plot methods.

.require_ggplot2 <- function(fn_name) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(sprintf("Package 'ggplot2' is required for %s(); please install it.", fn_name),
         call. = FALSE)
  }
  invisible(TRUE)
}

.sig_stars <- function(p, levels = c(0.001, 0.01, 0.05)) {
  vapply(p, function(val) {
    if (is.na(val)) return("")
    if (val <= levels[1L]) return("***")
    if (val <= levels[2L]) return("**")
    if (val <= levels[3L]) return("*")
    ""
  }, character(1))
}

#' Plot a module-eigengene vs. trait correlation heatmap
#'
#' Visualizes signed correlations returned by [correlate_eigengenes()] with
#' Benjamini-Hochberg FDR significance stars.
#'
#' @param assoc A `"gensbm_eigengene_traits"` object returned by
#'   [correlate_eigengenes()].
#' @param sig_levels Length-3 numeric vector of `padj` cutoffs corresponding to
#'   `"***"`, `"**"`, and `"*"` (default `c(0.001, 0.01, 0.05)`).
#' @param show_values Logical; whether to print correlation values and stars
#'   inside each cell (default `TRUE`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
#' @export
#' @examples
#' set.seed(1)
#' me <- matrix(rnorm(24 * 3), nrow = 24, ncol = 3,
#'              dimnames = list(NULL, c("ME1", "ME2", "ME3")))
#' traits <- data.frame(score = me[, 1] + rnorm(24, sd = 0.2),
#'                      weight = -me[, 2] + rnorm(24, sd = 0.3))
#' assoc <- correlate_eigengenes(me, traits)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_module_traits(assoc)
#' }
plot_module_traits <- function(assoc,
                               sig_levels = c(0.001, 0.01, 0.05),
                               show_values = TRUE,
                               title = "Module-Trait Associations") {
  if (!inherits(assoc, "gensbm_eigengene_traits")) {
    stop("assoc must be a gensbm_eigengene_traits object from correlate_eigengenes()",
         call. = FALSE)
  }
  .require_ggplot2("plot_module_traits")

  df <- assoc$table
  mod_levels <- rev(rownames(assoc$cor))
  tr_levels <- colnames(assoc$cor)
  df$module <- factor(df$module, levels = mod_levels)
  df$trait <- factor(df$trait, levels = tr_levels)
  stars <- .sig_stars(df$padj, levels = sig_levels)
  df$label <- ifelse(is.na(df$cor), "", sprintf("%.2f%s", df$cor, stars))

  trait <- module <- cor <- label <- NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = trait, y = module, fill = cor)) +
    ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.6) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB", mid = "#F8FAFC", high = "#DC2626",
      midpoint = 0, limits = c(-1, 1), na.value = "#E2E8F0",
      name = paste0(tools::toTitleCase(assoc$method), "\ncor")
    ) +
    ggplot2::labs(
      title = title,
      subtitle = "BH FDR: * <= 0.05, ** <= 0.01, *** <= 0.001",
      x = NULL, y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )

  if (isTRUE(show_values)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = label), size = 3.2, colour = "#0F172A")
  }
  p
}

#' Plot Bayesian/MDL model comparison across SBM classes or condition layers
#'
#' Visualizes posterior model weights, description-length / evidence deltas, or
#' log Bayes factors from [compare_expression_models()] or
#' [compare_condition_networks()].
#'
#' @param comparison A `"gensbm_model_comparison"` or
#'   `"gensbm_condition_comparison"` object.
#' @param metric Metric to display: `"posterior_weight"` (default), `"delta"`,
#'   or `"log_bf_vs_null"`.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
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
#' cmp <- compare_expression_models(net)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_model_comparison(cmp)
#' }
plot_model_comparison <- function(comparison,
                                  metric = c("posterior_weight", "delta", "log_bf_vs_null"),
                                  title = NULL) {
  is_within <- inherits(comparison, "gensbm_model_comparison")
  is_cond <- inherits(comparison, "gensbm_condition_comparison")
  if (!is_within && !is_cond) {
    stop("comparison must be a gensbm_model_comparison or gensbm_condition_comparison object",
         call. = FALSE)
  }
  .require_ggplot2("plot_model_comparison")
  metric <- match.arg(metric)

  tab <- comparison$summary
  if (is_cond && metric == "log_bf_vs_null" && !("log_bf_vs_null" %in% names(tab))) {
    metric <- "delta"
  }

  tab$val <- as.numeric(tab[[metric]])
  tab$model_label <- factor(tab$model, levels = rev(tab$model))
  if (is_cond && "independent" %in% names(tab)) {
    tab$group <- ifelse(!is.na(tab$independent) & tab$independent, "Rewired", "Conserved")
  } else {
    tab$group <- ifelse(tab$model == comparison$best_model, "Best model", "Candidate")
  }
  tab$annot <- if ("B" %in% names(tab)) paste0("B=", tab$B) else ""

  ylab_txt <- switch(
    metric,
    posterior_weight = "Posterior model weight",
    delta = if (identical(comparison$method, "posterior")) "Delta (-log evidence)" else "Delta description length",
    log_bf_vs_null = "log Bayes factor vs. B=1 null"
  )
  if (is.null(title)) {
    title <- if (is_cond) {
      sprintf("Condition Model Comparison (best: %s)", comparison$best_model)
    } else {
      sprintf("Co-expression Model Comparison (best: %s)", comparison$best_model)
    }
  }

  model_label <- val <- group <- annot <- NULL
  p <- ggplot2::ggplot(tab, ggplot2::aes(x = model_label, y = val, fill = group)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(
      values = c(
        "Best model" = "#2E7D6F",
        "Candidate" = "#94A3B8",
        "Rewired" = "#DC2626",
        "Conserved" = "#2563EB"
      ),
      name = NULL
    ) +
    ggplot2::labs(title = title, x = NULL, y = ylab_txt) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  if (any(nzchar(tab$annot))) {
    hj <- ifelse(tab$val >= 0, -0.15, 1.15)
    p <- p + ggplot2::geom_text(ggplot2::aes(label = annot), hjust = hj, size = 3.2)
  }
  y_lims <- if (metric == "posterior_weight") {
    c(0, max(1.08, max(tab$val, na.rm = TRUE) * 1.12))
  } else {
    NULL
  }
  y_exp <- if (any(nzchar(tab$annot)) && metric != "posterior_weight") {
    ggplot2::expansion(mult = c(0.12, 0.18))
  } else {
    ggplot2::expansion(mult = c(0.02, 0.06))
  }
  p + ggplot2::scale_y_continuous(limits = y_lims, expand = y_exp)
}

#' Plot cross-validation predictive accuracy and partition stability
#'
#' Visualizes held-out node-wise ridge \eqn{R^2} and cross-fold partition NMI
#' across candidate regularization/density values from [cv_expression_network()].
#'
#' @param cv A `"gensbm_cv"` object returned by [cv_expression_network()].
#' @param show_stability Logical; whether to show cross-fold NMI stability in a
#'   second facet (default `TRUE`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
#' @export
#' @examples
#' set.seed(42)
#' N <- 16L
#' M <- 50L
#' Om <- diag(1, N)
#' for (i in 1:7) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' for (i in 9:15) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
#' diag(Om) <- rowSums(abs(Om)) + 0.35
#' expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
#' cv_res <- cv_expression_network(expr, k = 3L, method = "pcor_shrink",
#'                                 density = c(0.10, 0.25))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_cv(cv_res)
#' }
plot_cv <- function(cv, show_stability = TRUE, title = NULL) {
  if (!inherits(cv, "gensbm_cv")) {
    stop("cv must be a gensbm_cv object from cv_expression_network()", call. = FALSE)
  }
  .require_ggplot2("plot_cv")

  pname <- cv$param_name
  df <- cv$summary
  df <- df[order(df[[pname]]), , drop = FALSE]
  best_val <- cv$best_params[[pname]]

  panel_list <- list(data.frame(
    param = df[[pname]],
    value = df$mean_r2,
    ymin = df$mean_r2 - ifelse(is.finite(df$sd_r2), df$sd_r2, 0),
    ymax = df$mean_r2 + ifelse(is.finite(df$sd_r2), df$sd_r2, 0),
    metric = "Held-out Ridge R^2",
    stringsAsFactors = FALSE
  ))
  if (isTRUE(show_stability)) {
    panel_list[[2L]] <- data.frame(
      param = df[[pname]],
      value = df$mean_nmi,
      ymin = NA_real_,
      ymax = NA_real_,
      metric = "Cross-fold Partition NMI",
      stringsAsFactors = FALSE
    )
  }
  plot_df <- do.call(rbind, panel_list)
  plot_df$metric <- factor(plot_df$metric, levels = unique(plot_df$metric))

  if (is.null(title)) {
    title <- sprintf("%d-fold CV (%s, best %s = %s)",
                     cv$k, cv$method, pname, format(best_val, digits = 3))
  }

  param <- value <- ymin <- ymax <- NULL
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = param, y = value)) +
    ggplot2::geom_vline(xintercept = best_val, linetype = "dashed", colour = "#DC2626") +
    ggplot2::geom_line(colour = "#2E7D6F", linewidth = 0.85) +
    ggplot2::geom_point(colour = "#2E7D6F", size = 2.6)

  eb_df <- plot_df[!is.na(plot_df$ymin), , drop = FALSE]
  if (nrow(eb_df) > 0L) {
    p <- p + ggplot2::geom_errorbar(
      data = eb_df,
      mapping = ggplot2::aes(x = param, ymin = ymin, ymax = ymax),
      width = 0, alpha = 0.45, colour = "#2E7D6F",
      inherit.aes = FALSE
    )
  }

  if (isTRUE(show_stability)) {
    p <- p + ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 1L)
  }
  p + ggplot2::labs(title = title, x = pname, y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}

.resolve_rewiring_edge_status <- function(edge_status) {
  if (is.null(edge_status)) return(NULL)
  valid <- c("conserved", "gained", "lost", "rewired", "sign_flipped")
  if (!is.character(edge_status) || length(edge_status) == 0L || anyNA(edge_status)) {
    stop("edge_status must be a non-empty character vector matching: ",
         paste(valid, collapse = ", "), call. = FALSE)
  }
  edge_status <- unique(edge_status)
  bad <- setdiff(edge_status, valid)
  if (length(bad) > 0L) {
    stop("Unknown edge_status value(s): ", paste(bad, collapse = ", "),
         ". Valid options are: ", paste(valid, collapse = ", "),
         call. = FALSE)
  }
  edge_status
}

# Build the overlay graph for the rewiring hierarchy. `edge_col` is aligned to
# the rows of `de_sub`; it is attached as an edge property so it follows
# rgraphtool's canonical edge reordering, and the aligned colours are returned
# in `$edge_col` (graph order) for plotting.
.subset_rewiring_hierarchy_network <- function(network, nst_base, de_sub,
                                               edge_col = NULL) {
  g_sub <- rgraphtool::graph_create(network$n_genes, directed = FALSE)
  col_out <- character(0)
  if (nrow(de_sub) > 0L) {
    keep <- (de_sub$from != de_sub$to) & !is.na(de_sub$from) & !is.na(de_sub$to)
    if (any(keep)) {
      rc <- cbind(as.integer(de_sub$from[keep]), as.integer(de_sub$to[keep]))
      if (is.null(edge_col)) {
        rgraphtool::graph_add_edges(g_sub, rc)
      } else {
        rgraphtool::graph_add_edges(
          g_sub, rc, properties = list(edge_col = as.character(edge_col)[keep])
        )
        col_out <- as.character(rgraphtool::graph_edge_property(g_sub, "edge_col"))
      }
    }
  }
  st_sub <- rgraphtool::nested_block_state(g_sub, nst_base$levels)
  net_sub <- network
  net_sub$graph <- g_sub
  net_sub$state <- st_sub
  list(network = net_sub, edge_col = col_out)
}

#' Visualize condition-specific co-expression rewiring diagnostics
#'
#' Produces per-module rewiring summaries (`"modules"`), differential hub
#' scatter plots (`"hubs"`), Fisher-\eqn{z} differential edge plots
#' (`"edges"`), or radial edge-bundled hierarchies colored by rewiring status
#' (`"hierarchy"`). For `type = "hierarchy"` and `type = "edges"`, `edge_status`
#' restricts the displayed edge classes and `separate = TRUE` splits each status
#' into its own panel instead of overlaying them in a single plot.
#'
#' @param network A `"gensbm_layered_network"` (or `"gensbm_layered_graph"` for
#'   `type` in `c("hubs", "edges")`, or `"modules"` when `blocks` is supplied).
#' @param type Diagnostic plot type: `"modules"` (default), `"hubs"`, `"edges"`,
#'   or `"hierarchy"`.
#' @param layers Optional length-2 character or integer layer selector passed to
#'   [differential_hubs()] and [differential_edges()].
#' @param top_n Number of top differential hubs (or modules) to label
#'   (default `15L`).
#' @param padj_threshold BH FDR cutoff passed to [differential_edges()]
#'   (default `0.05`).
#' @param n_perm,seed Permutation settings passed to [differential_edges()].
#' @param title Optional plot title.
#' @param edge_status Optional character vector specifying which edge rewiring
#'   statuses to display when `type` is `"hierarchy"` or `"edges"` (any subset of
#'   `c("conserved", "gained", "lost", "rewired", "sign_flipped")`). `NULL`
#'   (default) displays all present statuses.
#' @param separate Logical; if `TRUE` and `type` is `"hierarchy"` or `"edges"`,
#'   plot each edge rewiring status separately in its own panel (on a shared
#'   radial hierarchy layout for `"hierarchy"`, or faceted panels for `"edges"`).
#'   If `FALSE` (default), selected statuses are overlaid in a single plot.
#' @param ncol Optional positive integer number of columns when
#'   `separate = TRUE`.
#' @param ... Additional arguments forwarded to [plot_expression_hierarchy()]
#'   when `type = "hierarchy"`.
#' @return A `ggplot2` object for `"modules"`, `"hubs"`, and `"edges"`, the
#'   radial hierarchy layout invisibly for `type = "hierarchy"` with
#'   `separate = FALSE`, or a named list of hierarchy layouts invisibly for
#'   `type = "hierarchy"` with `separate = TRUE`.
#' @export
#' @examples
#' set.seed(42)
#' N <- 16L
#' M <- 25L
#' Om1 <- diag(1, N)
#' for (i in 1:7) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.4
#' for (i in 9:15) Om1[i, i + 1L] <- Om1[i + 1L, i] <- -0.4
#' diag(Om1) <- rowSums(abs(Om1)) + 0.35
#' Om2 <- Om1
#' Om2[9, 10] <- Om2[10, 9] <- 0.4
#' e1 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om1)))
#' e2 <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om2)))
#' rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
#' lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_rewiring(lnet, type = "edges")
#' }
#' \dontrun{
#' # Show each edge status in its own network panel
#' plot_rewiring(lnet, type = "hierarchy", label_top = 8L, separate = TRUE)
#'
#' # Overlay only gained, lost, and sign-flipped edges in one hierarchy
#' plot_rewiring(lnet, type = "hierarchy",
#'               edge_status = c("gained", "lost", "sign_flipped"),
#'               label_top = 8L)
#' }
plot_rewiring <- function(network,
                          type = c("modules", "hubs", "edges", "hierarchy"),
                          layers = NULL,
                          top_n = 15L,
                          padj_threshold = 0.05,
                          n_perm = 200L,
                          seed = NULL,
                          title = NULL,
                          edge_status = NULL,
                          separate = FALSE,
                          ncol = NULL,
                          ...) {
  type <- match.arg(type)
  top_n <- max(0L, as.integer(top_n))
  edge_status <- .resolve_rewiring_edge_status(edge_status)
  separate <- isTRUE(separate)
  if (!is.null(ncol)) {
    if (!is.numeric(ncol) || length(ncol) != 1L || is.na(ncol) || ncol < 1) {
      stop("ncol must be a positive integer", call. = FALSE)
    }
    ncol <- as.integer(ncol)
  }

  if (type == "hierarchy") {
    if (!inherits(network, "gensbm_layered_network")) {
      stop("type = 'hierarchy' requires a gensbm_layered_network object", call. = FALSE)
    }
    de <- differential_edges(network, layers = layers, padj_threshold = padj_threshold,
                             n_perm = n_perm, seed = seed)
    if (nrow(de) > 0L) {
      de <- de[de$from != de$to, , drop = FALSE]
    }

    status_cols <- c(
      conserved = grDevices::adjustcolor("#475569", if (separate) 0.6 else 0.42),
      gained = grDevices::adjustcolor("#059669", 0.78),
      lost = grDevices::adjustcolor("#D97706", 0.78),
      rewired = grDevices::adjustcolor("#7C3AED", 0.82),
      sign_flipped = grDevices::adjustcolor("#DC2626", 0.88)
    )

    dots <- list(...)
    export_names <- c("output", "width", "height", "dpi")
    plot_dots <- dots[setdiff(names(dots), export_names)]
    # light grey tree (Tango Aluminium), clear of the edge-status colours
    if (is.null(plot_dots$tree_col)) plot_dots$tree_col <- "#d3d7cf"
    out_file <- dots$output
    out_w <- if (!is.null(dots$width)) dots$width else 7
    out_h <- if (!is.null(dots$height)) dots$height else 7
    out_dpi <- if (!is.null(dots$dpi)) dots$dpi else 150

    nst_base <- .as_nested_hierarchy_state(network)

    if (!separate) {
      de_plot <- if (is.null(edge_status)) de else de[de$status %in% edge_status, , drop = FALSE]
      if (nrow(de_plot) > 0L) {
        ord_z <- order(match(de_plot$status, names(status_cols)))
        de_plot <- de_plot[ord_z, , drop = FALSE]
        e_col <- unname(status_cols[de_plot$status])
      } else {
        e_col <- character(0)
      }
      sub_ov <- .subset_rewiring_hierarchy_network(network, nst_base, de_plot,
                                                   edge_col = e_col)
      net_sub <- sub_ov$network
      e_col <- sub_ov$edge_col
      ttl <- if (is.null(title)) {
        if (is.null(edge_status)) {
          "Condition Rewiring Hierarchy"
        } else {
          sprintf("Condition Rewiring Hierarchy (%s)", paste(edge_status, collapse = ", "))
        }
      } else {
        title
      }

      leg <- function(lay) {
        leg_st <- if (!is.null(edge_status)) edge_status else intersect(names(status_cols), unique(de_plot$status))
        if (length(leg_st) > 0L) {
          counts <- vapply(leg_st, function(s) sum(de_plot$status == s), integer(1))
          graphics::legend(
            "bottomleft",
            legend = sprintf("%s (%d)", leg_st, counts),
            col = unname(status_cols[leg_st]), lwd = 2.2,
            bty = "n", cex = 0.75
          )
        }
      }
      draw_overlay <- function() {
        do.call(
          plot_expression_hierarchy,
          c(list(network = net_sub, edge_col = e_col, main = ttl, annotate = leg), plot_dots)
        )
      }

      if (!is.null(out_file)) {
        rgraphtool::save_graph_plot(draw_overlay(), output = out_file,
                                    width = out_w, height = out_h, dpi = out_dpi)
        return(invisible(NULL))
      }
      return(invisible(draw_overlay()))
    }

    # separate = TRUE: one hierarchy panel per edge status on identical node coordinates
    panel_statuses <- if (!is.null(edge_status)) {
      edge_status
    } else {
      present <- intersect(names(status_cols), unique(de$status))
      if (length(present) > 0L) present else "conserved"
    }
    n_pan <- length(panel_statuses)
    nc <- if (!is.null(ncol)) min(ncol, n_pan) else if (n_pan <= 3L) n_pan else as.integer(ceiling(sqrt(n_pan)))
    nr <- as.integer(ceiling(n_pan / nc))
    if (is.null(dots$width)) out_w <- max(7, 4.2 * nc)
    if (is.null(dots$height)) out_h <- max(5, 4.2 * nr)

    draw_separate <- function() {
      op <- graphics::par(no.readonly = TRUE)
      on.exit(graphics::par(op), add = TRUE)
      has_outer <- !is.null(title) && nzchar(title)
      graphics::par(
        mfrow = c(nr, nc),
        mar = c(0.8, 0.8, 2.2, 0.8),
        oma = c(0.2, 0.2, if (has_outer) 2.2 else 0.4, 0.2)
      )
      lays <- vector("list", n_pan)
      names(lays) <- panel_statuses
      for (st in panel_statuses) {
        de_st <- de[de$status == st, , drop = FALSE]
        sub_st <- .subset_rewiring_hierarchy_network(
          network, nst_base, de_st,
          edge_col = rep.int(unname(status_cols[st]), nrow(de_st))
        )
        net_st <- sub_st$network
        e_col_st <- sub_st$edge_col
        panel_ttl <- sprintf("%s (n = %d)", st, nrow(de_st))
        lays[[st]] <- do.call(
          plot_expression_hierarchy,
          c(list(network = net_st, edge_col = e_col_st, main = panel_ttl), plot_dots)
        )
      }
      if (has_outer) {
        graphics::mtext(title, outer = TRUE, cex = 1.05, font = 2, line = 0.4)
      }
      lays
    }

    if (!is.null(out_file)) {
      rgraphtool::save_graph_plot(draw_separate(), output = out_file,
                                  width = out_w, height = out_h, dpi = out_dpi)
      return(invisible(NULL))
    }
    return(invisible(draw_separate()))
  }

  .require_ggplot2("plot_rewiring")

  if (type == "modules") {
    mr <- module_rewiring(network)
    if (nrow(mr) == 0L) {
      stop("No modules with >= 2 genes to plot", call. = FALSE)
    }
    mr$label <- sprintf("M%d (n=%d)", mr$block, mr$size)
    max_delta_density <- mean_jaccard <- size <- label <- NULL
    ttl <- if (is.null(title)) "Module Co-expression Conservation vs. Density Shift" else title
    p <- ggplot2::ggplot(
      mr,
      ggplot2::aes(x = max_delta_density, y = mean_jaccard, size = size, label = label)
    ) +
      ggplot2::geom_point(colour = "#2E7D6F", alpha = 0.85) +
      ggplot2::geom_text(vjust = -0.9, size = 3.0, check_overlap = TRUE, show.legend = FALSE) +
      ggplot2::scale_size_continuous(range = c(3, 8), name = "Module size") +
      ggplot2::ylim(max(0, min(mr$mean_jaccard) - 0.08), 1.08) +
      ggplot2::labs(
        title = ttl,
        x = "Max cross-condition density shift",
        y = "Mean internal edge Jaccard"
      ) +
      ggplot2::theme_minimal(base_size = 11)
    return(p)
  }

  if (type == "hubs") {
    dh <- differential_hubs(network, layers = layers)
    # genes measured in one condition only have no point on this scatter
    if (!is.null(dh$measured)) dh <- dh[dh$measured == "both", , drop = FALSE]
    la <- if (nrow(dh) > 0L) dh$layer_a[1L] else "Layer A"
    lb <- if (nrow(dh) > 0L) dh$layer_b[1L] else "Layer B"
    dh$label <- ""
    if (top_n > 0L && nrow(dh) > 0L) {
      idx_top <- seq_len(min(top_n, nrow(dh)))
      dh$label[idx_top] <- dh$gene[idx_top]
    }
    ttl <- if (is.null(title)) sprintf("Differential Hub Connectivity (%s vs %s)", la, lb) else title
    k_in_a <- k_in_b <- delta_k_in <- label <- NULL
    p <- ggplot2::ggplot(dh, ggplot2::aes(x = k_in_a, y = k_in_b, colour = delta_k_in)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#64748B") +
      ggplot2::geom_point(size = 2.4, alpha = 0.85) +
      ggplot2::scale_colour_gradient2(
        low = "#2563EB", mid = "#CBD5E1", high = "#DC2626", midpoint = 0,
        name = expression(Delta * k["in"])
      ) +
      ggplot2::labs(
        title = ttl,
        x = paste0("k_in (", la, ")"),
        y = paste0("k_in (", lb, ")")
      ) +
      ggplot2::theme_minimal(base_size = 11)
    if (any(nzchar(dh$label))) {
      p <- p + ggplot2::geom_text(
        data = dh[nzchar(dh$label), , drop = FALSE],
        mapping = ggplot2::aes(label = label),
        size = 3.0, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE
      )
    }
    return(p)
  }

  # type == "edges"
  de <- differential_edges(network, layers = layers, padj_threshold = padj_threshold,
                             n_perm = n_perm, seed = seed)
  la <- if (nrow(de) > 0L) de$layer_a[1L] else "Layer A"
  lb <- if (nrow(de) > 0L) de$layer_b[1L] else "Layer B"
  # "new" / "dropped" edges are measured in one condition only: no (z_a, z_b) point
  if (!is.null(de$measured)) de <- de[de$measured == "both", , drop = FALSE]
  ttl <- if (is.null(title)) sprintf("Differential Co-expression Edges (%s vs %s)", la, lb) else title

  status_pal <- c(
    conserved = "#475569",
    gained = "#059669",
    lost = "#D97706",
    rewired = "#7C3AED",
    sign_flipped = "#DC2626"
  )
  if (!is.null(edge_status)) {
    de <- de[de$status %in% edge_status, , drop = FALSE]
    status_pal <- status_pal[edge_status]
  }
  de$status <- factor(de$status, levels = names(status_pal))

  z_a <- z_b <- status <- NULL
  p <- ggplot2::ggplot(de, ggplot2::aes(x = z_a, y = z_b, colour = status)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#475569") +
    ggplot2::geom_point(size = 2.0, alpha = 0.8) +
    ggplot2::scale_colour_manual(values = status_pal, drop = FALSE, name = "Edge status") +
    ggplot2::labs(
      title = ttl,
      x = paste0("Fisher-z partial correlation (", la, ")"),
      y = paste0("Fisher-z partial correlation (", lb, ")")
    ) +
    ggplot2::theme_minimal(base_size = 11)
  if (separate) {
    p <- p + ggplot2::facet_wrap(~ status, ncol = ncol, drop = is.null(edge_status))
  }
  p
}

#' @rdname plot_expression_hierarchy
#' @method plot gensbm_network
#' @param x Object to plot.
#' @param type Visualization view: `"hierarchy"`, `"blocks"`, `"network"`, or
#'   `"assortativity"`.
#' @export
plot.gensbm_network <- function(x, type = c("hierarchy", "blocks", "network", "assortativity"), ...) {
  type <- match.arg(type)
  switch(
    type,
    hierarchy = plot_expression_hierarchy(x, ...),
    blocks = plot_block_network(x, ...),
    network = plot_gene_network(x, ...),
    assortativity = plot_block_assortativity(x, ...)
  )
}

#' @rdname plot_rewiring
#' @method plot gensbm_layered_network
#' @param x A `"gensbm_layered_network"` object.
#' @param type Visualization view: `"rewiring"`, `"hierarchy"`, `"blocks"`, or
#'   `"assortativity"`.
#' @export
plot.gensbm_layered_network <- function(x, type = c("rewiring", "hierarchy", "blocks", "assortativity"), ...) {
  type <- match.arg(type)
  switch(
    type,
    rewiring = plot_rewiring(x, ...),
    hierarchy = plot_expression_hierarchy(x, ...),
    blocks = plot_block_network(x, ...),
    assortativity = plot_block_assortativity(x, ...)
  )
}

#' @rdname plot_module_marginals
#' @method plot gensbm_posterior
#' @param x A `"gensbm_posterior"` object.
#' @export
plot.gensbm_posterior <- function(x, ...) {
  plot_module_marginals(x, ...)
}

#' @rdname plot_cv
#' @method plot gensbm_cv
#' @param x A `"gensbm_cv"` object.
#' @param ... Additional arguments passed to [plot_cv()].
#' @export
plot.gensbm_cv <- function(x, ...) {
  plot_cv(x, ...)
}

#' @rdname plot_module_traits
#' @method plot gensbm_eigengene_traits
#' @param x A `"gensbm_eigengene_traits"` object.
#' @param ... Additional arguments passed to [plot_module_traits()].
#' @export
plot.gensbm_eigengene_traits <- function(x, ...) {
  plot_module_traits(x, ...)
}

#' @rdname plot_model_comparison
#' @method plot gensbm_model_comparison
#' @param x A `"gensbm_model_comparison"` object.
#' @param ... Additional arguments passed to [plot_model_comparison()].
#' @export
plot.gensbm_model_comparison <- function(x, ...) {
  plot_model_comparison(x, ...)
}

#' @rdname plot_model_comparison
#' @method plot gensbm_condition_comparison
#' @param x A `"gensbm_condition_comparison"` object.
#' @export
plot.gensbm_condition_comparison <- function(x, ...) {
  plot_model_comparison(x, ...)
}
