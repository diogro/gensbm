# Base-graphics versions of the statistical figures, and the helpers both
# engines share. Every plot function takes `engine = c("auto", "ggplot",
# "base")`: "auto" uses ggplot2 when it is installed and base graphics
# otherwise. The base functions here take the data each plot function has
# already prepared, so the two engines draw the same numbers.

.plot_engine <- function(engine = c("auto", "ggplot", "base"), fn_name) {
  engine <- match.arg(engine)
  if (engine == "auto") {
    return(if (requireNamespace("ggplot2", quietly = TRUE)) "ggplot" else "base")
  }
  if (engine == "ggplot") .require_ggplot2(fn_name)
  engine
}

# One diverging scale for the whole package: negative red, zero near white,
# positive blue.
.div_low <- "#DC2626"
.div_mid <- "#F8FAFC"
.div_high <- "#2563EB"

# `deep = TRUE` adds darker ends, for dense heatmaps where most cells are
# far from the extremes.
.diverging_cols <- function(n = 101L, deep = FALSE) {
  stops <- if (deep) c("#7F1D1D", .div_low, .div_mid, .div_high, "#1E3A8A") else c(.div_low, .div_mid, .div_high)
  grDevices::colorRampPalette(stops)(n)
}

.sequential_cols <- function(low = "#F8FAFC", high = "#2E7D6F", n = 101L) {
  grDevices::colorRampPalette(c(low, high))(n)
}

.gg_fill_diverging <- function(limits = NULL, name = NULL, na.value = "#E2E8F0") {
  ggplot2::scale_fill_gradient2(low = .div_low, mid = .div_mid, high = .div_high,
                                midpoint = 0, limits = limits, na.value = na.value, name = name)
}

.gg_colour_diverging <- function(limits = NULL, name = NULL, mid = "#CBD5E1") {
  ggplot2::scale_colour_gradient2(low = .div_low, mid = mid, high = .div_high,
                                  midpoint = 0, limits = limits, name = name)
}

# Colours for values on a palette over `zlim` (values outside are clamped).
.value_cols <- function(v, cols, zlim, na_col = "#E2E8F0") {
  v <- as.numeric(v)
  span <- zlim[2L] - zlim[1L]
  t01 <- if (span > 0) (pmin(pmax(v, zlim[1L]), zlim[2L]) - zlim[1L]) / span else rep(0.5, length(v))
  out <- cols[1L + round(t01 * (length(cols) - 1L))]
  out[is.na(v)] <- na_col
  out
}

# Point sizes (cex) growing with the square root of a count, as ggplot2's
# scale_size does.
.size_cex <- function(v, range = c(1.1, 2.6)) {
  v <- as.numeric(v)
  if (length(v) == 0L) return(numeric(0))
  fin <- v[is.finite(v)]
  if (length(fin) == 0L || diff(base::range(fin)) <= 0) return(rep(mean(range), length(v)))
  s <- sqrt(pmax(v, 0))
  lo <- sqrt(max(min(fin), 0)); hi <- sqrt(max(fin))
  out <- range[1L] + (s - lo) / (hi - lo) * diff(range)
  out[!is.finite(out)] <- mean(range)
  out
}

# par() for one panel; the caller restores with on.exit(graphics::par(op)).
# `right` adds margin lines for legends drawn beside the panel.
.base_par <- function(mar = c(4, 4, 3.4, 1), right = 0) {
  graphics::par(mar = mar + c(0, 0, 0, right), mgp = c(2.3, 0.55, 0), tcl = -0.25,
                las = 1, cex.axis = 0.8, cex.lab = 0.9, xpd = FALSE)
}

.base_titles <- function(title = NULL, subtitle = NULL) {
  has_sub <- !is.null(subtitle) && nzchar(subtitle)
  if (!is.null(title) && nzchar(title)) {
    graphics::mtext(title, side = 3L, adj = 0, line = if (has_sub) 1.45 else 0.6,
                    font = 2L, cex = 1.02)
  }
  if (has_sub) {
    graphics::mtext(subtitle, side = 3L, adj = 0, line = 0.35, cex = 0.74, col = "#475569")
  }
  invisible(NULL)
}

# An empty panel with a light grid and axes without a box.
.base_window <- function(xlim, ylim, xlab = "", ylab = "", grid = "xy", asp = NA,
                         xaxt = TRUE, yaxt = TRUE) {
  graphics::plot.new()
  graphics::plot.window(xlim = xlim, ylim = ylim, asp = asp)
  if (grepl("y", grid)) graphics::abline(h = graphics::axTicks(2L), col = "#E5E7EB", lwd = 0.7)
  if (grepl("x", grid)) graphics::abline(v = graphics::axTicks(1L), col = "#E5E7EB", lwd = 0.7)
  if (xaxt) graphics::axis(1L, col = NA, col.ticks = "#94A3B8", col.axis = "#334155")
  if (yaxt) graphics::axis(2L, col = NA, col.ticks = "#94A3B8", col.axis = "#334155")
  graphics::title(xlab = xlab, ylab = ylab, col.lab = "#0F172A")
  invisible(NULL)
}

# A legend in the right margin. `y` is the top of the legend in npc units of
# the panel; the function returns the y at which the next legend can start.
.base_legend <- function(labels, cols, title = NULL, y = 1, pch = 21L, pt.cex = 1.3,
                         lwd = NA, border = "#0F172A") {
  if (length(labels) == 0L) return(y)
  x0 <- graphics::grconvertX(1.02, "npc", "user")
  y0 <- graphics::grconvertY(y, "npc", "user")
  filled <- !is.na(pch) && pch %in% 21:25
  lg <- graphics::legend(
    x = x0, y = y0, legend = labels, title = title, title.adj = 0, bty = "n", xpd = NA,
    pch = if (is.na(lwd)) pch else NA, lwd = lwd,
    col = if (filled) border else cols, pt.bg = if (filled) cols else NA,
    pt.cex = pt.cex, cex = 0.74, y.intersp = 1.05
  )
  graphics::grconvertY(lg$rect$top - lg$rect$h, "user", "npc") - 0.03
}

# Three reference sizes for a size scale, in the right margin.
.base_size_legend <- function(v, title = "Size", y = 1, range = c(1.1, 2.6)) {
  fin <- v[is.finite(v)]
  if (length(fin) == 0L || diff(base::range(fin)) <= 0) return(y)
  ref <- unique(round(stats::quantile(fin, c(0, 0.5, 1), names = FALSE)))
  cexs <- .size_cex(c(fin, ref), range)[length(fin) + seq_along(ref)]
  x0 <- graphics::grconvertX(1.02, "npc", "user")
  y0 <- graphics::grconvertY(y, "npc", "user")
  lg <- graphics::legend(x = x0, y = y0, legend = ref, title = title, title.adj = 0, bty = "n",
                         xpd = NA, pch = 21L, col = "#0F172A", pt.bg = "#CBD5E1",
                         pt.cex = cexs, cex = 0.74, y.intersp = 1.3, x.intersp = 1.7)
  graphics::grconvertY(lg$rect$top - lg$rect$h, "user", "npc") - 0.03
}

# A colour bar in the right margin, from `y` down.
.base_colourbar <- function(cols, zlim, title = NULL, y = 1, height = 0.42) {
  x0 <- graphics::grconvertX(1.04, "npc", "user")
  x1 <- graphics::grconvertX(1.08, "npc", "user")
  yt <- graphics::grconvertY(y - 0.07, "npc", "user")
  yb <- graphics::grconvertY(y - 0.07 - height, "npc", "user")
  op <- graphics::par(xpd = NA)
  on.exit(graphics::par(op), add = TRUE)
  if (!is.null(title)) {
    graphics::text(x0, graphics::grconvertY(y, "npc", "user"), title, adj = c(0, 1), cex = 0.74)
  }
  graphics::rasterImage(grDevices::as.raster(matrix(rev(cols), ncol = 1L)), x0, yb, x1, yt)
  graphics::rect(x0, yb, x1, yt, border = "#94A3B8", lwd = 0.6)
  at <- pretty(zlim, n = 4L)
  at <- at[at >= zlim[1L] & at <= zlim[2L]]
  ya <- yb + (at - zlim[1L]) / (zlim[2L] - zlim[1L]) * (yt - yb)
  graphics::text(x1, ya, format(at), pos = 4L, cex = 0.68, offset = 0.25, col = "#334155")
  y - 0.07 - height - 0.05
}

# Left margin, in lines, wide enough for these axis labels.
.base_left_margin <- function(labels, cex = 0.8, min_lines = 3) {
  w <- max(graphics::strwidth(as.character(labels), units = "inches", cex = cex), 0)
  max(min_lines, w / graphics::par("csi") + 1.6)
}

# Labels of points, thinned so they do not overlap (like check_overlap).
.base_point_labels <- function(x, y, labels, cex = 0.68, col = "#0F172A") {
  keep <- which(nzchar(labels) & is.finite(x) & is.finite(y))
  if (length(keep) == 0L) return(invisible(NULL))
  w <- graphics::strwidth(labels[keep], cex = cex)
  h <- graphics::strheight(labels[keep], cex = cex) * 1.2
  dy <- graphics::strheight("M", cex = cex) * 1.1
  bx <- cbind(x[keep] - w / 2, y[keep] + dy - h / 2, x[keep] + w / 2, y[keep] + dy + h / 2)
  shown <- integer(0)
  for (i in seq_along(keep)) {
    hit <- FALSE
    for (j in shown) {
      if (bx[i, 1L] < bx[j, 3L] && bx[j, 1L] < bx[i, 3L] &&
          bx[i, 2L] < bx[j, 4L] && bx[j, 2L] < bx[i, 4L]) {
        hit <- TRUE
        break
      }
    }
    if (!hit) shown <- c(shown, i)
  }
  graphics::text(x[keep[shown]], y[keep[shown]] + dy, labels[keep[shown]], cex = cex, col = col,
                 xpd = NA)
  invisible(NULL)
}

# ---- Generic figures --------------------------------------------------------

# A matrix as tiles, first row at the top. `labels` is a matrix of cell text.
.base_heatmap <- function(mat, cols, zlim, labels = NULL, title = NULL, subtitle = NULL,
                          xlab = "", ylab = "", legend_title = NULL, box_diag = FALSE,
                          na_col = "#E2E8F0", label_cex = 0.66) {
  nr <- nrow(mat); nc <- ncol(mat)
  rn <- if (is.null(rownames(mat))) seq_len(nr) else rownames(mat)
  cn <- if (is.null(colnames(mat))) seq_len(nc) else colnames(mat)
  op <- .base_par(mar = c(5.2, .base_left_margin(rn) + 1.2, 3.6, 1), right = 5.5)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5), asp = 1,
                        xaxs = "i", yaxs = "i")
  xx <- as.vector(col(mat)); yy <- nr + 1L - as.vector(row(mat))
  graphics::rect(xx - 0.5, yy - 0.5, xx + 0.5, yy + 0.5,
                 col = .value_cols(as.vector(mat), cols, zlim, na_col), border = "#FFFFFF", lwd = 1)
  if (isTRUE(box_diag)) {
    d <- seq_len(min(nr, nc))
    graphics::rect(d - 0.5, nr + 1L - d - 0.5, d + 0.5, nr + 1L - d + 0.5,
                   border = "#0F172A", lwd = 1.6)
  }
  if (!is.null(labels)) {
    graphics::text(xx, yy, as.vector(labels), cex = label_cex, col = "#0F172A")
  }
  graphics::axis(1L, at = seq_len(nc), labels = cn, tick = FALSE, las = 2L, line = -0.5)
  graphics::axis(2L, at = nr:1, labels = rn, tick = FALSE, line = -0.5)
  graphics::title(xlab = xlab, line = 4)
  graphics::title(ylab = ylab, line = graphics::par("mar")[2L] - 1.2)
  .base_titles(title, subtitle)
  .base_colourbar(cols, zlim, legend_title)
  invisible(NULL)
}

# Horizontal lollipops or interval dots, one row per label, first row on top.
# `text` is written beyond each point; `lo` / `hi` draw an interval instead of
# a stem. `legends` is a list of lists(title, labels, cols).
.base_lollipop <- function(value, label, col, origin = 0, cex = 1.7, text = NULL,
                           lo = NULL, hi = NULL, vref = origin, vdot = NULL, xlab = "",
                           title = NULL, subtitle = NULL, legends = NULL, size = NULL,
                           size_title = "Size", xlim = NULL, pad = c(0.18, 0.24)) {
  n <- length(value)
  y <- n:1
  if (is.null(xlim)) {
    xr <- base::range(c(value, origin, lo, hi, vref), finite = TRUE)
    span <- if (diff(xr) > 0) diff(xr) else 1
    xlim <- c(xr[1L] - pad[1L] * span, xr[2L] + pad[2L] * span)
  }
  has_leg <- length(legends) > 0L || !is.null(size)
  op <- .base_par(mar = c(4, .base_left_margin(label), 3.6, 1), right = if (has_leg) 7.5 else 0)
  on.exit(graphics::par(op), add = TRUE)
  .base_window(xlim, c(0.4, n + 0.6), xlab = xlab, grid = "x", yaxt = FALSE)
  graphics::axis(2L, at = y, labels = label, tick = FALSE, line = -0.4)
  if (!is.null(vref)) graphics::abline(v = vref, lty = 2L, col = "#475569")
  if (!is.null(vdot) && is.finite(vdot)) graphics::abline(v = vdot, lty = 3L, col = "#0F766E", lwd = 1.4)
  if (!is.null(lo)) {
    graphics::segments(lo, y, hi, y, col = col, lwd = 2)
    graphics::segments(c(lo, hi), rep(y, 2L) - 0.11, c(lo, hi), rep(y, 2L) + 0.11, col = rep(col, 2L),
                       lwd = 2)
  } else {
    graphics::segments(rep(origin, n), y, value, y, col = col, lwd = 2.4)
  }
  graphics::points(value, y, pch = 21L, bg = col, col = "#0F172A", cex = cex, lwd = 0.8)
  if (!is.null(text)) {
    edge_hi <- if (is.null(hi)) value else hi
    edge_lo <- if (is.null(lo)) value else lo
    right <- value >= origin
    graphics::text(ifelse(right, edge_hi, edge_lo), y, text, pos = ifelse(right, 4L, 2L),
                   cex = 0.7, col = "#0F172A", offset = 0.55, xpd = NA)
  }
  .base_titles(title, subtitle)
  yl <- 1
  for (lg in legends) yl <- .base_legend(lg$labels, lg$cols, lg$title, y = yl)
  if (!is.null(size)) .base_size_legend(size, size_title, y = yl)
  invisible(NULL)
}

# A scatter plot with optional reference lines, point labels and legends.
.base_scatter <- function(x, y, col, cex = 1, pch = 16L, bg = NA, labels = NULL, xlab = "",
                          ylab = "", title = NULL, subtitle = NULL, diagonal = FALSE,
                          hline = NULL, vline = NULL, hline_col = "#64748B", legends = NULL,
                          size = NULL, size_title = "Size", colourbar = NULL, xlim = NULL,
                          ylim = NULL, asp = NA, new_par = TRUE) {
  if (is.null(xlim)) xlim <- grDevices::extendrange(x[is.finite(x)], f = 0.06)
  if (is.null(ylim)) ylim <- grDevices::extendrange(y[is.finite(y)], f = 0.08)
  has_leg <- length(legends) > 0L || !is.null(size) || !is.null(colourbar)
  if (new_par) {
    op <- .base_par(right = if (has_leg) 7.5 else 0)
    on.exit(graphics::par(op), add = TRUE)
  }
  .base_window(xlim, ylim, xlab = xlab, ylab = ylab, asp = asp)
  if (!is.null(hline)) graphics::abline(h = hline, lty = 3L, col = hline_col)
  if (!is.null(vline)) graphics::abline(v = vline, lty = 3L, col = "#64748B")
  if (isTRUE(diagonal)) graphics::abline(0, 1, lty = 2L, col = "#475569")
  graphics::points(x, y, pch = pch, col = col, bg = bg, cex = cex, lwd = 0.8)
  if (!is.null(labels)) .base_point_labels(x, y, labels)
  .base_titles(title, subtitle)
  yl <- 1
  for (lg in legends) {
    yl <- .base_legend(lg$labels, lg$cols, lg$title, y = yl,
                       pch = if (is.null(lg$pch)) 21L else lg$pch)
  }
  if (!is.null(size)) yl <- .base_size_legend(size, size_title, y = yl)
  if (!is.null(colourbar)) .base_colourbar(colourbar$cols, colourbar$zlim, colourbar$title, y = yl)
  invisible(NULL)
}

# Rows and columns for `n` panels.
.base_grid <- function(n, ncol = NULL) {
  nc <- if (!is.null(ncol)) min(ncol, n) else if (n <= 3L) n else as.integer(ceiling(sqrt(n)))
  c(as.integer(ceiling(n / nc)), nc)
}

# Colours of the levels that occur, in level order (drop = TRUE).
.present_levels <- function(f, pal) {
  lv <- intersect(names(pal), unique(as.character(f)))
  list(title = NULL, labels = lv, cols = unname(pal[lv]))
}

# Several panels on one page, with a shared title. Returns the par() to
# restore.
.base_panels_begin <- function(nr, nc, title = NULL, subtitle = NULL) {
  op <- graphics::par(no.readonly = TRUE)
  has_sub <- !is.null(subtitle) && nzchar(subtitle)
  graphics::par(mfrow = c(nr, nc),
                oma = c(0, 0, if (is.null(title)) 0.3 else if (has_sub) 3 else 2, 0))
  op
}

.base_panels_title <- function(title = NULL, subtitle = NULL) {
  has_sub <- !is.null(subtitle) && nzchar(subtitle)
  if (!is.null(title) && nzchar(title)) {
    graphics::mtext(title, outer = TRUE, adj = 0.01, font = 2L, cex = 1.02,
                    line = if (has_sub) 1.4 else 0.5)
  }
  if (has_sub) graphics::mtext(subtitle, outer = TRUE, adj = 0.01, cex = 0.74, col = "#475569", line = 0.3)
  invisible(NULL)
}

.base_panel_label <- function(label) {
  graphics::mtext(label, side = 3L, adj = 0, line = 0.3, cex = 0.8, font = 2L)
}

# A legend of line colours on a ggplot whose layers set their colours as
# identity aesthetics (the hierarchy plots): an empty layer carries the keys.
.gg_add_line_legend <- function(p, labels, cols, title = NULL) {
  if (length(labels) == 0L) return(p)
  d <- data.frame(x = NA_real_, y = NA_real_, key = factor(labels, levels = labels))
  x <- y <- key <- NULL
  p + ggplot2::geom_line(data = d, mapping = ggplot2::aes(x = x, y = y, colour = key),
                         na.rm = TRUE, linewidth = 1.1, show.legend = TRUE) +
    ggplot2::scale_colour_manual(values = stats::setNames(unname(cols), labels), name = title,
                                 drop = FALSE) +
    ggplot2::theme(legend.position = "right")
}

# Arguments in `dots` that `fn` takes.
.dots_for <- function(dots, fn) dots[intersect(names(dots), names(formals(fn)))]
