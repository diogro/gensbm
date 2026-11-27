# Zero-dependency exact hypergeometric module enrichment and dotplot.

.normalize_gene_sets <- function(gene_sets, universe, min_set_size, max_set_size) {
  if (is.data.frame(gene_sets)) {
    if (ncol(gene_sets) < 2L) {
      stop("gene_sets data.frame must have at least 2 columns (term, gene)", call. = FALSE)
    }
    terms <- as.character(gene_sets[[1L]])
    genes <- as.character(gene_sets[[2L]])
    ok <- !is.na(terms) & nzchar(terms) & !is.na(genes) & nzchar(genes)
    gs_list <- split(genes[ok], terms[ok])
  } else if (is.list(gene_sets)) {
    gs_list <- gene_sets
    if (is.null(names(gs_list)) || any(!nzchar(names(gs_list)))) {
      names(gs_list) <- paste0("Set", seq_along(gs_list))
    }
  } else {
    stop("gene_sets must be a named list of character vectors or a 2-column TERM2GENE data.frame",
         call. = FALSE)
  }

  out <- list()
  for (nm in names(gs_list)) {
    g_clean <- intersect(unique(as.character(gs_list[[nm]])), universe)
    if (length(g_clean) >= min_set_size && length(g_clean) <= max_set_size) {
      out[[nm]] <- g_clean
    }
  }
  out
}

#' Exact hypergeometric gene-set enrichment per SBM module
#'
#' Tests every inferred co-expression module for over-representation against a
#' collection of pathways, GO terms, or regulons using an exact hypergeometric
#' test (`stats::phyper()`) strictly conditioned on the filtered network gene
#' universe (avoiding genome-wide background inflation).
#'
#' @param network A `"gensbm_network"`, `"gensbm_layered_network"`, named block
#'   vector (names = gene IDs), or character vector of genes (when `blocks` is
#'   provided).
#' @param gene_sets Either a named list of character vectors (pathway -> genes)
#'   or a 2-column `data.frame` in `TERM2GENE` format (column 1 = term, column 2
#'   = gene), compatible with `clusterProfiler` term tables.
#' @param blocks Optional integer block vector or `rgraphtool` state when
#'   `network` is a character vector of genes (or overriding modules in
#'   `network`).
#' @param level Hierarchy level (`0L` = finest) when extracting blocks from
#'   `network`.
#' @param background Optional character vector defining the background universe;
#'   defaults to `network$genes` (the exact genes entering network inference).
#' @param min_set_size,max_set_size Minimum and maximum gene-set size after
#'   intersecting with `background` (defaults `3L` and `500L`).
#' @param min_overlap Minimum overlapping genes required to report a
#'   `(module, term)` test row (default `1L`).
#' @param padj_method Multiple-testing adjustment method passed to
#'   [stats::p.adjust()] (default `"BH"`).
#' @return An S3 object of class `"gensbm_enrichment"` containing `table` (sorted
#'   by `padj`, `pvalue`, and descending `fold_enrichment`), `universe_size`,
#'   `n_modules`, `n_sets`, and `padj_method`.
#' @export
#' @examples
#' data(example_expression)
#' net <- fit_expression_network(
#'   example_expression$expr,
#'   col_data = example_expression$col_data,
#'   design = ~ batch + condition,
#'   method = "pcor_shrink",
#'   density = 0.025
#' )
#' enr <- enrich_modules(net, example_expression$gene_sets)
#' enr
enrich_modules <- function(network,
                           gene_sets,
                           blocks = NULL,
                           level = 0L,
                           background = NULL,
                           min_set_size = 3L,
                           max_set_size = 500L,
                           min_overlap = 1L,
                           padj_method = "BH") {
  min_set_size <- max(1L, as.integer(min_set_size))
  max_set_size <- max(min_set_size, as.integer(max_set_size))
  min_overlap <- max(1L, as.integer(min_overlap))

  if (inherits(network, "gensbm_network") ||
      inherits(network, "gensbm_layered_network")) {
    genes <- network$genes
    b_vec <- if (is.null(blocks)) {
      .resolve_block_vector(network, level = level)
    } else {
      .resolve_block_vector(blocks, level = level)
    }
  } else if (!is.null(names(network)) && is.null(blocks)) {
    genes <- names(network)
    b_vec <- as.integer(factor(network))
  } else if (is.character(network) && !is.null(blocks)) {
    genes <- network
    b_vec <- .resolve_block_vector(blocks, level = level)
  } else {
    stop("network must be a gensbm_network, gensbm_layered_network, named block vector, or gene vector with blocks",
         call. = FALSE)
  }

  if (length(b_vec) != length(genes)) {
    stop("blocks length must match number of network genes", call. = FALSE)
  }

  universe <- if (is.null(background)) unique(genes) else unique(as.character(background))
  universe <- universe[!is.na(universe) & nzchar(universe)]
  in_u <- genes %in% universe
  genes_u <- genes[in_u]
  b_u <- b_vec[in_u]
  U <- length(universe)

  gs <- .normalize_gene_sets(gene_sets, universe, min_set_size, max_set_size)
  mod_ids <- sort(unique(b_u))

  empty_tbl <- data.frame(
    block = integer(0), module = character(0), term = character(0),
    overlap = integer(0), module_size = integer(0), set_size = integer(0),
    universe_size = integer(0), fold_enrichment = numeric(0),
    pvalue = numeric(0), padj = numeric(0), padj_global = numeric(0),
    genes = character(0), stringsAsFactors = FALSE
  )

  if (length(gs) == 0L || length(mod_ids) == 0L || U == 0L) {
    return(structure(
      list(table = empty_tbl, universe_size = U, n_modules = length(mod_ids),
           n_sets = length(gs), padj_method = padj_method),
      class = "gensbm_enrichment"
    ))
  }

  rows <- list()
  for (b in mod_ids) {
    mod_genes <- unique(genes_u[b_u == b])
    k <- length(mod_genes)
    mod_rows <- vector("list", length(gs))
    keep_cnt <- 0L
    for (j in seq_along(gs)) {
      hits <- intersect(mod_genes, gs[[j]])
      q <- length(hits)
      if (q < min_overlap) next
      K <- length(gs[[j]])
      pval <- stats::phyper(q - 1L, m = K, n = U - K, k = k, lower.tail = FALSE)
      fe <- (q / k) / (K / U)
      keep_cnt <- keep_cnt + 1L
      mod_rows[[keep_cnt]] <- data.frame(
        block = as.integer(b),
        module = paste0("M", b),
        term = names(gs)[j],
        overlap = as.integer(q),
        module_size = as.integer(k),
        set_size = as.integer(K),
        universe_size = as.integer(U),
        fold_enrichment = fe,
        pvalue = pval,
        padj = NA_real_,
        padj_global = NA_real_,
        genes = paste(hits, collapse = ","),
        stringsAsFactors = FALSE
      )
    }
    if (keep_cnt > 0L) {
      mdf <- do.call(rbind, mod_rows[seq_len(keep_cnt)])
      mdf$padj <- stats::p.adjust(mdf$pvalue, method = padj_method)
      rows[[length(rows) + 1L]] <- mdf
    }
  }

  if (length(rows) == 0L) {
    return(structure(
      list(table = empty_tbl, universe_size = U, n_modules = length(mod_ids),
           n_sets = length(gs), padj_method = padj_method),
      class = "gensbm_enrichment"
    ))
  }

  tbl <- do.call(rbind, rows)
  tbl$padj_global <- stats::p.adjust(tbl$pvalue, method = padj_method)
  tbl <- tbl[order(tbl$padj, tbl$pvalue, -tbl$fold_enrichment), , drop = FALSE]
  rownames(tbl) <- NULL

  structure(
    list(
      table = tbl,
      universe_size = U,
      n_modules = length(mod_ids),
      n_sets = length(gs),
      padj_method = padj_method
    ),
    class = "gensbm_enrichment"
  )
}

#' @noRd
#' @export
print.gensbm_enrichment <- function(x, ...) {
  n_sig <- sum(x$table$padj <= 0.05)
  cat(sprintf(
    "<gensbm_enrichment: %d tested pairs across %d modules & %d gene sets (universe = %d, %d with padj <= 0.05)>\n",
    nrow(x$table), x$n_modules, x$n_sets, x$universe_size, n_sig
  ))
  if (nrow(x$table) > 0L) {
    cols <- c("module", "term", "overlap", "module_size", "set_size",
              "fold_enrichment", "pvalue", "padj")
    out <- utils::head(x$table[, cols, drop = FALSE], 8L)
    out$fold_enrichment <- round(out$fold_enrichment, 2)
    out$pvalue <- signif(out$pvalue, 3)
    out$padj <- signif(out$padj, 3)
    print(out, row.names = FALSE)
  }
  invisible(x)
}

#' Plot gene-set enrichment results across modules
#'
#' @param enrichment A `"gensbm_enrichment"` object from [enrich_modules()].
#' @param top_n Maximum number of top enriched module-term pairs to display
#'   (default `12L`).
#' @param max_padj Optional BH-adjusted p-value filter (falls back to top `top_n`
#'   by `pvalue` when zero pairs meet `max_padj`).
#' @param title Plot title.
#' @return A `ggplot2` object.
#' @export
#' @examples
#' data(example_expression)
#' net <- fit_expression_network(
#'   example_expression$expr,
#'   col_data = example_expression$col_data,
#'   design = ~ batch + condition,
#'   method = "pcor_shrink",
#'   density = 0.025
#' )
#' enr <- enrich_modules(net, example_expression$gene_sets)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_enrichment(enr)
#' }
plot_enrichment <- function(enrichment,
                            top_n = 12L,
                            max_padj = 0.25,
                            title = "Module Gene-Set Enrichment") {
  if (!inherits(enrichment, "gensbm_enrichment")) {
    stop("enrichment must be a gensbm_enrichment object from enrich_modules()",
         call. = FALSE)
  }
  .require_ggplot2("plot_enrichment")

  tbl <- enrichment$table
  if (nrow(tbl) == 0L) {
    stop("enrichment contains no module-term overlaps to plot", call. = FALSE)
  }
  sub <- tbl[tbl$padj <= max_padj, , drop = FALSE]
  if (nrow(sub) == 0L) sub <- tbl
  sub <- utils::head(sub, max(1L, as.integer(top_n)))
  sub$pair_label <- paste0(sub$module, ": ", sub$term)
  sub$pair_label <- factor(sub$pair_label, levels = rev(unique(sub$pair_label)))
  sub$neg_log10_padj <- -log10(pmax(sub$padj, 1e-300))

  fold_enrichment <- pair_label <- overlap <- neg_log10_padj <- NULL
  ggplot2::ggplot(
    sub,
    ggplot2::aes(x = fold_enrichment, y = pair_label,
                 size = overlap, colour = neg_log10_padj)
  ) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::scale_colour_gradient(low = "#60A5FA", high = "#DC2626",
                                   name = expression(-log[10](padj))) +
    ggplot2::scale_size_continuous(range = c(3, 8), name = "Overlap") +
    ggplot2::labs(title = title, x = "Fold enrichment", y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}

#' @rdname plot_enrichment
#' @method plot gensbm_enrichment
#' @param x A `"gensbm_enrichment"` object.
#' @param ... Additional arguments forwarded to [plot_enrichment()].
#' @export
plot.gensbm_enrichment <- function(x, ...) {
  plot_enrichment(x, ...)
}
