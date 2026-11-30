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

  all_set_genes <- unique(as.character(unlist(gs_list, use.names = FALSE)))
  frac_in <- if (length(all_set_genes) > 0L) mean(all_set_genes %in% universe) else 1
  if (length(all_set_genes) > 0L && frac_in < 0.05) {
    warning(sprintf(
      "Only %.1f%% of gene-set genes are in the universe (e.g. set gene '%s' vs network gene '%s'); check that both use the same identifiers (Ensembl vs symbol, versioned Ensembl IDs).",
      100 * frac_in, all_set_genes[1L], universe[1L]
    ), call. = FALSE)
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

#' Gene-set enrichment of modules
#'
#' Tests every module for over-representation of each gene set (pathways, GO
#' terms, regulons) with a hypergeometric test (`stats::phyper()`). The
#' background is the set of genes in the network, not the genome.
#'
#' @param network A `"gensbm_network"`, `"gensbm_layered_network"`,
#'   `"gensbm_functional_modules"` ([fit_functional_modules()]), named block
#'   vector (names = gene IDs), or character vector of genes (when `blocks` is
#'   provided). For functional modules, only genes in a reported group are
#'   tested, against every fitted gene as the background, and module labels
#'   keep their ids.
#' @param gene_sets Either a named list of character vectors (pathway -> genes)
#'   or a 2-column `data.frame` in `TERM2GENE` format (column 1 = term, column 2
#'   = gene), compatible with `clusterProfiler` term tables. The function has
#'   no built-in terms and is not tied to a species; [go_gene_sets()] builds
#'   Gene Ontology sets for any species with an annotation package.
#' @param blocks Optional integer block vector or `rgraphtool` state when
#'   `network` is a character vector of genes (or overriding modules in
#'   `network`).
#' @param level Hierarchy level (`0L` = finest) when extracting blocks from
#'   `network`. For functional modules, `0L` tests modules and `1L` programs.
#' @param background Optional character vector defining the background universe;
#'   defaults to `network$genes` (the exact genes entering network inference),
#'   or every fitted gene for functional modules.
#' @param min_set_size,max_set_size Minimum and maximum gene-set size after
#'   intersecting with `background` (defaults `3L` and `500L`).
#' @param min_overlap Minimum overlapping genes required to report a
#'   `(module, term)` test row (default `1L`). Filtering happens after
#'   multiple-testing adjustment, so it does not shrink the family.
#' @param padj_method Multiple-testing adjustment passed to
#'   [stats::p.adjust()] (default `"BH"`).
#' @return An object of class `"gensbm_enrichment"` containing `table` (sorted
#'   by `padj`, `pvalue`, and descending `fold_enrichment`), `universe_size`,
#'   `n_modules`, `n_sets`, `n_tests`, and `padj_method`. `padj` adjusts over
#'   every (module, gene set) pair that passes the set-size filters, including
#'   pairs with no overlap; `padj_module` adjusts within each module.
#'   `padj_global` is kept as an alias of `padj`.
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

  if (inherits(network, "gensbm_functional_modules")) {
    if (!is.null(blocks)) {
      stop("blocks cannot be combined with functional modules; use level", call. = FALSE)
    }
    col <- if (level == 0L) "module" else paste0("level", level + 1L)
    if (!col %in% names(network$genes)) {
      stop(sprintf("level %d is not in the fit (%d levels)", level, length(network$levels)),
           call. = FALSE)
    }
    lab <- network$genes[[col]]
    if (is.null(background)) background <- network$genes$gene
    genes <- network$genes$gene[!is.na(lab)]
    b_vec <- as.integer(lab[!is.na(lab)])
  } else if (inherits(network, "gensbm_network") ||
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
    stop("network must be a gensbm_network, gensbm_layered_network, gensbm_functional_modules, named block vector, or gene vector with blocks",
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
    pvalue = numeric(0), padj = numeric(0), padj_module = numeric(0),
    padj_global = numeric(0),
    genes = character(0), stringsAsFactors = FALSE
  )

  if (length(gs) == 0L || length(mod_ids) == 0L || U == 0L) {
    return(structure(
      list(table = empty_tbl, universe_size = U, n_modules = length(mod_ids),
           n_sets = length(gs), padj_method = padj_method),
      class = "gensbm_enrichment"
    ))
  }

  # Overlap counts for every (module, set) pair in one pass per set.
  gu <- !duplicated(genes_u)
  g_mod <- match(b_u[gu], mod_ids)
  g_names <- genes_u[gu]
  n_mod <- length(mod_ids)
  k_vec <- tabulate(g_mod, nbins = n_mod)
  S <- length(gs)
  ov <- matrix(0L, n_mod, S)
  for (j in seq_len(S)) {
    hit_mod <- g_mod[match(gs[[j]], g_names)]
    ov[, j] <- tabulate(hit_mod[!is.na(hit_mod)], nbins = n_mod)
  }
  K_vec <- lengths(gs)
  q <- as.vector(ov)
  kk <- rep(k_vec, times = S)
  KK <- rep(K_vec, each = n_mod)
  pv <- stats::phyper(q - 1L, m = KK, n = U - KK, k = kk, lower.tail = FALSE)
  # The test family is fixed before any result-dependent filtering.
  padj_all <- stats::p.adjust(pv, method = padj_method)
  mod_of <- rep(seq_len(n_mod), times = S)
  padj_mod <- numeric(length(pv))
  for (m in seq_len(n_mod)) {
    sel <- mod_of == m
    padj_mod[sel] <- stats::p.adjust(pv[sel], method = padj_method)
  }

  keep <- q >= max(1L, as.integer(min_overlap))
  if (!any(keep)) {
    return(structure(
      list(table = empty_tbl, universe_size = U, n_modules = n_mod,
           n_sets = S, n_tests = length(pv), padj_method = padj_method),
      class = "gensbm_enrichment"
    ))
  }
  idx <- which(keep)
  set_of <- rep(seq_len(S), each = n_mod)
  hit_genes <- vapply(idx, function(t) {
    m <- mod_of[t]
    paste(intersect(g_names[g_mod == m], gs[[set_of[t]]]), collapse = ",")
  }, character(1))
  tbl <- data.frame(
    block = as.integer(mod_ids[mod_of[idx]]),
    module = paste0("M", mod_ids[mod_of[idx]]),
    term = names(gs)[set_of[idx]],
    overlap = as.integer(q[idx]),
    module_size = as.integer(kk[idx]),
    set_size = as.integer(KK[idx]),
    universe_size = as.integer(U),
    fold_enrichment = (q[idx] / kk[idx]) / (KK[idx] / U),
    pvalue = pv[idx],
    padj = padj_all[idx],
    padj_module = padj_mod[idx],
    padj_global = padj_all[idx],
    genes = hit_genes,
    stringsAsFactors = FALSE
  )
  tbl <- tbl[order(tbl$padj, tbl$pvalue, -tbl$fold_enrichment), , drop = FALSE]
  rownames(tbl) <- NULL

  structure(
    list(
      table = tbl,
      universe_size = U,
      n_modules = n_mod,
      n_sets = S,
      n_tests = length(pv),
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
#' @param engine Plotting engine. `"auto"` (default) uses `ggplot2` when it is
#'   installed and base graphics otherwise; `"ggplot"` and `"base"` force one.
#'   Both draw the same figure.
#' @return A `ggplot2` object, or, with base graphics, the plotted data
#'   invisibly.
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
                            title = "Gene-set enrichment of modules",
                            engine = c("auto", "ggplot", "base")) {
  if (!inherits(enrichment, "gensbm_enrichment")) {
    stop("enrichment must be a gensbm_enrichment object from enrich_modules()",
         call. = FALSE)
  }
  engine <- .plot_engine(engine, "plot_enrichment")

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
  if (engine == "base") {
    n <- nrow(sub)
    lab <- as.character(sub$pair_label)
    cols <- .sequential_cols(low = "#93C5FD", high = "#1E3A8A")
    zl <- base::range(c(0, sub$neg_log10_padj), finite = TRUE)
    if (diff(zl) <= 0) zl <- zl + c(0, 1)
    op <- .base_par(mar = c(4, min(.base_left_margin(lab), 22), 3.2, 1), right = 7.5)
    on.exit(graphics::par(op), add = TRUE)
    .base_window(grDevices::extendrange(c(0, sub$fold_enrichment), f = 0.06), c(0.4, n + 0.6),
                 xlab = "Fold enrichment", grid = "x", yaxt = FALSE)
    graphics::abline(h = seq_len(n), col = "#E5E7EB", lwd = 0.7)
    graphics::axis(2L, at = n:1, labels = lab, tick = FALSE, line = -0.4)
    graphics::points(sub$fold_enrichment, n:1, pch = 21L, col = "#0F172A", lwd = 0.6,
                     bg = .value_cols(sub$neg_log10_padj, cols, zl),
                     cex = .size_cex(sub$overlap, c(1.2, 2.8)))
    .base_titles(title)
    yl <- .base_size_legend(sub$overlap, "Overlap", range = c(1.2, 2.8))
    .base_colourbar(cols, zl, "-log10 adj. p", y = yl, height = 0.3)
    return(invisible(sub))
  }

  fold_enrichment <- pair_label <- overlap <- neg_log10_padj <- NULL
  ggplot2::ggplot(
    sub,
    ggplot2::aes(x = fold_enrichment, y = pair_label,
                 size = overlap, colour = neg_log10_padj)
  ) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::scale_colour_gradient(low = "#93C5FD", high = "#1E3A8A",
                                   name = "-log10 adj. p") +
    ggplot2::scale_size_continuous(range = c(3, 8), name = "Overlap") +
    ggplot2::labs(title = title, x = "Fold enrichment", y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title.position = "plot")
}

#' @rdname plot_enrichment
#' @method plot gensbm_enrichment
#' @param x A `"gensbm_enrichment"` object.
#' @param ... Further arguments passed to [plot_enrichment()].
#' @export
plot.gensbm_enrichment <- function(x, ...) {
  plot_enrichment(x, ...)
}

# Term -> genes list from a (gene, GO id, ontology) table. `term_names` maps
# GO ids to descriptions, or is NULL to keep the bare ids.
.go_table_to_sets <- function(gene, go_id, ontology_of, ontology, term_names = NULL) {
  ok <- !is.na(gene) & !is.na(go_id) & (ontology_of %in% ontology)
  gene <- as.character(gene[ok])
  go_id <- as.character(go_id[ok])
  dup <- duplicated(paste(go_id, gene, sep = "\r"))
  sets <- split(gene[!dup], go_id[!dup])
  if (!is.null(term_names)) {
    nm <- term_names[names(sets)]
    names(sets) <- ifelse(is.na(nm), names(sets), paste(names(sets), nm))
  }
  sets
}

#' Gene Ontology gene sets for any species with an annotation package
#'
#' Builds the `gene_sets` input of [enrich_modules()] from a Bioconductor
#' organism annotation package (`org.Hs.eg.db` for human, `org.Mm.eg.db` for
#' mouse, `org.Dm.eg.db` for Drosophila, and so on). [enrich_modules()] itself
#' has no built-in terms and is not tied to a species: any term-to-gene table
#' works, and this helper makes one from GO.
#'
#' @param genes Gene identifiers to annotate, usually `rownames(expr)`, a
#'   `"gensbm_network"`, or a `"gensbm_functional_modules"` fit (their genes
#'   are used).
#' @param org_db An `OrgDb` object, or the name of its package, such as
#'   `"org.Dm.eg.db"`. The package must be installed.
#' @param keytype The kind of identifier in `genes`, one of
#'   `AnnotationDbi::keytypes(org_db)` (for example `"SYMBOL"`, `"ENSEMBL"`,
#'   `"FLYBASE"`). With `NULL` (default) the keytype matching most of `genes`
#'   is used, and a message says which.
#' @param ontology GO branches to keep: any of `"BP"` (biological process, the
#'   default), `"MF"` (molecular function) and `"CC"` (cellular component).
#' @param ancestors If `TRUE` (default), a gene annotated to a term also
#'   belongs to every ancestor of that term, as is usual for enrichment. If
#'   `FALSE`, only direct annotations are used.
#' @param term_names If `TRUE` (default), sets are named by GO id and
#'   description (`"GO:0006412 translation"`), which needs the `GO.db`
#'   package. If `FALSE`, by GO id only.
#' @return A named list of character vectors (term -> genes), with only the
#'   genes in `genes`. Set sizes are filtered later, by the `min_set_size` and
#'   `max_set_size` arguments of [enrich_modules()].
#' @details
#' Identifiers with a version suffix (`ENSG00000141510.17`) do not match an
#' annotation package; strip the suffix first. Gene sets from other sources
#' (pathway databases, `msigdbr`, a GMT file) can be passed to
#' [enrich_modules()] directly, as a named list or a two-column term/gene
#' data frame.
#' @export
#' @examples
#' \dontrun{
#' # Drosophila, with FlyBase gene ids as row names
#' sets <- go_gene_sets(rownames(expr), "org.Dm.eg.db")
#' fm <- fit_functional_modules(expr)
#' enrich_modules(fm, sets, max_set_size = 300L)
#' }
go_gene_sets <- function(genes, org_db, keytype = NULL,
                         ontology = "BP", ancestors = TRUE, term_names = TRUE) {
  if (inherits(genes, "gensbm_functional_modules")) {
    genes <- genes$genes$gene
  } else if (inherits(genes, "gensbm_network") || inherits(genes, "gensbm_layered_network")) {
    genes <- genes$genes
  }
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0L) stop("genes is empty", call. = FALSE)
  ontology <- match.arg(ontology, c("BP", "MF", "CC"), several.ok = TRUE)

  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("go_gene_sets() needs the AnnotationDbi package (Bioconductor)", call. = FALSE)
  }
  if (is.character(org_db)) {
    if (length(org_db) != 1L || !requireNamespace(org_db, quietly = TRUE)) {
      stop(sprintf("annotation package '%s' is not installed; install it with BiocManager::install()",
                   paste(org_db, collapse = ", ")), call. = FALSE)
    }
    org_db <- getExportedValue(org_db, org_db)
  }
  if (!inherits(org_db, "OrgDb")) {
    stop("org_db must be an OrgDb object or the name of its package", call. = FALSE)
  }
  if (isTRUE(term_names) && !requireNamespace("GO.db", quietly = TRUE)) {
    stop("term_names = TRUE needs the GO.db package; install it or use term_names = FALSE",
         call. = FALSE)
  }

  types <- AnnotationDbi::keytypes(org_db)
  if (is.null(keytype)) {
    skip <- c("GO", "GOALL", "ONTOLOGY", "ONTOLOGYALL", "EVIDENCE", "EVIDENCEALL", "PATH",
              "PMID", "GENENAME", "ENZYME", "PFAM", "PROSITE", "IPI", "OMIM", "MAP", "GENETYPE")
    cand <- setdiff(types, skip)
    hit <- vapply(cand, function(kt) {
      mean(genes %in% AnnotationDbi::keys(org_db, keytype = kt))
    }, numeric(1))
    if (max(hit) < 0.05) {
      stop(sprintf(paste0("fewer than 5%% of genes match any identifier type of the annotation ",
                          "package (e.g. '%s'); check the species and strip version suffixes"),
                   genes[1L]), call. = FALSE)
    }
    # An alias can name several genes, so ALIAS is used only when it matches
    # clearly more genes than the best primary identifier does.
    primary <- hit[names(hit) != "ALIAS"]
    best <- if (length(primary) > 0L && max(primary) >= max(hit) - 0.10) {
      names(primary)[which.max(primary)]
    } else {
      names(hit)[which.max(hit)]
    }
    keytype <- best
    message(sprintf("go_gene_sets: using keytype \"%s\" (%.0f%% of genes match)",
                    keytype, 100 * hit[[best]]))
  } else if (!keytype %in% types) {
    stop(sprintf("keytype '%s' is not in the annotation package; available: %s",
                 keytype, paste(types, collapse = ", ")), call. = FALSE)
  }

  known <- genes[genes %in% AnnotationDbi::keys(org_db, keytype = keytype)]
  if (length(known) == 0L) {
    stop(sprintf("no gene matches keytype '%s' (e.g. '%s')", keytype, genes[1L]), call. = FALSE)
  }
  go_col <- if (isTRUE(ancestors)) "GOALL" else "GO"
  ont_col <- if (isTRUE(ancestors)) "ONTOLOGYALL" else "ONTOLOGY"
  tab <- suppressMessages(AnnotationDbi::select(org_db, keys = known, keytype = keytype,
                                                columns = c(go_col, ont_col)))
  nm <- NULL
  if (isTRUE(term_names)) {
    ids <- unique(stats::na.omit(tab[[go_col]]))
    tt <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = ids, keytype = "GOID",
                                                 columns = "TERM"))
    nm <- stats::setNames(tt$TERM, tt$GOID)
  }
  sets <- .go_table_to_sets(tab[[keytype]], tab[[go_col]], tab[[ont_col]], ontology, nm)
  if (length(sets) == 0L) {
    stop("no GO annotation found for these genes in the chosen ontology", call. = FALSE)
  }
  sets
}
