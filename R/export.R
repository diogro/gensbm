# Tidy data.frame conversions and Cytoscape TSV / GraphML exporters.

#' Tables of genes, edges or modules from a fit
#'
#' Returns a data frame of genes, edges or modules from a network fit
#' (`"gensbm_network"`, `"gensbm_layered_network"`) or a functional modules
#' fit (`"gensbm_functional_modules"`). Functional modules have no edges; for
#' them `level = 0L` gives the modules, with their coherence and modularity
#' per condition in a layered fit, and `level = 1L` the programs.
#'
#' @param x A `"gensbm_network"`, `"gensbm_layered_network"` or
#'   `"gensbm_functional_modules"` object.
#' @param what Which table: `"genes"` (default), `"edges"`, or
#'   `"modules"`.
#' @param level Hierarchy level (`0L` = finest).
#' @param ... Further arguments passed to methods.
#' @return A `data.frame`.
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
#' head(as_data_frame(net, "genes"))
#' head(as_data_frame(net, "modules"))
as_data_frame <- function(x, what = c("genes", "edges", "modules"), level = 0L, ...) {
  UseMethod("as_data_frame")
}

.build_tidy_network_tables <- function(x, what = c("genes", "edges", "modules"), level = 0L) {
  what <- match.arg(what)
  b_vec <- .resolve_block_vector(x, level = level)
  N <- length(b_vec)

  if (what == "genes") {
    k_in_vec <- .gene_k_in(x, level = level)
    if (inherits(x, "gensbm_network")) {
      hg <- hub_genes(x, level = level)
      ord <- match(x$genes, hg$gene)
      df <- hg[ord, , drop = FALSE]
    } else {
      ed <- if (nrow(x$edges) > 0L) {
        x$edges[, intersect(c("from", "to", "weight"), names(x$edges)), drop = FALSE]
      } else {
        data.frame(from = integer(0), to = integer(0), weight = numeric(0))
      }
      hg <- hub_genes(ed, blocks = b_vec)
      ord <- match(paste0("G", seq_len(N)), hg$gene)
      df <- hg[ord, , drop = FALSE]
      df$gene <- x$genes
    }
    if (!is.null(x$blocks_l1)) {
      df$block_l1 <- as.integer(x$blocks_l1)
    }
    rownames(df) <- NULL
    return(df)
  }

  if (what == "edges") {
    ed <- x$edges
    if (is.null(ed) || nrow(ed) == 0L) {
      return(data.frame(
        from = integer(0), to = integer(0),
        from_gene = character(0), to_gene = character(0),
        weight = numeric(0), same_block = logical(0),
        stringsAsFactors = FALSE
      ))
    }
    ed$same_block <- b_vec[as.integer(ed$from)] == b_vec[as.integer(ed$to)]
    rownames(ed) <- NULL
    return(ed)
  }

  # what == "modules"
  tab <- table(b_vec)
  mods <- sort(as.integer(names(tab)))
  ed_sum <- .network_edges_summary(x)
  k_in_vec <- .gene_k_in(x, level = level)

  pve_vec <- NULL
  if (inherits(x, "gensbm_network") && !is.null(x$eigengenes$pve)) {
    pve_vec <- x$eigengenes$pve
  }

  rows <- vector("list", length(mods))
  for (i in seq_along(mods)) {
    b <- mods[i]
    idx_b <- which(b_vec == b)
    n_b <- length(idx_b)
    top_g <- if (n_b > 0L) x$genes[idx_b[which.max(k_in_vec[idx_b])]] else NA_character_

    if (nrow(ed_sum) > 0L) {
      bu <- b_vec[ed_sum$from]
      bv <- b_vec[ed_sum$to]
      n_in <- sum((bu == b) & (bv == b))
      n_inc <- sum((bu == b) | (bv == b))
    } else {
      n_in <- 0L
      n_inc <- 0L
    }

    me_nm <- paste0("ME", b)
    pve_b <- if (!is.null(pve_vec) && (me_nm %in% names(pve_vec))) {
      unname(pve_vec[[me_nm]])
    } else {
      NA_real_
    }
    rows[[i]] <- data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size = as.integer(n_b),
      edges_in = as.integer(n_in),
      edges_incident = as.integer(n_inc),
      assortativity = if (n_inc > 0L) n_in / n_inc else 1,
      top_hub = top_g,
      pve = pve_b,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  df
}

#' @rdname as_data_frame
#' @method as_data_frame gensbm_network
#' @export
as_data_frame.gensbm_network <- function(x, what = c("genes", "edges", "modules"),
                                         level = 0L, ...) {
  .build_tidy_network_tables(x, what = match.arg(what), level = level)
}

#' @rdname as_data_frame
#' @method as_data_frame gensbm_layered_network
#' @export
as_data_frame.gensbm_layered_network <- function(x, what = c("genes", "edges", "modules"),
                                                 level = 0L, ...) {
  .build_tidy_network_tables(x, what = match.arg(what), level = level)
}

.xml_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&apos;", x, fixed = TRUE)
  x
}

#' Export a co-expression network to Cytoscape (TSV or GraphML)
#'
#' Writes node and edge tables (`format = "tsv"`) or a valid GraphML XML file
#' (`format = "graphml"`) ready for direct import into Cytoscape or igraph.
#'
#' @param network A `"gensbm_network"` or `"gensbm_layered_network"` object.
#' @param file_prefix Output file prefix (including directory). For `"tsv"`,
#'   creates `<file_prefix>_nodes.tsv` and `<file_prefix>_edges.tsv`; for
#'   `"graphml"`, creates `<file_prefix>.graphml`.
#' @param format Output format: `"tsv"` (default) or `"graphml"`.
#' @param level Hierarchy level (`0L` = finest) for module labels.
#' @return Character vector of written file path(s), invisibly.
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
#' pref <- tempfile("gensbm_export_")
#' export_cytoscape(net, pref, format = "graphml")
export_cytoscape <- function(network, file_prefix,
                             format = c("tsv", "graphml"),
                             level = 0L) {
  .assert_gensbm_network_obj(network)
  format <- match.arg(format)
  if (!is.character(file_prefix) || length(file_prefix) != 1L || !nzchar(file_prefix)) {
    stop("file_prefix must be a non-empty character path", call. = FALSE)
  }
  dir.create(dirname(file_prefix), recursive = TRUE, showWarnings = FALSE)

  nodes <- as_data_frame(network, what = "genes", level = level)
  edges <- as_data_frame(network, what = "edges", level = level)

  if (format == "tsv") {
    node_path <- paste0(file_prefix, "_nodes.tsv")
    edge_path <- paste0(file_prefix, "_edges.tsv")
    utils::write.table(nodes, file = node_path, sep = "\t", quote = FALSE,
                       row.names = FALSE)
    utils::write.table(edges, file = edge_path, sep = "\t", quote = FALSE,
                       row.names = FALSE)
    return(invisible(c(nodes = node_path, edges = edge_path)))
  }

  gml_path <- if (grepl("\\.graphml$", file_prefix, ignore.case = TRUE)) {
    file_prefix
  } else {
    paste0(file_prefix, ".graphml")
  }

  lines <- c(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>",
    "<graphml xmlns=\"http://graphml.graphdrawing.org/xmlns\">",
    "  <key id=\"v_gene\" for=\"node\" attr.name=\"gene\" attr.type=\"string\"/>",
    "  <key id=\"v_block\" for=\"node\" attr.name=\"block\" attr.type=\"int\"/>",
    "  <key id=\"v_kin\" for=\"node\" attr.name=\"k_in\" attr.type=\"double\"/>",
    "  <key id=\"v_ktot\" for=\"node\" attr.name=\"k_total\" attr.type=\"double\"/>",
    "  <key id=\"v_degin\" for=\"node\" attr.name=\"deg_in\" attr.type=\"int\"/>",
    "  <key id=\"e_weight\" for=\"edge\" attr.name=\"weight\" attr.type=\"double\"/>",
    "  <key id=\"e_same\" for=\"edge\" attr.name=\"same_block\" attr.type=\"boolean\"/>",
    "  <key id=\"e_sign\" for=\"edge\" attr.name=\"sign\" attr.type=\"string\"/>",
    "  <graph id=\"gensbm\" edgedefault=\"undirected\">"
  )

  node_ids <- .xml_escape(nodes$gene)
  node_xml <- sprintf(
    "    <node id=\"%s\"><data key=\"v_gene\">%s</data><data key=\"v_block\">%d</data><data key=\"v_kin\">%.6g</data><data key=\"v_ktot\">%.6g</data><data key=\"v_degin\">%d</data></node>",
    node_ids, node_ids, as.integer(nodes$block),
    nodes$k_in, nodes$k_total, as.integer(nodes$deg_in)
  )

  edge_xml <- character(0)
  if (nrow(edges) > 0L) {
    src <- .xml_escape(edges$from_gene)
    tgt <- .xml_escape(edges$to_gene)
    w_val <- if ("weight" %in% names(edges)) as.numeric(edges$weight) else rep(1, nrow(edges))
    sb_txt <- ifelse(isTRUE_vec(edges$same_block), "true", "false")
    sg_txt <- ifelse(w_val >= 0, "positive", "negative")
    edge_xml <- sprintf(
      "    <edge id=\"e%d\" source=\"%s\" target=\"%s\"><data key=\"e_weight\">%.6g</data><data key=\"e_same\">%s</data><data key=\"e_sign\">%s</data></edge>",
      seq_len(nrow(edges)), src, tgt, w_val, sb_txt, sg_txt
    )
  }

  writeLines(c(lines, node_xml, edge_xml, "  </graph>", "</graphml>"),
             con = gml_path, useBytes = TRUE)
  invisible(c(graphml = gml_path))
}
