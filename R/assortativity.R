# Per-block assortativity metrics and visualizations for SBM and arbitrary partitions.

.resolve_partition_labels <- function(blocks, N, level = 0L) {
  if (inherits(blocks, "rgraphtool_modularity_state")) {
    raw <- as.integer(blocks$blocks)
  } else if (inherits(blocks, "gensbm_network") ||
             inherits(blocks, "gensbm_layered_network") ||
             inherits(blocks, "rgraphtool_dynamics_reconstruction") ||
             rgraphtool::is_block_state(blocks)) {
    raw <- .resolve_block_vector(blocks, level = level)
  } else {
    raw <- blocks
  }

  if (length(raw) != N) {
    stop(sprintf("blocks must have length %d matching the number of vertices", N),
         call. = FALSE)
  }
  if (anyNA(raw)) {
    stop("blocks must not contain missing (NA) values", call. = FALSE)
  }

  if (is.factor(raw)) {
    present <- levels(raw)[levels(raw) %in% as.character(raw)]
    chr <- as.character(raw)
    index <- match(chr, present)
    return(list(
      index = as.integer(index),
      block = seq_along(present),
      module = as.character(present)
    ))
  }

  if (is.character(raw)) {
    lvls <- sort(unique(raw))
    index <- match(raw, lvls)
    return(list(
      index = as.integer(index),
      block = seq_along(lvls),
      module = as.character(lvls)
    ))
  }

  if (is.numeric(raw) || is.integer(raw)) {
    if (any(!is.finite(raw)) || any(raw != floor(raw))) {
      stop("numeric blocks must contain finite integer labels", call. = FALSE)
    }
    raw_int <- as.integer(raw)
    u <- sort(unique(raw_int))
    index <- match(raw_int, u)
    return(list(
      index = as.integer(index),
      block = as.integer(u),
      module = paste0("M", u)
    ))
  }

  stop("blocks must be an integer, factor, character vector, or block state",
       call. = FALSE)
}

.extract_assortativity_input <- function(network,
                                         blocks = NULL,
                                         level = 0L,
                                         layer = NULL,
                                         weighted = FALSE,
                                         weights = NULL) {
  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) {
    stop("weighted must be TRUE or FALSE", call. = FALSE)
  }

  g <- NULL
  ed_df <- NULL
  from <- integer(0)
  to <- integer(0)
  w_default <- NULL
  layer_used <- NULL
  directed <- FALSE

  is_rgt_state <- rgraphtool::is_block_state(network) ||
    inherits(network, "rgraphtool_dynamics_reconstruction")

  if (inherits(network, "gensbm_network")) {
    g <- network$graph
    N <- as.integer(network$n_genes)
    directed <- isTRUE(g$directed)
    part <- .resolve_partition_labels(if (is.null(blocks)) network else blocks, N, level = level)
    ed_df <- network$edges
    if (!is.null(ed_df) && nrow(ed_df) > 0L) {
      from <- as.integer(ed_df$from)
      to <- as.integer(ed_df$to)
      if ("weight" %in% names(ed_df)) {
        w_default <- as.numeric(ed_df$weight)
      }
    }
  } else if (inherits(network, "gensbm_layered_network") ||
             inherits(network, "gensbm_layered_graph")) {
    if (inherits(network, "gensbm_layered_graph") && is.null(blocks)) {
      stop("blocks must be supplied when network is a gensbm_layered_graph", call. = FALSE)
    }
    g <- network$graph
    N <- as.integer(network$n_genes)
    directed <- isTRUE(g$directed)
    part <- .resolve_partition_labels(if (is.null(blocks)) network else blocks, N, level = level)
    ed_df <- network$edges
    if (!is.null(layer)) {
      if (is.numeric(layer) && length(layer) == 1L && is.finite(layer)) {
        li <- as.integer(layer)
        if (li < 1L || li > length(network$layer_names)) {
          stop(sprintf("layer index must be between 1 and %d", length(network$layer_names)),
               call. = FALSE)
        }
        layer_used <- network$layer_names[li]
      } else if (is.character(layer) && length(layer) == 1L &&
                 layer %in% network$layer_names) {
        layer_used <- layer
      } else {
        stop(sprintf("layer must be one of: %s",
                     paste(network$layer_names, collapse = ", ")),
             call. = FALSE)
      }
      if (!is.null(ed_df) && nrow(ed_df) > 0L) {
        ed_df <- ed_df[ed_df$layer == layer_used, , drop = FALSE]
      }
    }
    if (!is.null(ed_df) && nrow(ed_df) > 0L) {
      from <- as.integer(ed_df$from)
      to <- as.integer(ed_df$to)
      if ("weight" %in% names(ed_df)) {
        w_default <- as.numeric(ed_df$weight)
      } else if ("z_pcor" %in% names(ed_df)) {
        w_default <- as.numeric(ed_df$z_pcor)
      }
    }
  } else if (is_rgt_state) {
    g <- network$graph
    N <- as.integer(rgraphtool::graph_num_vertices(g))
    directed <- isTRUE(g$directed)
    part <- .resolve_partition_labels(if (is.null(blocks)) network else blocks, N, level = level)
    el <- as.matrix(rgraphtool::graph_edges(g))
    if (nrow(el) > 0L) {
      from <- as.integer(el[, 1L])
      to <- as.integer(el[, 2L])
    }
    if (!is.null(network$weights)) {
      w_cand <- network$weights
      w_default <- if (is.matrix(w_cand)) as.numeric(w_cand[, 1L]) else as.numeric(w_cand)
    } else {
      ep <- rgraphtool::graph_edge_properties(g)
      if ("weight" %in% ep) {
        w_default <- as.numeric(rgraphtool::graph_edge_property(g, "weight"))
      } else if ("z_pcor" %in% ep) {
        w_default <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
      }
    }
  } else if (inherits(network, "rgraphtool_graph")) {
    if (is.null(blocks)) {
      stop("blocks must be supplied when network is an rgraphtool_graph", call. = FALSE)
    }
    g <- network
    N <- as.integer(rgraphtool::graph_num_vertices(g))
    directed <- isTRUE(g$directed)
    part <- .resolve_partition_labels(blocks, N, level = level)
    el <- as.matrix(rgraphtool::graph_edges(g))
    if (nrow(el) > 0L) {
      from <- as.integer(el[, 1L])
      to <- as.integer(el[, 2L])
    }
    ep <- rgraphtool::graph_edge_properties(g)
    if ("weight" %in% ep) {
      w_default <- as.numeric(rgraphtool::graph_edge_property(g, "weight"))
    } else if ("z_pcor" %in% ep) {
      w_default <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
    }
  } else if (is.matrix(network) && is.numeric(network) && nrow(network) == ncol(network)) {
    if (is.null(blocks)) {
      stop("blocks must be supplied when network is an adjacency matrix", call. = FALSE)
    }
    N <- as.integer(nrow(network))
    directed <- !isSymmetric(unname(network))
    part <- .resolve_partition_labels(blocks, N, level = level)
    if (directed) {
      rc <- which(is.finite(network) & network != 0, arr.ind = TRUE)
    } else {
      m_up <- network
      m_up[lower.tri(m_up)] <- 0
      rc <- which(is.finite(m_up) & m_up != 0, arr.ind = TRUE)
    }
    if (nrow(rc) > 0L) {
      from <- as.integer(rc[, 1L])
      to <- as.integer(rc[, 2L])
      w_default <- as.numeric(network[rc])
    }
  } else {
    stop(
      "network must be a gensbm_network, gensbm_layered_network, rgraphtool state/graph, or square adjacency matrix",
      call. = FALSE
    )
  }

  E <- length(from)
  use_weights <- isTRUE(weighted) || !is.null(weights)
  w_raw <- NULL

  if (!is.null(weights)) {
    if (is.character(weights) && length(weights) == 1L) {
      if (!is.null(ed_df) && weights %in% names(ed_df)) {
        w_raw <- as.numeric(ed_df[[weights]])
      } else if (!is.null(g) && weights %in% rgraphtool::graph_edge_properties(g) &&
                 is.null(layer_used)) {
        w_raw <- as.numeric(rgraphtool::graph_edge_property(g, weights))
      } else {
        stop(sprintf("Edge weight attribute '%s' not found", weights), call. = FALSE)
      }
    } else if (is.numeric(weights) && length(weights) == E) {
      w_raw <- as.numeric(weights)
    } else {
      stop(sprintf("weights must be an edge property name or a numeric vector of length %d", E),
           call. = FALSE)
    }
  } else if (isTRUE(weighted)) {
    if (!is.null(w_default) && length(w_default) == E) {
      w_raw <- w_default
    } else if (E == 0L) {
      w_raw <- numeric(0)
    } else {
      stop("weighted = TRUE requested, but no default edge weights are available on network",
           call. = FALSE)
    }
  }

  if (use_weights) {
    if (length(w_raw) != E || any(!is.finite(w_raw))) {
      stop("Edge weights must contain finite numeric values matching the edge count",
           call. = FALSE)
    }
    w_mag <- abs(as.numeric(w_raw))
  } else {
    w_mag <- rep(1, E)
  }

  list(
    N = N,
    E = E,
    directed = directed,
    from = from,
    to = to,
    w_mag = w_mag,
    weighted = use_weights,
    part = part,
    layer = layer_used
  )
}

.accumulate_block_counts <- function(idx_b, B, from, to, w_mag, directed) {
  S <- matrix(0, nrow = B, ncol = B)
  edges_in <- integer(B)
  edges_out <- integer(B)
  w_in <- numeric(B)
  w_out <- numeric(B)

  if (length(from) == 0L) {
    return(list(
      S = S,
      edges_in = edges_in,
      edges_out = edges_out,
      w_in = w_in,
      w_out = w_out
    ))
  }

  r <- idx_b[from]
  s <- idx_b[to]
  same <- (r == s)

  if (any(same)) {
    rs_in <- r[same]
    edges_in <- as.integer(tabulate(rs_in, nbins = B))
    agg_in <- rowsum(w_mag[same], rs_in, reorder = FALSE)
    w_in[as.integer(rownames(agg_in))] <- as.numeric(agg_in[, 1L])
  }

  if (any(!same)) {
    r_ne <- r[!same]
    s_ne <- s[!same]
    w_ne <- w_mag[!same]
    out_nodes <- c(r_ne, s_ne)
    edges_out <- as.integer(tabulate(out_nodes, nbins = B))
    agg_out <- rowsum(c(w_ne, w_ne), out_nodes, reorder = FALSE)
    w_out[as.integer(rownames(agg_out))] <- as.numeric(agg_out[, 1L])
  }

  if (directed) {
    flat <- (s - 1L) * B + r
    agg_S <- rowsum(w_mag, flat, reorder = FALSE)
    S[as.integer(rownames(agg_S))] <- as.numeric(agg_S[, 1L])
  } else {
    diag(S) <- 2 * w_in
    if (any(!same)) {
      r_ne <- r[!same]
      s_ne <- s[!same]
      w_ne <- w_mag[!same]
      flat_ne <- c((s_ne - 1L) * B + r_ne, (r_ne - 1L) * B + s_ne)
      agg_S <- rowsum(c(w_ne, w_ne), flat_ne, reorder = FALSE)
      S[as.integer(rownames(agg_S))] <- S[as.integer(rownames(agg_S))] +
        as.numeric(agg_S[, 1L])
    }
  }

  list(
    S = S,
    edges_in = edges_in,
    edges_out = edges_out,
    w_in = w_in,
    w_out = w_out
  )
}

#' Assortativity of each block of a partition
#'
#' Measures how much of each block's edge weight stays inside the block, and
#' tests it against a null model that keeps every vertex's degree (the
#' configuration model). The per-block values add up exactly to the global
#' summaries:
#' \itemize{
#'   \item Global Newman (2003) categorical assortativity \eqn{r_{\text{global}}}
#'     equals the \eqn{a_r (1 - a_r)}-weighted average of the per-block
#'     assortativities \eqn{r_r} (or \eqn{\sum_r q_r / (1 - \sum_r a_r^{\text{out}} a_r^{\text{in}})}
#'     in directed graphs).
#'   \item Total Newman-Girvan modularity \eqn{Q} equals
#'     \eqn{\sum_r \text{modularity\_contrib}_r}.
#' }
#'
#' @param network A `"gensbm_network"`, `"gensbm_layered_network"`,
#'   `"gensbm_layered_graph"`, an `rgraphtool` block state or `"rgraphtool_graph"`,
#'   or a square numeric adjacency matrix.
#' @param blocks Optional partition override (integer, factor, character vector,
#'   `"gensbm_network"`, or `rgraphtool` block state). Required when `network` is
#'   an unpartitioned `"rgraphtool_graph"`, `"gensbm_layered_graph"`, or matrix.
#' @param level Hierarchy level (`0L` = finest) when extracting blocks from a
#'   hierarchical state or `"gensbm_network"`.
#' @param layer Optional layer name or integer index when `network` is a
#'   `"gensbm_layered_network"` or `"gensbm_layered_graph"`. When `NULL`
#'   (default), aggregates across all layers.
#' @param weighted If `TRUE`, weights edges by `abs(weight)` (or
#'   `abs(z_pcor)` for layered graphs when `"weight"` is absent).
#' @param weights Optional edge weight vector of length equal to the number of
#'   edges, or a single character string naming an edge attribute/column.
#'   Overrides `weighted = FALSE` when non-`NULL`.
#' @param min_module_size Minimum block size to retain in the `modules` summary table
#'   (default `1L`). `global` summaries and `B x B` matrices always reflect the
#'   full partition.
#' @param padj_method Multiple-testing adjustment passed to [stats::p.adjust()]
#'   for per-block configuration-model p-values (default `"BH"`).
#' @return An object of class `"gensbm_block_assortativity"` containing:
#' \describe{
#'   \item{modules}{Data frame with per-block metrics: `block`, `module`, `size`,
#'     `edges_in`, `edges_out`, `weight_in`, `weight_out`, `stub_share`,
#'     `stub_fraction`, `edge_fraction`, `conductance`, `assortativity`,
#'     `affinity`, `log2_affinity`, `modularity_contrib`, `expected_edges_in`,
#'     `z_score`, `pvalue`, `padj`, `internal_density`, `external_density`,
#'     and `role` (`"assortative"`, `"disassortative"`, `"neutral"`,
#'     `"isolated"`).}
#'   \item{global}{List summarizing the full partition: `assortativity`,
#'     `modularity`, `fraction_in`, `n_blocks`, `effective_blocks`, `n_nodes`,
#'     `n_edges`, `total_weight`, `directed`, and `weighted`.}
#'   \item{mixing_counts}{\eqn{B \times B} block mixing count/weight matrix
#'     (following the graph-tool convention where undirected diagonal entries
#'     equal \eqn{2 \times \text{weight\_in}}).}
#'   \item{mixing_prop}{\eqn{B \times B} row-normalized transition/mixing
#'     matrix giving the fraction of block \eqn{r}'s outgoing/incident stubs
#'     going to block \eqn{s}.}
#'   \item{affinity_matrix}{\eqn{B \times B} observed-to-expected affinity ratio
#'     matrix \eqn{\omega_{rs} = e_{rs} / (a_r^{\text{out}} a_s^{\text{in}})}.}
#' }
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
#' ba <- block_assortativity(net)
#' ba
block_assortativity <- function(network,
                                blocks = NULL,
                                level = 0L,
                                layer = NULL,
                                weighted = FALSE,
                                weights = NULL,
                                min_module_size = 1L,
                                padj_method = "BH") {
  min_module_size <- max(1L, as.integer(min_module_size))
  inp <- .extract_assortativity_input(
    network = network,
    blocks = blocks,
    level = level,
    layer = layer,
    weighted = weighted,
    weights = weights
  )

  N <- inp$N
  E <- inp$E
  directed <- inp$directed
  part <- inp$part
  idx_b <- part$index
  mod_names <- part$module
  B <- length(mod_names)
  size <- as.integer(tabulate(idx_b, nbins = B))

  acc <- .accumulate_block_counts(idx_b, B, inp$from, inp$to, inp$w_mag, directed)
  S <- acc$S
  dimnames(S) <- list(mod_names, mod_names)
  edges_in <- acc$edges_in
  edges_out <- acc$edges_out
  w_in <- acc$w_in
  w_out <- acc$w_out
  W_tot <- sum(inp$w_mag)

  if (!directed) {
    k_r <- rowSums(S)
    M_tot <- sum(S)
    stub_share <- if (M_tot > 0) k_r / M_tot else rep(0, B)
    stub_fraction <- ifelse(k_r > 0, diag(S) / k_r, NA_real_)
    edge_fraction <- ifelse((w_in + w_out) > 0, w_in / (w_in + w_out), NA_real_)
    conductance <- ifelse(k_r > 0, 1 - stub_fraction, NA_real_)
    modularity_contrib <- if (M_tot > 0) {
      diag(S) / M_tot - stub_share^2
    } else {
      rep(NA_real_, B)
    }
    assort_vec <- ifelse(
      k_r > 0 & (1 - stub_share) > 1e-15,
      (stub_fraction - stub_share) / (1 - stub_share),
      NA_real_
    )
    affinity <- ifelse(
      k_r > 0 & stub_share > 0,
      stub_fraction / stub_share,
      NA_real_
    )

    if (!inp$weighted) {
      expected_in <- if (M_tot >= 2) {
        k_r * (k_r - 1) / (2 * (M_tot - 1))
      } else {
        rep(0, B)
      }
      if (M_tot >= 4) {
        var_in <- (k_r * (k_r - 1) * (M_tot - k_r) * (M_tot - k_r - 1)) /
          (2 * (M_tot - 1)^2 * (M_tot - 3))
        ok_z <- (k_r >= 2) & ((M_tot - k_r) >= 2) & is.finite(var_in) & (var_in > 0)
        z_score <- ifelse(ok_z, (edges_in - expected_in) / sqrt(var_in), NA_real_)
        pvalue <- ifelse(ok_z, 2 * stats::pnorm(-abs(z_score)), NA_real_)
      } else {
        z_score <- rep(NA_real_, B)
        pvalue <- rep(NA_real_, B)
      }
    } else {
      expected_in <- if (M_tot > 0) k_r^2 / (2 * M_tot) else rep(0, B)
      z_score <- rep(NA_real_, B)
      pvalue <- rep(NA_real_, B)
    }

    internal_density <- ifelse(size >= 2L, edges_in / (as.numeric(size) * (size - 1) / 2), NA_real_)
    external_density <- ifelse(
      size >= 1L & (N - size) >= 1L,
      edges_out / (as.numeric(size) * (N - size)),
      NA_real_
    )

    sum_ab <- sum(stub_share^2)
    global_Q <- if (M_tot > 0) sum(modularity_contrib) else 0
    global_r <- if (M_tot > 0 && abs(1 - sum_ab) > 1e-15) global_Q / (1 - sum_ab) else NA_real_
    fraction_in <- if (M_tot > 0) sum(diag(S)) / M_tot else NA_real_

    mixing_prop <- S
    for (i in seq_len(B)) {
      if (k_r[i] > 0) {
        mixing_prop[i, ] <- S[i, ] / k_r[i]
      } else {
        mixing_prop[i, ] <- NA_real_
      }
    }

    denom_mat <- outer(stub_share, stub_share)
    if (M_tot > 0) {
      affinity_matrix <- ifelse(denom_mat > 0, (S / M_tot) / denom_mat, NA_real_)
    } else {
      affinity_matrix <- matrix(NA_real_, nrow = B, ncol = B, dimnames = dimnames(S))
    }
  } else {
    k_out <- rowSums(S)
    k_in <- colSums(S)
    k_tot <- k_out + k_in
    M_dir <- sum(S)
    a_out <- if (M_dir > 0) k_out / M_dir else rep(0, B)
    a_in <- if (M_dir > 0) k_in / M_dir else rep(0, B)
    a_exp <- a_out * a_in
    stub_share <- (a_out + a_in) / 2
    stub_fraction <- ifelse(k_tot > 0, 2 * diag(S) / k_tot, NA_real_)
    edge_fraction <- ifelse((w_in + w_out) > 0, w_in / (w_in + w_out), NA_real_)
    conductance <- ifelse(k_tot > 0, 1 - stub_fraction, NA_real_)
    modularity_contrib <- if (M_dir > 0) {
      diag(S) / M_dir - a_exp
    } else {
      rep(NA_real_, B)
    }
    denom_r <- stub_share - a_exp
    assort_vec <- ifelse(k_tot > 0 & denom_r > 1e-15, modularity_contrib / denom_r, NA_real_)
    affinity <- ifelse(M_dir > 0 & a_exp > 0, (diag(S) / M_dir) / a_exp, NA_real_)

    expected_in <- if (M_dir > 0) M_dir * a_exp else rep(0, B)
    if (!inp$weighted && M_dir >= 2) {
      var_in <- (k_out * k_in * (M_dir - k_out) * (M_dir - k_in)) /
        (M_dir^2 * (M_dir - 1))
      ok_z <- is.finite(var_in) & (var_in > 0)
      z_score <- ifelse(ok_z, (edges_in - expected_in) / sqrt(var_in), NA_real_)
      pvalue <- ifelse(ok_z, 2 * stats::pnorm(-abs(z_score)), NA_real_)
    } else {
      z_score <- rep(NA_real_, B)
      pvalue <- rep(NA_real_, B)
    }

    internal_density <- ifelse(size >= 2L, edges_in / (as.numeric(size) * (size - 1)), NA_real_)
    external_density <- ifelse(
      size >= 1L & (N - size) >= 1L,
      edges_out / (2 * as.numeric(size) * (N - size)),
      NA_real_
    )

    sum_ab <- sum(a_exp)
    global_Q <- if (M_dir > 0) sum(modularity_contrib) else 0
    global_r <- if (M_dir > 0 && abs(1 - sum_ab) > 1e-15) global_Q / (1 - sum_ab) else NA_real_
    fraction_in <- if (M_dir > 0) sum(diag(S)) / M_dir else NA_real_

    mixing_prop <- S
    for (i in seq_len(B)) {
      if (k_out[i] > 0) {
        mixing_prop[i, ] <- S[i, ] / k_out[i]
      } else {
        mixing_prop[i, ] <- NA_real_
      }
    }

    denom_mat <- outer(a_out, a_in)
    if (M_dir > 0) {
      affinity_matrix <- ifelse(denom_mat > 0, (S / M_dir) / denom_mat, NA_real_)
    } else {
      affinity_matrix <- matrix(NA_real_, nrow = B, ncol = B, dimnames = dimnames(S))
    }
  }

  dimnames(mixing_prop) <- dimnames(S)
  dimnames(affinity_matrix) <- dimnames(S)

  log2_affinity <- ifelse(
    is.na(affinity),
    NA_real_,
    ifelse(affinity > 0, log2(affinity), -Inf)
  )
  padj <- stats::p.adjust(pvalue, method = padj_method)

  role <- rep("neutral", B)
  iso <- (edges_in + edges_out) == 0L
  role[iso] <- "isolated"
  if (!inp$weighted) {
    sig_pos <- !iso & !is.na(assort_vec) & !is.na(padj) & (padj <= 0.05) & (assort_vec > 0)
    sig_neg <- !iso & !is.na(assort_vec) & !is.na(padj) & (padj <= 0.05) & (assort_vec < 0)
    role[sig_pos] <- "assortative"
    role[sig_neg] <- "disassortative"
  } else {
    sig_pos <- !iso & !is.na(assort_vec) & (assort_vec >= 0.05)
    sig_neg <- !iso & !is.na(assort_vec) & (assort_vec <= -0.05)
    role[sig_pos] <- "assortative"
    role[sig_neg] <- "disassortative"
  }

  modules_df <- data.frame(
    block = part$block,
    module = mod_names,
    size = size,
    edges_in = edges_in,
    edges_out = edges_out,
    weight_in = w_in,
    weight_out = w_out,
    stub_share = as.numeric(stub_share),
    stub_fraction = as.numeric(stub_fraction),
    edge_fraction = as.numeric(edge_fraction),
    conductance = as.numeric(conductance),
    assortativity = as.numeric(assort_vec),
    affinity = as.numeric(affinity),
    log2_affinity = as.numeric(log2_affinity),
    modularity_contrib = as.numeric(modularity_contrib),
    expected_edges_in = as.numeric(expected_in),
    z_score = as.numeric(z_score),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj),
    internal_density = as.numeric(internal_density),
    external_density = as.numeric(external_density),
    role = role,
    stringsAsFactors = FALSE
  )
  if (min_module_size > 1L) {
    modules_df <- modules_df[modules_df$size >= min_module_size, , drop = FALSE]
  }
  rownames(modules_df) <- NULL

  p_sz <- size[size > 0L] / sum(size)
  Be <- if (length(p_sz) > 0L) exp(-sum(p_sz * log(p_sz))) else 0

  structure(
    list(
      modules = modules_df,
      global = list(
        assortativity = global_r,
        modularity = global_Q,
        fraction_in = fraction_in,
        n_blocks = as.integer(B),
        effective_blocks = Be,
        n_nodes = as.integer(N),
        n_edges = as.integer(E),
        total_weight = W_tot,
        directed = directed,
        weighted = inp$weighted
      ),
      mixing_counts = S,
      mixing_prop = mixing_prop,
      affinity_matrix = affinity_matrix,
      level = as.integer(level),
      layer = inp$layer,
      padj_method = padj_method
    ),
    class = "gensbm_block_assortativity"
  )
}

#' @noRd
#' @export
print.gensbm_block_assortativity <- function(x, n = 15L, ...) {
  g <- x$global
  layer_txt <- if (!is.null(x$layer)) sprintf(", layer=%s", x$layer) else ""
  wt_txt <- if (isTRUE(g$weighted)) ", weighted" else ""
  cat(sprintf(
    "<gensbm_block_assortativity: %d blocks (Be = %.2f), N = %d, E = %d%s%s>\n",
    g$n_blocks, g$effective_blocks, g$n_nodes, g$n_edges, wt_txt, layer_txt
  ))
  r_str <- if (is.na(g$assortativity)) "NA" else sprintf("%.3f", g$assortativity)
  q_str <- if (is.na(g$modularity)) "NA" else sprintf("%.3f", g$modularity)
  f_str <- if (is.na(g$fraction_in)) "NA" else sprintf("%.1f%%", 100 * g$fraction_in)
  cat(sprintf(
    "  Global Newman r = %s | Modularity Q = %s | Internal stubs = %s\n",
    r_str, q_str, f_str
  ))

  tbl <- x$modules
  if (nrow(tbl) > 0L) {
    rc <- vapply(
      c("assortative", "neutral", "disassortative", "isolated"),
      function(rl) sum(tbl$role == rl),
      integer(1)
    )
    cat(sprintf(
      "  Roles: %d assortative, %d neutral, %d disassortative, %d isolated\n",
      rc[["assortative"]], rc[["neutral"]], rc[["disassortative"]], rc[["isolated"]]
    ))
    ord <- order(tbl$assortativity, decreasing = TRUE, na.last = TRUE)
    show <- utils::head(tbl[ord, , drop = FALSE], max(1L, as.integer(n)))
    out <- data.frame(
      module = show$module,
      size = show$size,
      edges_in = show$edges_in,
      edges_out = show$edges_out,
      stub_frac = round(show$stub_fraction, 3),
      assort = round(show$assortativity, 3),
      affinity = round(show$affinity, 2),
      padj = signif(show$padj, 3),
      role = show$role,
      stringsAsFactors = FALSE
    )
    print(out, row.names = FALSE)
  } else {
    cat("  (0 modules meet min_module_size)\n")
  }
  invisible(x)
}

#' Plot the assortativity of each block
#'
#' Plots the result of [block_assortativity()], or computes it first from a
#' network or state. There are three views: `"profile"` (one point per block,
#' sorted), `"mixing"` (a block-by-block heatmap) and `"scatter"` (each block's
#' observed share of internal stubs against the share expected under the null).
#'
#' @param x A `"gensbm_block_assortativity"` object or any input accepted by
#'   [block_assortativity()].
#' @param type Plot type: `"profile"` (default), `"mixing"`, or
#'   `"scatter"`.
#' @param metric Column to plot in `type = "profile"`: `"assortativity"`
#'   (default), `"stub_fraction"`, `"edge_fraction"`, `"log2_affinity"`,
#'   `"modularity_contrib"`, or `"z_score"`.
#' @param mixing_metric Matrix values shown in `type = "mixing"`: `"prop"`
#'   (row-normalized stub fraction, default), `"log2_affinity"`, or `"count"`.
#' @param order_by Block ordering: `"assortativity"` (default), `"block"`,
#'   `"size"`, or `"affinity"`.
#' @param show_values Whether to annotate numeric values on lollipops
#'   or heatmap tiles (default `TRUE`).
#' @param show_global Whether to draw a vertical dotted reference line
#'   for global Newman \eqn{r} (or global internal stub fraction) in
#'   `type = "profile"` (default `TRUE`).
#' @param sig_levels Length-3 numeric vector of `padj` cutoffs for significance
#'   stars `"***"`, `"**"`, `"*"` (default `c(0.001, 0.01, 0.05)`).
#' @param title Optional plot title.
#' @param ... Further arguments passed to [block_assortativity()] when
#'   `x` is not already a `"gensbm_block_assortativity"` object.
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
#' ba <- block_assortativity(net)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   print(plot_block_assortativity(ba, type = "profile"))
#'   print(plot_block_assortativity(ba, type = "mixing"))
#'   print(plot_block_assortativity(ba, type = "scatter"))
#' }
plot_block_assortativity <- function(x,
                                     type = c("profile", "mixing", "scatter"),
                                     metric = c("assortativity", "stub_fraction",
                                                "edge_fraction", "log2_affinity",
                                                "modularity_contrib", "z_score"),
                                     mixing_metric = c("prop", "log2_affinity", "count"),
                                     order_by = c("assortativity", "block", "size", "affinity"),
                                     show_values = TRUE,
                                     show_global = TRUE,
                                     sig_levels = c(0.001, 0.01, 0.05),
                                     title = NULL,
                                     engine = c("auto", "ggplot", "base"),
                                     ...) {
  if (!inherits(x, "gensbm_block_assortativity")) {
    x <- block_assortativity(x, ...)
  }
  engine <- .plot_engine(engine, "plot_block_assortativity")

  type <- match.arg(type)
  metric <- match.arg(metric)
  mixing_metric <- match.arg(mixing_metric)
  order_by <- match.arg(order_by)

  df <- x$modules
  if (nrow(df) == 0L) {
    stop("No modules available to plot in block_assortativity object", call. = FALSE)
  }

  role_pal <- c(
    assortative = "#2E7D6F",
    neutral = "#64748B",
    disassortative = "#DC2626",
    isolated = "#CBD5E1"
  )

  g <- x$global
  r_txt <- if (is.na(g$assortativity)) "NA" else sprintf("%.2f", g$assortativity)
  q_txt <- if (is.na(g$modularity)) "NA" else sprintf("%.2f", g$modularity)
  f_txt <- if (is.na(g$fraction_in)) "NA" else sprintf("%.1f%%", 100 * g$fraction_in)
  sub_txt <- sprintf(
    "Newman r = %s | Q = %s | Internal = %s (B = %d)%s",
    r_txt, q_txt, f_txt, g$n_blocks,
    if (!is.null(x$layer)) sprintf(" [%s]", x$layer) else ""
  )

  ord <- switch(
    order_by,
    assortativity = order(df$assortativity, df$stub_fraction, df$size,
                          decreasing = TRUE, na.last = TRUE),
    size = order(df$size, df$assortativity, decreasing = TRUE, na.last = TRUE),
    affinity = order(df$affinity, df$assortativity, decreasing = TRUE, na.last = TRUE),
    block = order(df$block, decreasing = FALSE)
  )
  df <- df[ord, , drop = FALSE]

  if (type == "profile") {
    val_raw <- as.numeric(df[[metric]])
    valid <- !is.na(val_raw)
    if (!any(valid)) {
      stop(sprintf("Metric '%s' is NA for all modules; cannot render profile", metric),
           call. = FALSE)
    }

    is_log2_aff <- (metric == "log2_affinity")
    is_frac <- metric %in% c("stub_fraction", "edge_fraction")

    disp_val <- val_raw
    if (is_log2_aff) {
      fin <- is.finite(disp_val)
      floor_val <- if (any(fin)) min(c(disp_val[fin], -1)) - 1 else -4
      disp_val[!fin & !is.na(disp_val) & disp_val < 0] <- floor_val
    }
    disp_val[!valid] <- 0

    stars <- .sig_stars(df$padj, levels = sig_levels)
    lbl_text <- vapply(seq_len(nrow(df)), function(i) {
      if (is.na(val_raw[i])) return("NA")
      if (is.infinite(val_raw[i]) && val_raw[i] < 0) return("0 (none)")
      if (is_frac) {
        sprintf("%.2f%s", val_raw[i], stars[i])
      } else {
        sprintf("%+.2f%s", val_raw[i], stars[i])
      }
    }, character(1))

    df$disp_val <- disp_val
    df$val_label <- lbl_text
    df$mod_label <- sprintf("%s (n=%d)", df$module, df$size)
    df$mod_label <- factor(df$mod_label, levels = rev(df$mod_label))
    df$role <- factor(df$role, levels = names(role_pal))
    df$seg_origin <- if (is_frac) 0.5 else 0

    xlab_txt <- switch(
      metric,
      assortativity = "Assortativity of the block (r)",
      stub_fraction = "Share of the block's stubs that stay inside it",
      edge_fraction = "Share of the block's edge weight that stays inside it",
      log2_affinity = "log2 of observed over expected internal weight",
      modularity_contrib = "Contribution to the modularity (q_r)",
      z_score = "z-score against the configuration model"
    )
    if (is.null(title)) {
      title <- switch(
        metric,
        assortativity = "Assortativity of each block",
        stub_fraction = "Internal stub share of each block",
        edge_fraction = "Internal edge share of each block",
        log2_affinity = "Internal affinity of each block",
        modularity_contrib = "Contribution of each block to the modularity",
        z_score = "Assortativity of each block against the null"
      )
    }

    val_span <- diff(range(c(df$disp_val, df$seg_origin), na.rm = TRUE))
    dx <- if (is.finite(val_span) && val_span > 0) 0.045 * val_span else 0.04
    df$lbl_x <- df$disp_val + ifelse(df$disp_val >= df$seg_origin, dx, -dx)
    df$lbl_hj <- ifelse(df$disp_val >= df$seg_origin, 0, 1)
    glob_ref <- NA_real_
    if (isTRUE(show_global)) {
      glob_ref <- if (metric == "assortativity") {
        g$assortativity
      } else if (metric == "stub_fraction") {
        g$fraction_in
      } else {
        NA_real_
      }
    }
    if (engine == "base") {
      lg <- .present_levels(df$role, role_pal)
      lg$title <- "Role"
      .base_lollipop(df$disp_val, as.character(df$mod_label), col = role_pal[as.character(df$role)],
                     origin = df$seg_origin[1L], cex = .size_cex(df$size),
                     text = if (isTRUE(show_values)) df$val_label else NULL,
                     vdot = glob_ref, xlab = xlab_txt, title = title, subtitle = sub_txt,
                     legends = list(lg), size = df$size, size_title = "Block size",
                     xlim = if (is_frac) c(0, 1.12) else NULL)
      return(invisible(df))
    }

    mod_label <- disp_val <- seg_origin <- role <- size <- val_label <- lbl_x <- NULL
    p <- ggplot2::ggplot(df, ggplot2::aes(y = mod_label)) +
      ggplot2::geom_vline(
        xintercept = if (is_frac) 0.5 else 0,
        linetype = "dashed", colour = "#475569", linewidth = 0.6
      )

    if (!is.na(glob_ref) && is.finite(glob_ref)) {
      p <- p + ggplot2::geom_vline(
        xintercept = glob_ref,
        linetype = "dotted", colour = "#0F766E", linewidth = 0.75
      )
    }

    p <- p +
      ggplot2::geom_segment(
        ggplot2::aes(x = seg_origin, xend = disp_val, yend = mod_label, colour = role),
        linewidth = 1.15
      ) +
      ggplot2::geom_point(
        ggplot2::aes(x = disp_val, size = size, fill = role),
        shape = 21, colour = "#0F172A", stroke = 0.6, alpha = 0.95
      ) +
      ggplot2::scale_colour_manual(values = role_pal, drop = TRUE, name = "Role") +
      ggplot2::scale_fill_manual(values = role_pal, drop = TRUE, name = "Role") +
      ggplot2::scale_size_continuous(range = c(3, 7), name = "Block size") +
      ggplot2::labs(title = title, subtitle = sub_txt, x = xlab_txt, y = NULL) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        panel.grid.major.y = ggplot2::element_blank(),
        plot.title.position = "plot",
        plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
      )

    if (isTRUE(show_values)) {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(x = lbl_x, label = val_label),
        hjust = df$lbl_hj, size = 3.0, colour = "#0F172A", show.legend = FALSE
      )
    }

    if (is_frac) {
      p <- p + ggplot2::scale_x_continuous(
        limits = c(0, 1.12), breaks = seq(0, 1, by = 0.25),
        expand = ggplot2::expansion(mult = c(0.05, 0.08))
      )
    } else {
      p <- p + ggplot2::scale_x_continuous(
        expand = ggplot2::expansion(mult = c(0.14, 0.24))
      )
    }
    return(p)
  }

  if (type == "mixing") {
    kept_mods <- df$module
    mat <- switch(
      mixing_metric,
      prop = x$mixing_prop[kept_mods, kept_mods, drop = FALSE],
      log2_affinity = {
        am <- x$affinity_matrix[kept_mods, kept_mods, drop = FALSE]
        ifelse(is.na(am), NA_real_, ifelse(am > 0, log2(am), -Inf))
      },
      count = x$mixing_counts[kept_mods, kept_mods, drop = FALSE]
    )

    nr <- nrow(mat)
    nc <- ncol(mat)
    tile_df <- data.frame(
      from_block = factor(rep(rownames(mat), times = nc), levels = rev(kept_mods)),
      to_block = factor(rep(colnames(mat), each = nr), levels = kept_mods),
      value = as.numeric(mat),
      is_diag = as.vector(row(mat) == col(mat)),
      stringsAsFactors = FALSE
    )

    if (mixing_metric == "log2_affinity") {
      fin <- is.finite(tile_df$value)
      cap <- if (any(fin)) max(2, ceiling(max(abs(tile_df$value[fin])))) else 2
      tile_df$raw_value <- tile_df$value
      zero_cell <- !is.na(tile_df$raw_value) & is.infinite(tile_df$raw_value) &
        (tile_df$raw_value < 0)
      tile_df$value[zero_cell] <- -cap
      tile_df$value[fin] <- pmin(pmax(tile_df$value[fin], -cap), cap)
      tile_df$label <- ifelse(
        is.na(tile_df$raw_value), "",
        ifelse(zero_cell, "0", sprintf("%+.1f", tile_df$raw_value))
      )
    } else if (mixing_metric == "prop") {
      tile_df$label <- ifelse(is.na(tile_df$value), "", sprintf("%.0f%%", 100 * tile_df$value))
    } else {
      tile_df$label <- ifelse(is.na(tile_df$value), "", format(round(tile_df$value, 1), trim = TRUE))
    }

    if (is.null(title)) {
      title <- switch(
        mixing_metric,
        prop = "Where each block's stubs go",
        log2_affinity = "Affinity between blocks (log2 of observed over expected)",
        count = if (isTRUE(g$directed)) "Edges between blocks" else "Stubs between blocks"
      )
    }
    fill_name <- switch(mixing_metric, log2_affinity = "log2\naffinity", prop = "Stub share",
                        count = if (isTRUE(g$directed)) "Edges" else "Stubs")
    if (engine == "base") {
      vm <- matrix(tile_df$value, nr, nc, dimnames = dimnames(mat))
      lab <- if (isTRUE(show_values) && nr <= 20L) matrix(tile_df$label, nr, nc) else NULL
      fin_v <- tile_df$value[is.finite(tile_df$value)]
      spec <- switch(
        mixing_metric,
        log2_affinity = list(cols = .diverging_cols(), zlim = c(-cap, cap)),
        prop = list(cols = .sequential_cols(), zlim = c(0, 1)),
        count = list(cols = .sequential_cols(high = "#0F766E"),
                     zlim = c(0, max(fin_v, 1)))
      )
      .base_heatmap(vm, spec$cols, spec$zlim, labels = lab, title = title, subtitle = sub_txt,
                    xlab = "Target block", ylab = "Source block",
                    legend_title = sub("\n", " ", fill_name, fixed = TRUE), box_diag = TRUE)
      return(invisible(tile_df))
    }

    from_block <- to_block <- value <- label <- NULL
    p <- ggplot2::ggplot(tile_df, ggplot2::aes(x = to_block, y = from_block, fill = value)) +
      ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.5)

    diag_df <- tile_df[tile_df$is_diag, , drop = FALSE]
    if (nrow(diag_df) > 0L) {
      p <- p + ggplot2::geom_tile(
        data = diag_df,
        fill = NA, colour = "#0F172A", linewidth = 0.85
      )
    }

    if (mixing_metric == "log2_affinity") {
      p <- p + .gg_fill_diverging(limits = c(-cap, cap), name = "log2\naffinity")
    } else if (mixing_metric == "prop") {
      p <- p + ggplot2::scale_fill_gradient(
        low = "#F8FAFC", high = "#2E7D6F",
        limits = c(0, 1), na.value = "#E2E8F0",
        name = "Stub share"
      )
    } else {
      p <- p + ggplot2::scale_fill_gradient(
        low = "#F8FAFC", high = "#0F766E", na.value = "#E2E8F0",
        name = if (isTRUE(g$directed)) "Edges" else "Stubs"
      )
    }

    if (isTRUE(show_values) && nr <= 20L) {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = label), size = 2.9, colour = "#0F172A"
      )
    }

    return(
      p + ggplot2::coord_equal() +
        ggplot2::labs(title = title, subtitle = sub_txt, x = "Target block", y = "Source block") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
          panel.grid = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
          plot.title.position = "plot",
          plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
        )
    )
  }

  # type == "scatter": observed stub_fraction vs null-expected stub_share
  df_sc <- df[!is.na(df$stub_fraction), , drop = FALSE]
  if (nrow(df_sc) == 0L) {
    stop("All blocks have zero degree; cannot render observed vs. null scatter",
         call. = FALSE)
  }
  df_sc <- df_sc[order(df_sc$stub_fraction, -df_sc$stub_share, decreasing = TRUE), , drop = FALSE]
  df_sc$role <- factor(df_sc$role, levels = names(role_pal))
  if (is.null(title)) {
    title <- "Internal connectivity of each block, observed against expected"
  }
  max_x <- max(c(0.25, df_sc$stub_share), na.rm = TRUE)
  x_lim <- min(1, max_x * 1.25)

  n_sc <- nrow(df_sc)
  xn <- df_sc$stub_share / max(x_lim, 1e-9)
  yn <- df_sc$stub_fraction
  lbl_x <- df_sc$stub_share
  lbl_y <- df_sc$stub_fraction + 0.055
  lbl_hj <- rep(0.5, n_sc)
  if (n_sc >= 2L) {
    for (i in seq_len(n_sc)) {
      d <- sqrt((xn - xn[i])^2 + (yn - yn[i])^2)
      nbrs <- which(d < 0.22)
      if (length(nbrs) > 1L) {
        pos_in_nbrs <- match(i, nbrs)
        above <- (pos_in_nbrs %% 2L) == 1L
        on_left <- df_sc$stub_share[i] <= mean(df_sc$stub_share[nbrs])
        lbl_y[i] <- df_sc$stub_fraction[i] + if (above) 0.052 else -0.055
        lbl_x[i] <- df_sc$stub_share[i] + if (on_left) -0.012 * x_lim else 0.012 * x_lim
        lbl_hj[i] <- if (on_left) 1 else 0
      }
    }
  }
  df_sc$lbl_x <- lbl_x
  df_sc$lbl_y <- pmin(pmax(lbl_y, 0.02), 1.03)
  df_sc$lbl_hj <- lbl_hj
  xl <- "Share of internal stubs expected under the configuration model"
  yl <- "Observed share of internal stubs"
  if (engine == "base") {
    lg <- .present_levels(df_sc$role, role_pal)
    lg$title <- "Role"
    op <- .base_par(right = 7.5)
    on.exit(graphics::par(op), add = TRUE)
    .base_scatter(df_sc$stub_share, df_sc$stub_fraction, col = "#0F172A",
                  bg = role_pal[as.character(df_sc$role)], pch = 21L, cex = .size_cex(df_sc$size),
                  diagonal = TRUE, xlab = xl, ylab = yl, title = title, subtitle = sub_txt,
                  xlim = c(0, x_lim), ylim = c(0, 1.06), legends = list(lg), size = df_sc$size,
                  size_title = "Block size", new_par = FALSE)
    graphics::text(x_lim * 0.06, 0.96, "More than expected", adj = c(0, 1), cex = 0.75,
                   col = "#2E7D6F", font = 3L)
    graphics::text(x_lim * 0.92, 0.04, "Less than expected", adj = c(1, 0), cex = 0.75,
                   col = "#DC2626", font = 3L)
    if (isTRUE(show_values)) {
      graphics::text(df_sc$lbl_x, df_sc$lbl_y, df_sc$module, adj = c(0.5, 0.5), cex = 0.7)
    }
    return(invisible(df_sc))
  }

  stub_share <- stub_fraction <- role <- size <- module <- lbl_x <- lbl_y <- NULL
  p <- ggplot2::ggplot(
    df_sc,
    ggplot2::aes(x = stub_share, y = stub_fraction, size = size, fill = role)
  ) +
    ggplot2::geom_abline(
      slope = 1, intercept = 0, linetype = "dashed",
      colour = "#475569", linewidth = 0.7
    ) +
    ggplot2::geom_point(shape = 21, colour = "#0F172A", stroke = 0.6, alpha = 0.9) +
    ggplot2::scale_fill_manual(values = role_pal, drop = TRUE, name = "Role") +
    ggplot2::scale_size_continuous(range = c(3, 7), name = "Block size") +
    ggplot2::annotate(
      "text", x = x_lim * 0.06, y = 0.96,
      label = "More than expected",
      hjust = 0, vjust = 1, size = 3.1, colour = "#2E7D6F", fontface = "italic"
    ) +
    ggplot2::annotate(
      "text", x = x_lim * 0.92, y = 0.04,
      label = "Less than expected",
      hjust = 1, vjust = 0, size = 3.1, colour = "#DC2626", fontface = "italic"
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1.06), breaks = seq(0, 1, by = 0.25)) +
    ggplot2::scale_x_continuous(limits = c(0, x_lim)) +
    ggplot2::labs(
      title = title,
      subtitle = sub_txt,
      x = xl,
      y = yl
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(size = 9.5, colour = "#475569")
    )

  if (isTRUE(show_values)) {
    p <- p + ggplot2::geom_text(
      data = df_sc,
      mapping = ggplot2::aes(x = lbl_x, y = lbl_y, label = module),
      hjust = df_sc$lbl_hj, vjust = 0.5, size = 3.0,
      show.legend = FALSE, inherit.aes = FALSE, colour = "#0F172A"
    )
  }
  p
}

#' @rdname plot_block_assortativity
#' @method plot gensbm_block_assortativity
#' @export
plot.gensbm_block_assortativity <- function(x, ...) {
  plot_block_assortativity(x, ...)
}
