# Module eigengenes, hub gene rankings, and trait association helpers.

.project_bs_level <- function(bs, level = 0L) {
  level <- as.integer(level)
  depth <- length(bs)
  if (depth == 0L) {
    stop("Empty block hierarchy", call. = FALSE)
  }
  if (level < 0L || level >= depth) {
    stop(sprintf("level must be between 0 and %d", depth - 1L), call. = FALSE)
  }
  b <- as.integer(bs[[1L]])
  for (l in seq_len(level)) {
    b <- as.integer(bs[[l + 1L]][b])
  }
  b
}

# Block labels of a functional-modules fit, one per gene of `fm$genes`. Genes
# of a reported module (level 0) or program (level 1, ...) keep that group's
# id. Every other gene gets a label of its own, so that block-level functions
# drop it through their minimum block size and never pool unassigned genes.
.functional_block_vector <- function(fm, level = 0L, genes = NULL) {
  level <- as.integer(level)
  col <- if (level == 0L) "module" else paste0("level", level + 1L)
  if (!col %in% names(fm$genes)) {
    stop(sprintf("level %d is not in the fit (%d levels)", level, length(fm$levels)),
         call. = FALSE)
  }
  lab <- as.integer(fm$genes[[col]])
  na <- is.na(lab)
  lab[na] <- max(c(0L, lab), na.rm = TRUE) + seq_len(sum(na))
  if (is.null(genes)) return(lab)
  idx <- match(genes, fm$genes$gene)
  if (anyNA(idx)) {
    stop(sprintf("%d gene(s) are not in the functional modules fit, e.g. %s",
                 sum(is.na(idx)), paste(utils::head(genes[is.na(idx)], 3L), collapse = ", ")),
         call. = FALSE)
  }
  lab[idx]
}

# Ids of the groups a functional-modules fit reports at `level`.
.functional_reported_blocks <- function(fm, level = 0L) {
  col <- if (as.integer(level) == 0L) "module" else paste0("level", as.integer(level) + 1L)
  sort(unique(stats::na.omit(as.integer(fm$genes[[col]]))))
}

# Block vector of the `network` argument of the DE functions: a network's
# blocks, or the groups of a functional-modules fit.
.network_block_vector <- function(network, level = 0L) {
  if (inherits(network, "gensbm_functional_modules")) {
    return(.functional_block_vector(network, level = level))
  }
  .resolve_block_vector(network, level = level)
}

.resolve_block_vector <- function(blocks, level = 0L) {
  level <- as.integer(level)
  if (inherits(blocks, "gensbm_network") ||
      inherits(blocks, "gensbm_layered_network")) {
    if (level == 0L) {
      return(as.integer(blocks$blocks))
    }
    if (!is.null(blocks$state)) {
      return(.resolve_block_vector(blocks$state, level = level))
    }
    if (level == 1L && !is.null(blocks$blocks_l1)) {
      return(as.integer(blocks$blocks_l1))
    }
    stop("Requested hierarchy level is unavailable", call. = FALSE)
  }
  if (inherits(blocks, "rgraphtool_dynamics_reconstruction")) {
    return(.project_bs_level(blocks$state$bs, level = level))
  }
  if (rgraphtool::is_block_state(blocks)) {
    # flat states have one level; `level` only applies to hierarchies
    hier <- rgraphtool::is_nested_state(blocks) ||
      inherits(blocks, "rgraphtool_dynamics_block_state")
    return(as.integer(rgraphtool::state_blocks(blocks, if (hier) level else 0L)))
  }
  as.integer(blocks)
}

#' Module eigengenes (first principal component, sign-aligned)
#'
#' @param expr Numeric `N x M` expression matrix, a `SummarizedExperiment`, or
#'   a `DGEList`.
#' @param blocks Integer block vector of length `N`, a `gensbm_network` object,
#'   or an `rgraphtool` flat, nested, or dynamics block state.
#' @param level Hierarchy level (`0L` = finest) for hierarchical states or
#'   `gensbm_network` objects.
#' @param min_module_size Minimum number of genes required to compute a module eigengene.
#' @param assay Optional assay name or index when `expr` is a
#'   `SummarizedExperiment`.
#' @return List with `eigengenes` (`M x B_kept` matrix), `pve` (variance
#'   explained by PC1 per module), and `block_sizes`.
#' @export
#' @examples
#' set.seed(1)
#' expr <- matrix(rnorm(12 * 20), nrow = 12, ncol = 20)
#' blocks <- rep(1:3, each = 4)
#' me <- module_eigengenes(expr, blocks)
#' dim(me$eigengenes)
module_eigengenes <- function(expr, blocks, level = 0L, min_module_size = 2L,
                              assay = NULL) {
  mat <- .extract_expr_input(expr, assay = assay)$expr
  b_vec <- .resolve_block_vector(blocks, level = level)
  if (length(b_vec) != nrow(mat)) {
    stop("blocks length must match nrow(expr)", call. = FALSE)
  }

  z_expr <- t(scale(t(mat)))
  z_expr[!is.finite(z_expr)] <- 0

  tab <- table(b_vec)
  kept_blocks <- as.integer(names(tab)[tab >= min_module_size])
  if (length(kept_blocks) == 0L) {
    return(list(
      eigengenes = matrix(numeric(0), nrow = ncol(mat), ncol = 0L,
                          dimnames = list(colnames(mat), character(0))),
      pve = numeric(0),
      block_sizes = integer(0)
    ))
  }

  me_mat <- matrix(0, nrow = ncol(mat), ncol = length(kept_blocks))
  pve <- numeric(length(kept_blocks))
  sizes <- integer(length(kept_blocks))

  for (i in seq_along(kept_blocks)) {
    b <- kept_blocks[i]
    idx <- which(b_vec == b)
    sizes[i] <- length(idx)
    sub_mat <- z_expr[idx, , drop = FALSE]
    sv <- svd(t(sub_mat), nu = 1L, nv = 0L)
    pc1 <- as.numeric(sv$u[, 1L]) * sv$d[1L]
    avg_expr <- colMeans(sub_mat)
    # Align the sign with the block's mean expression. The correlation is NA
    # when either vector is constant (e.g. all genes in the block constant),
    # in which case the sign is left as is.
    sgn <- suppressWarnings(stats::cor(pc1, avg_expr))
    if (is.finite(sgn) && sgn < 0) pc1 <- -pc1
    s_pc <- stats::sd(pc1)
    if (!is.na(s_pc) && s_pc > 0) pc1 <- (pc1 - mean(pc1)) / s_pc
    me_mat[, i] <- pc1
    tot_var <- sum(sv$d^2)
    pve[i] <- if (tot_var > 0) (sv$d[1L]^2) / tot_var else 0
  }

  col_lbls <- paste0("ME", kept_blocks)
  dimnames(me_mat) <- list(colnames(mat), col_lbls)
  names(pve) <- col_lbls
  names(sizes) <- col_lbls

  list(
    eigengenes = me_mat,
    pve = pve,
    block_sizes = sizes
  )
}

# Undirected neighbour lists (and matching weights) for vertices 1..N.
.neighbor_lists <- function(u, v, N, w = NULL) {
  ends_from <- c(u, v)
  ends_to <- c(v, u)
  f <- factor(ends_from, levels = seq_len(N))
  out <- list(nbrs = unname(split(ends_to, f)))
  if (!is.null(w)) out$weights <- unname(split(c(w, w), f))
  out
}

# Sum `w` into vertex bins `idx` (length-N result).
.bin_sum <- function(idx, w, N) {
  out <- numeric(N)
  if (length(idx) == 0L) return(out)
  s <- rowsum(as.numeric(w), as.integer(idx), reorder = FALSE)
  out[as.integer(rownames(s))] <- s[, 1L]
  out
}

# Within-block (k_in) and total weighted connectivity, and the matching
# degrees, for undirected edges (u, v, |w|).
.vertex_strengths <- function(u, v, w, b_vec, N) {
  same <- b_vec[u] == b_vec[v]
  same[is.na(same)] <- FALSE
  ends <- c(u, v)
  list(
    k_in = .bin_sum(ends, c(w * same, w * same), N),
    k_total = .bin_sum(ends, c(w, w), N),
    deg_in = as.integer(.bin_sum(ends, as.numeric(c(same, same)), N)),
    deg_total = as.integer(.bin_sum(ends, rep(1, 2L * length(u)), N))
  )
}

# Expression matrix to recompute a fitted network's eigengenes from `mat`
# (genes x samples): the design-residualized matrix when the network was fitted
# with eigengenes = "residuals", otherwise `mat` itself. Projecting an already
# residualized matrix again is a no-op.
.eigengene_input_matrix <- function(network, mat) {
  proj <- network$projection
  if (identical(network$eigengene_input, "raw") || is.null(proj) ||
      is.null(proj$Q) || nrow(proj$Q) != ncol(mat)) {
    return(mat)
  }
  E <- (mat %*% proj$Q) %*% t(proj$Q)
  dimnames(E) <- dimnames(mat)
  E
}

#' Hub genes of each module, by connectivity within the module
#'
#' @param network A `gensbm_network` object, or an edge `data.frame` with integer
#'   columns `from` and `to` (and optional `weight`).
#' @param blocks Optional integer block vector or `rgraphtool` state when
#'   `network` is an edge `data.frame`.
#' @param level Hierarchy level (`0L` = finest) when extracting blocks.
#' @param top_n Optional integer cap returning at most `top_n` top hub genes
#'   per block.
#' @return A `data.frame` with columns `gene`, `block`, `k_in`, `k_out`,
#'   `k_total`, `k_in_frac`, `deg_in`, and `deg_total`, ordered by `block`,
#'   descending `k_in`, and descending `deg_in`.
#' @export
#' @examples
#' edges <- data.frame(
#'   from = c(1L, 1L, 2L, 4L, 4L, 5L, 1L),
#'   to   = c(2L, 3L, 3L, 5L, 6L, 6L, 4L),
#'   weight = c(0.8, 0.7, 0.6, 0.9, 0.8, 0.7, 0.2)
#' )
#' hub_genes(edges, blocks = c(1L, 1L, 1L, 2L, 2L, 2L))
hub_genes <- function(network, blocks = NULL, level = 0L, top_n = NULL) {
  if (inherits(network, "gensbm_network")) {
    edges <- network$edges
    genes <- network$genes
    b_vec <- if (is.null(blocks)) {
      .resolve_block_vector(network, level = level)
    } else {
      .resolve_block_vector(blocks, level = level)
    }
    N <- length(b_vec)
  } else if (is.data.frame(network)) {
    edges <- network
    if (!all(c("from", "to") %in% names(edges))) {
      stop("Edge data.frame must contain 'from' and 'to' columns", call. = FALSE)
    }
    if (is.null(blocks)) {
      stop("blocks must be provided when network is an edge data.frame", call. = FALSE)
    }
    b_vec <- .resolve_block_vector(blocks, level = level)
    N <- length(b_vec)
    genes <- paste0("G", seq_len(N))
  } else {
    stop("network must be a gensbm_network or edge data.frame", call. = FALSE)
  }

  if (is.null(genes) || length(genes) != N) {
    genes <- paste0("G", seq_len(N))
  }

  k_in <- numeric(N)
  k_out <- numeric(N)
  deg_in <- integer(N)
  deg_tot <- integer(N)

  if (nrow(edges) > 0L) {
    u <- as.integer(edges$from)
    v <- as.integer(edges$to)
    if (any(is.na(u) | is.na(v) | u < 1L | v < 1L | u > N | v > N)) {
      stop(sprintf("edge endpoints must be vertex indices in 1..%d", N), call. = FALSE)
    }
    w <- if ("weight" %in% names(edges)) abs(as.numeric(edges$weight)) else rep(1, nrow(edges))
    st <- .vertex_strengths(u, v, w, b_vec, N)
    k_in <- st$k_in
    k_out <- st$k_total - st$k_in
    deg_in <- st$deg_in
    deg_tot <- st$deg_total
  }

  k_total <- k_in + k_out
  k_in_frac <- ifelse(k_total > 0, k_in / k_total, 0)

  df <- data.frame(
    gene = genes,
    block = b_vec,
    k_in = k_in,
    k_out = k_out,
    k_total = k_total,
    k_in_frac = k_in_frac,
    deg_in = deg_in,
    deg_total = deg_tot,
    stringsAsFactors = FALSE
  )
  ord <- order(df$block, -df$k_in, -df$deg_in, df$gene)
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (top_n < 1L) {
      stop("top_n must be >= 1", call. = FALSE)
    }
    keep_idx <- unlist(lapply(split(seq_len(nrow(df)), df$block), function(idx) {
      idx[seq_len(min(length(idx), top_n))]
    }), use.names = FALSE)
    df <- df[keep_idx, , drop = FALSE]
    rownames(df) <- NULL
  }

  df
}

#' Correlate module eigengenes with sample traits
#'
#' @param eigengenes A `gensbm_network`, the list returned by
#'   [module_eigengenes()], or an `M x B` numeric matrix of module eigengenes.
#' @param traits A `data.frame` or numeric matrix with `M` rows matching samples.
#'   Logical and 2-level factor/character columns are coerced to numeric `0/1`;
#'   non-numeric columns with more than 2 unique levels are skipped with a
#'   warning.
#' @param method Correlation method: `"pearson"` (default) or `"spearman"`.
#' @return An object of class `"gensbm_eigengene_traits"` containing `cor`,
#'   `pvalue`, `padj` (BH-adjusted across all pairs), `n_obs`, `table` (tidy
#'   data.frame), and `method`.
#' @export
#' @examples
#' set.seed(1)
#' me <- matrix(rnorm(20 * 2), nrow = 20, ncol = 2,
#'              dimnames = list(NULL, c("ME1", "ME2")))
#' traits <- data.frame(score = me[, 1] + rnorm(20, sd = 0.2),
#'                      group = factor(rep(c("A", "B"), each = 10)))
#' res <- correlate_eigengenes(me, traits)
#' res
correlate_eigengenes <- function(eigengenes, traits,
                                 method = c("pearson", "spearman")) {
  method <- match.arg(method)
  if (inherits(eigengenes, "gensbm_network")) {
    me_mat <- eigengenes$eigengenes$eigengenes
  } else if (is.list(eigengenes) && !is.data.frame(eigengenes) &&
             !is.null(eigengenes$eigengenes)) {
    me_mat <- eigengenes$eigengenes
  } else {
    me_mat <- as.matrix(eigengenes)
  }

  if (!is.matrix(me_mat) || !is.numeric(me_mat)) {
    stop("eigengenes must be a numeric matrix, module_eigengenes() result, or gensbm_network",
         call. = FALSE)
  }
  M <- nrow(me_mat)
  B <- ncol(me_mat)
  if (B == 0L) {
    stop("eigengenes contains zero modules", call. = FALSE)
  }
  if (is.null(colnames(me_mat))) {
    colnames(me_mat) <- paste0("ME", seq_len(B))
  }

  if (is.null(dim(traits))) {
    traits_df <- data.frame(trait = traits, stringsAsFactors = FALSE)
  } else if (is.matrix(traits)) {
    traits_df <- as.data.frame(traits, stringsAsFactors = FALSE)
  } else if (is.data.frame(traits)) {
    traits_df <- traits
  } else {
    stop("traits must be a data.frame, numeric matrix, or vector", call. = FALSE)
  }
  if (nrow(traits_df) != M) {
    stop(sprintf("traits has %d rows, expected %d matching eigengenes", nrow(traits_df), M),
         call. = FALSE)
  }
  # Align trait rows to the eigengene samples by name when both are named.
  if (!is.null(rownames(me_mat)) && !is.null(dim(traits))) {
    traits_df <- .align_metadata_to_samples(as.data.frame(traits_df, check.names = FALSE),
                                            rownames(me_mat), what = "traits")
  }

  kept_cols <- list()
  skipped <- character(0)
  for (nm in names(traits_df)) {
    col <- traits_df[[nm]]
    if (is.numeric(col) || is.integer(col)) {
      kept_cols[[nm]] <- as.numeric(col)
    } else if (is.logical(col)) {
      kept_cols[[nm]] <- as.numeric(col)
    } else if (is.factor(col) || is.character(col)) {
      f <- factor(col)
      if (nlevels(f) == 2L) {
        kept_cols[[nm]] <- as.numeric(f) - 1
      } else {
        skipped <- c(skipped, nm)
      }
    } else {
      skipped <- c(skipped, nm)
    }
  }
  if (length(skipped) > 0L) {
    warning("Skipped non-binary non-numeric trait columns: ",
            paste(skipped, collapse = ", "), call. = FALSE)
  }
  if (length(kept_cols) == 0L) {
    stop("No numeric or binary trait columns available to correlate", call. = FALSE)
  }

  tr_mat <- do.call(cbind, kept_cols)
  colnames(tr_mat) <- names(kept_cols)
  T_n <- ncol(tr_mat)
  mod_names <- colnames(me_mat)
  tr_names <- colnames(tr_mat)

  cor_mat <- matrix(NA_real_, nrow = B, ncol = T_n, dimnames = list(mod_names, tr_names))
  pval_mat <- matrix(NA_real_, nrow = B, ncol = T_n, dimnames = list(mod_names, tr_names))
  n_mat <- matrix(0L, nrow = B, ncol = T_n, dimnames = list(mod_names, tr_names))

  for (j in seq_len(B)) {
    for (k in seq_len(T_n)) {
      ok <- is.finite(me_mat[, j]) & is.finite(tr_mat[, k])
      n_ok <- sum(ok)
      n_mat[j, k] <- n_ok
      if (n_ok >= 3L && stats::sd(me_mat[ok, j]) > 0 && stats::sd(tr_mat[ok, k]) > 0) {
        ct <- stats::cor.test(me_mat[ok, j], tr_mat[ok, k], method = method, exact = FALSE)
        cor_mat[j, k] <- unname(ct$estimate)
        pval_mat[j, k] <- ct$p.value
      }
    }
  }

  padj_vec <- stats::p.adjust(as.numeric(pval_mat), method = "BH")
  padj_mat <- matrix(padj_vec, nrow = B, ncol = T_n, dimnames = list(mod_names, tr_names))

  tbl <- data.frame(
    module = rep(mod_names, times = T_n),
    trait = rep(tr_names, each = B),
    cor = as.numeric(cor_mat),
    pvalue = as.numeric(pval_mat),
    padj = as.numeric(padj_mat),
    n_obs = as.integer(n_mat),
    stringsAsFactors = FALSE
  )
  tbl <- tbl[order(tbl$padj, -abs(tbl$cor), na.last = TRUE), , drop = FALSE]
  rownames(tbl) <- NULL

  structure(
    list(
      cor = cor_mat,
      pvalue = pval_mat,
      padj = padj_mat,
      n_obs = n_mat,
      table = tbl,
      method = method
    ),
    class = "gensbm_eigengene_traits"
  )
}

#' @noRd
#' @export
print.gensbm_eigengene_traits <- function(x, ...) {
  n_sig <- sum(!is.na(x$table$padj) & x$table$padj <= 0.05)
  cat(sprintf(
    "<gensbm_eigengene_traits (%s): %d modules x %d traits (%d pairs with BH padj <= 0.05)>\n",
    x$method, nrow(x$cor), ncol(x$cor), n_sig
  ))
  if (nrow(x$table) > 0L) {
    print(utils::head(x$table, 6L), row.names = FALSE)
  }
  invisible(x)
}
