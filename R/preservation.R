# Cross-cohort module preservation and out-of-sample predictive replication.

.edge_pair_map <- function(ed_df, gene_names) {
  if (is.null(ed_df) || nrow(ed_df) == 0L) {
    return(data.frame(key = character(0), u = integer(0), v = integer(0),
                      weight = numeric(0), stringsAsFactors = FALSE))
  }
  u <- as.integer(ed_df$from)
  v <- as.integer(ed_df$to)
  keep <- u != v
  u <- u[keep]
  v <- v[keep]
  w <- if ("weight" %in% names(ed_df)) as.numeric(ed_df$weight[keep]) else rep(1, length(u))
  g1 <- gene_names[u]
  g2 <- gene_names[v]
  lo <- ifelse(g1 <= g2, g1, g2)
  hi <- ifelse(g1 <= g2, g2, g1)
  keys <- paste(lo, hi, sep = "||")
  dup <- duplicated(keys)
  data.frame(
    key = keys[!dup],
    u = u[!dup],
    v = v[!dup],
    weight = w[!dup],
    stringsAsFactors = FALSE
  )
}

#' Evaluate module preservation and predictive replication in an external cohort
#'
#' Tests whether modules discovered in a reference network (`net_ref`) replicate
#' in an independent expression cohort (`expr_test`) by combining partition
#' similarity (NMI, ARI, VI), hypergeometric gene-overlap testing, internal edge
#' Jaccard, edge-weight correlation, test-cohort eigengene variance explained,
#' and out-of-sample held-out node-wise ridge \eqn{R^2} preservation.
#'
#' @param net_ref A `"gensbm_network"` or `"gensbm_layered_network"` reference
#'   object.
#' @param expr_test Test cohort expression matrix (`genes x samples`),
#'   `SummarizedExperiment`, or `DGEList` with gene rownames.
#' @param col_data,design,assay Optional sample metadata, nuisance design, and
#'   assay selector applied to `expr_test`.
#' @param net_test Optional pre-fitted `"gensbm_network"` on `expr_test`. When
#'   `NULL`, automatically fits `fit_expression_network()` on shared genes.
#' @param level Hierarchy level (`0L` = finest) used for module comparison.
#' @param min_size Minimum number of shared genes per module required to test
#'   preservation (default `3L`).
#' @param ridge_lambda Ridge penalty passed to cross-validated test-cohort
#'   predictive evaluation (default `1e-2`).
#' @param ... Additional arguments forwarded to [fit_expression_network()] when
#'   `net_test = NULL`.
#' @return An S3 object of class `"gensbm_preservation"` containing `modules`
#'   (per-module metrics and composite `preservation_score` + `tier`), `global`
#'   (list of `nmi`, `ari`, `vi`, `edge_jaccard`, `edge_weight_cor`,
#'   `mean_r2_test`), `n_common`, and `net_test`.
#' @export
#' @examples
#' data(example_expression)
#' idx_c <- example_expression$col_data$condition == "control"
#' net_c <- fit_expression_network(
#'   example_expression$expr[, idx_c],
#'   col_data = example_expression$col_data[idx_c, ],
#'   design = ~ batch,
#'   method = "pcor_shrink",
#'   density = 0.025
#' )
#' pres <- module_preservation(
#'   net_c,
#'   example_expression$expr[, !idx_c],
#'   col_data = example_expression$col_data[!idx_c, ],
#'   design = ~ batch,
#'   density = 0.025
#' )
#' pres
module_preservation <- function(net_ref,
                                expr_test,
                                col_data = NULL,
                                design = NULL,
                                assay = NULL,
                                net_test = NULL,
                                level = 0L,
                                min_size = 3L,
                                ridge_lambda = 1e-2,
                                ...) {
  .assert_gensbm_network_obj(net_ref)
  min_size <- max(2L, as.integer(min_size))

  inp_t <- .extract_expr_input(expr_test, col_data = col_data, assay = assay)
  mat_t <- inp_t$expr
  cd_t <- inp_t$col_data
  if (is.null(rownames(mat_t))) {
    stop("expr_test must have gene rownames matching net_ref$genes", call. = FALSE)
  }

  common <- intersect(net_ref$genes, rownames(mat_t))
  if (length(common) < min_size) {
    stop(sprintf("Only %d shared genes between reference and test cohorts (need >= %d)",
                 length(common), min_size), call. = FALSE)
  }
  mat_c <- mat_t[common, , drop = FALSE]

  # Sample-space, design-residualized, unit-variance test expression (columns
  # stay samples, so held-out splits and eigengenes are well defined).
  Z_t <- .residualize(mat_c, design = design, col_data = cd_t, transform = "zscore")$R

  if (is.null(net_test)) {
    dots <- list(...)
    if (is.null(dots$method)) {
      dots$method <- if (inherits(net_ref, "gensbm_network")) net_ref$method else "auto"
    }
    if (dots$method == "pcor_shrink" && is.null(dots$density)) {
      n_e_ref <- nrow(.network_edges_summary(net_ref))
      max_e_ref <- net_ref$n_genes * (net_ref$n_genes - 1L) / 2
      est_dens <- if (max_e_ref > 0) n_e_ref / max_e_ref else 0.05
      dots$density <- min(0.95, max(0.02, est_dens))
    }
    if (is.null(dots$blocks) && inherits(net_ref, "gensbm_network")) {
      dots$blocks <- net_ref$block_structure
    }
    net_test <- do.call(
      fit_expression_network,
      c(list(expr = mat_c, col_data = cd_t, design = design), dots)
    )
  } else {
    .assert_gensbm_network_obj(net_test)
  }

  b_ref_all <- .resolve_block_vector(net_ref, level = level)
  b_test_all <- .resolve_block_vector(net_test, level = level)
  idx_ref_c <- match(common, net_ref$genes)
  idx_test_c <- match(common, net_test$genes)
  if (anyNA(idx_test_c)) {
    stop("net_test does not contain all common genes", call. = FALSE)
  }
  b_ref_c <- b_ref_all[idx_ref_c]
  b_test_c <- b_test_all[idx_test_c]
  pm <- .partition_metrics(b_ref_c, b_test_c)

  # Restrict edge maps to common genes
  ed_ref_raw <- .edge_pair_map(.network_edges_summary(net_ref), net_ref$genes)
  ed_test_raw <- .edge_pair_map(.network_edges_summary(net_test), net_test$genes)

  in_c_ref <- (ed_ref_raw$u %in% idx_ref_c) & (ed_ref_raw$v %in% idx_ref_c)
  ed_ref <- ed_ref_raw[in_c_ref, , drop = FALSE]
  ed_ref$cu <- match(net_ref$genes[ed_ref$u], common)
  ed_ref$cv <- match(net_ref$genes[ed_ref$v], common)

  in_c_test <- (ed_test_raw$u %in% idx_test_c) & (ed_test_raw$v %in% idx_test_c)
  ed_test <- ed_test_raw[in_c_test, , drop = FALSE]

  uni_g <- length(union(ed_ref$key, ed_test$key))
  inter_g <- intersect(ed_ref$key, ed_test$key)
  glob_jacc <- if (uni_g > 0L) length(inter_g) / uni_g else 1
  if (length(inter_g) >= 3L) {
    wr <- ed_ref$weight[match(inter_g, ed_ref$key)]
    wt <- ed_test$weight[match(inter_g, ed_test$key)]
    glob_wcor <- if (stats::sd(wr) > 0 && stats::sd(wt) > 0) stats::cor(wr, wt) else NA_real_
  } else {
    glob_wcor <- NA_real_
  }

  # Evaluate out-of-sample predictive R^2 of reference edges in test cohort
  M_t <- ncol(Z_t)
  k_cv <- min(5L, max(2L, floor(M_t / 4L)))
  folds <- ((seq_len(M_t) - 1L) %% k_cv) + 1L
  ref_edge_df_c <- data.frame(from = ed_ref$cu, to = ed_ref$cv)
  r2_accum <- matrix(NA_real_, nrow = length(common), ncol = k_cv)
  for (f in seq_len(k_cv)) {
    tr <- which(folds != f)
    te <- which(folds == f)
    ev <- .eval_heldout_graph(Z_t[, tr, drop = FALSE], Z_t[, te, drop = FALSE],
                              ref_edge_df_c, ridge_lambda = ridge_lambda)
    r2_accum[, f] <- ev$gene_r2
  }
  gene_r2_t <- rowMeans(r2_accum, na.rm = TRUE)
  glob_r2 <- mean(gene_r2_t, na.rm = TRUE)

  # Test-cohort eigengene PVE under reference partition
  me_t <- module_eigengenes(Z_t, b_ref_c, min_size = min_size)

  tab_ref <- table(b_ref_c)
  kept_mods <- sort(as.integer(names(tab_ref)[tab_ref >= min_size]))
  test_mods <- sort(unique(b_test_c))
  U <- length(common)

  mod_rows <- vector("list", length(kept_mods))
  for (i in seq_along(kept_mods)) {
    b <- kept_mods[i]
    in_b <- which(b_ref_c == b)
    n_b <- length(in_b)
    size_full <- sum(b_ref_all == b)

    # Best overlapping test module
    best_m <- NA_integer_
    best_ov <- 0L
    best_jacc <- 0
    best_p <- 1
    for (tm in test_mods) {
      in_tm <- which(b_test_c == tm)
      ov <- length(intersect(in_b, in_tm))
      jc <- ov / length(union(in_b, in_tm))
      pv <- if (ov > 0L) {
        stats::phyper(ov - 1L, m = length(in_tm), n = U - length(in_tm),
                      k = n_b, lower.tail = FALSE)
      } else {
        1
      }
      if (pv < best_p || (pv == best_p && jc > best_jacc)) {
        best_p <- pv
        best_m <- tm
        best_ov <- ov
        best_jacc <- jc
      }
    }

    # Internal edge conservation
    in_b_names <- common[in_b]
    ref_int <- ed_ref[(net_ref$genes[ed_ref$u] %in% in_b_names) &
                      (net_ref$genes[ed_ref$v] %in% in_b_names), , drop = FALSE]
    test_int <- ed_test[(net_test$genes[ed_test$u] %in% in_b_names) &
                        (net_test$genes[ed_test$v] %in% in_b_names), , drop = FALSE]
    u_e <- length(union(ref_int$key, test_int$key))
    i_e <- intersect(ref_int$key, test_int$key)
    e_jacc <- if (u_e > 0L) length(i_e) / u_e else 0
    if (length(i_e) >= 3L) {
      w1 <- ref_int$weight[match(i_e, ref_int$key)]
      w2 <- test_int$weight[match(i_e, test_int$key)]
      wcor <- if (stats::sd(w1) > 0 && stats::sd(w2) > 0) stats::cor(w1, w2) else NA_real_
    } else {
      wcor <- NA_real_
    }

    me_nm <- paste0("ME", b)
    pve_val <- if (me_nm %in% names(me_t$pve)) unname(me_t$pve[[me_nm]]) else NA_real_
    r2_mod <- mean(gene_r2_t[in_b], na.rm = TRUE)

    comps <- c(best_jacc, e_jacc, max(0, wcor), max(0, r2_mod), pve_val)
    comps <- comps[is.finite(comps)]
    pscore <- if (length(comps) > 0L) mean(comps) else 0
    tier <- if (pscore >= 0.5) "strong" else if (pscore >= 0.25) "moderate" else "weak"

    mod_rows[[i]] <- data.frame(
      block = as.integer(b),
      module = paste0("M", b),
      size_ref = as.integer(size_full),
      size_common = as.integer(n_b),
      best_match_block = as.integer(best_m),
      overlap_genes = as.integer(best_ov),
      gene_jaccard = best_jacc,
      hypergeom_pvalue = best_p,
      hypergeom_padj = NA_real_,
      edge_jaccard = e_jacc,
      weight_cor = wcor,
      pve_test = pve_val,
      pred_r2_test = r2_mod,
      preservation_score = pscore,
      tier = tier,
      stringsAsFactors = FALSE
    )
  }

  mod_df <- if (length(mod_rows) > 0L) {
    out <- do.call(rbind, mod_rows)
    out$hypergeom_padj <- stats::p.adjust(out$hypergeom_pvalue, method = "BH")
    out <- out[order(-out$preservation_score, out$block), , drop = FALSE]
    rownames(out) <- NULL
    out
  } else {
    data.frame(
      block = integer(0), module = character(0),
      size_ref = integer(0), size_common = integer(0),
      best_match_block = integer(0), overlap_genes = integer(0),
      gene_jaccard = numeric(0), hypergeom_pvalue = numeric(0),
      hypergeom_padj = numeric(0), edge_jaccard = numeric(0),
      weight_cor = numeric(0), pve_test = numeric(0),
      pred_r2_test = numeric(0), preservation_score = numeric(0),
      tier = character(0), stringsAsFactors = FALSE
    )
  }

  structure(
    list(
      modules = mod_df,
      global = list(
        nmi = pm$nmi,
        ari = pm$ari,
        vi = pm$vi,
        edge_jaccard = glob_jacc,
        edge_weight_cor = glob_wcor,
        mean_r2_test = glob_r2
      ),
      n_common = length(common),
      net_test = net_test
    ),
    class = "gensbm_preservation"
  )
}

#' @noRd
#' @export
print.gensbm_preservation <- function(x, ...) {
  cat(sprintf(
    "<gensbm_preservation: %d shared genes | global NMI = %.3f, ARI = %.3f, edge Jaccard = %.3f, held-out R^2 = %.3f>\n",
    x$n_common, x$global$nmi, x$global$ari, x$global$edge_jaccard, x$global$mean_r2_test
  ))
  if (nrow(x$modules) > 0L) {
    cols <- c("module", "size_common", "gene_jaccard", "hypergeom_padj",
              "edge_jaccard", "pred_r2_test", "preservation_score", "tier")
    out <- x$modules[, cols, drop = FALSE]
    for (nm in c("gene_jaccard", "edge_jaccard", "pred_r2_test", "preservation_score")) {
      out[[nm]] <- round(out[[nm]], 3)
    }
    out$hypergeom_padj <- signif(out$hypergeom_padj, 3)
    print(out, row.names = FALSE)
  }
  invisible(x)
}
