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

# First-PC variance fraction of the row-standardized rows of `Zs`.
.pve_first <- function(Zs) {
  if (nrow(Zs) < 2L) return(NA_real_)
  Zc <- Zs - rowMeans(Zs)
  sdv <- sqrt(rowSums(Zc^2))
  Zc <- Zc[sdv > 0, , drop = FALSE] / sdv[sdv > 0]
  if (nrow(Zc) < 2L) return(NA_real_)
  d <- svd(Zc, nu = 0L, nv = 0L)$d
  d[1L]^2 / sum(d^2)
}

# Preservation statistics of one gene set (indices into the common genes).
.preservation_stats <- function(set, b_test_c, ref_e, test_e, Z_t, gene_r2_t, U) {
  n_b <- length(set)
  in_set <- logical(U)
  in_set[set] <- TRUE
  tm_size <- tabulate(b_test_c)
  ov <- tabulate(b_test_c[set], nbins = length(tm_size))
  jc <- ifelse(ov > 0, ov / (n_b + tm_size - ov), 0)
  r_in <- in_set[ref_e$cu] & in_set[ref_e$cv]
  t_in <- in_set[test_e$cu] & in_set[test_e$cv]
  kr <- ref_e$key[r_in]
  kt <- test_e$key[t_in]
  n_un <- length(union(kr, kt))
  inter <- intersect(kr, kt)
  wcor <- NA_real_
  if (length(inter) >= 3L) {
    w1 <- ref_e$weight[r_in][match(inter, kr)]
    w2 <- test_e$weight[t_in][match(inter, kt)]
    if (stats::sd(w1) > 0 && stats::sd(w2) > 0) wcor <- stats::cor(w1, w2)
  }
  c(
    gene_jaccard = max(jc),
    test_edge_density = sum(t_in) / max(1, n_b * (n_b - 1) / 2),
    pve_test = .pve_first(Z_t[set, , drop = FALSE]),
    edge_jaccard = if (n_un > 0L) length(inter) / n_un else 0,
    weight_cor = wcor
  )
}

#' Test whether modules are preserved in a second dataset
#'
#' Tests whether the modules of a reference network (`net_ref`) are found again
#' in an independent dataset (`expr_test`). It combines the agreement of the
#' partitions (NMI, ARI, VI), a hypergeometric test of gene overlap, the
#' overlap of internal edges (Jaccard), the correlation of edge weights, the
#' variance that eigengenes explain in the test data, and how well the
#' reference network predicts held-out expression there (ridge \eqn{R^2}).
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
#' @param min_module_size Minimum number of shared genes per module required to test
#'   preservation (default `3L`).
#' @param ridge_lambda Ridge penalty for predicting held-out expression in
#'   the test data (default `1e-2`).
#' @param n_perm Number of random gene sets per module used to calibrate the
#'   preservation statistics (default `100L`; `0L` skips calibration).
#' @param seed Optional integer seed for the random gene sets.
#' @param ... Further arguments passed to [fit_expression_network()] when
#'   `net_test = NULL`.
#' @details The raw statistics are not comparable across module sizes: for
#'   pure noise, the test-cohort eigengene PVE of a 3-gene module is about
#'   0.4 against 0.05 for a 46-gene module. Each statistic is therefore also
#'   compared with `n_perm` random sets of shared genes of the same size, as in
#'   WGCNA's `modulePreservation()`. `z_gene_jaccard` (best-match gene
#'   overlap), `z_test_edge_density` (fraction of the module's gene pairs
#'   that are edges of the test network) and `z_pve_test` (test-cohort
#'   eigengene PVE) are standardized excesses over that null, and `z_summary`
#'   is their mean. Edge Jaccard and weight correlation of sparse random sets
#'   rest on very few edges, so they are reported raw only. `tier` is `"strong"`
#'   (`z_summary >= 10`), `"moderate"` (`>= 2`) or `"weak"`, following
#'   Langfelder et al. (2011). `hypergeom_pvalue` is the best-matching test
#'   module's overlap p-value, Bonferroni-corrected for the number of test
#'   modules it was chosen from.
#' @return An object of class `"gensbm_preservation"` containing `modules`
#'   (per-module metrics, the uncalibrated `preservation_score`, null-calibrated
#'   `z_*` statistics, `z_summary` and `tier`), `global`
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
                                min_module_size = 3L,
                                ridge_lambda = 1e-2,
                                n_perm = 100L,
                                seed = NULL,
                                ...) {
  .assert_gensbm_network_obj(net_ref)
  min_module_size <- max(2L, as.integer(min_module_size))

  inp_t <- .extract_expr_input(expr_test, col_data = col_data, assay = assay)
  mat_t <- inp_t$expr
  cd_t <- inp_t$col_data
  if (is.null(rownames(mat_t))) {
    stop("expr_test must have gene rownames matching net_ref$genes", call. = FALSE)
  }

  common <- intersect(net_ref$genes, rownames(mat_t))
  if (length(common) < min_module_size) {
    stop(sprintf("Only %d shared genes between reference and test cohorts (need >= %d)",
                 length(common), min_module_size), call. = FALSE)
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
  me_t <- module_eigengenes(Z_t, b_ref_c, min_module_size = min_module_size)

  tab_ref <- table(b_ref_c)
  kept_mods <- sort(as.integer(names(tab_ref)[tab_ref >= min_module_size]))
  test_mods <- sort(unique(b_test_c))
  U <- length(common)

  # Edge tables in common-gene indices for the calibrated statistics.
  ed_test$cu <- match(net_test$genes[ed_test$u], common)
  ed_test$cv <- match(net_test$genes[ed_test$v], common)
  num_key <- function(a, b) (pmin(a, b) - 1) * U + pmax(a, b)
  ref_e <- data.frame(cu = ed_ref$cu, cv = ed_ref$cv, weight = ed_ref$weight,
                      key = num_key(ed_ref$cu, ed_ref$cv))
  test_e <- data.frame(cu = ed_test$cu, cv = ed_test$cv, weight = ed_test$weight,
                       key = num_key(ed_test$cu, ed_test$cv))
  b_test_idx <- match(b_test_c, test_mods)
  n_perm <- max(0L, as.integer(n_perm))
  if (n_perm > 0L && !is.null(seed)) set.seed(as.integer(seed))
  null_cache <- list()
  null_for_size <- function(n_b) {
    key <- as.character(n_b)
    if (is.null(null_cache[[key]])) {
      null_cache[[key]] <<- t(vapply(seq_len(n_perm), function(r) {
        .preservation_stats(sample.int(U, n_b), b_test_idx, ref_e, test_e,
                            Z_t, gene_r2_t, U)
      }, numeric(5)))[, seq_along(z_names), drop = FALSE]
    }
    null_cache[[key]]
  }
  # Statistics calibrated against random gene sets (the first three are
  # summarized; Jaccard / weight correlation of sparse random sets rest on
  # very few edges, so their nulls are too noisy to summarize).
  z_names <- c("gene_jaccard", "test_edge_density", "pve_test")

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
    # The best match was chosen among all test modules.
    best_p <- min(1, best_p * length(test_mods))

    z_vals <- stats::setNames(rep(NA_real_, length(z_names)), paste0("z_", z_names))
    obs <- .preservation_stats(in_b, b_test_idx, ref_e, test_e, Z_t, gene_r2_t, U)
    if (n_perm > 0L) {
      nl <- null_for_size(n_b)
      for (s_i in seq_along(z_names)) {
        nv <- nl[, s_i]
        nv <- nv[is.finite(nv)]
        if (is.finite(obs[s_i]) && length(nv) >= 5L && stats::sd(nv) > 0) {
          z_vals[s_i] <- (obs[s_i] - mean(nv)) / stats::sd(nv)
        }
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
    z_summary <- if (any(is.finite(z_vals))) mean(z_vals, na.rm = TRUE) else NA_real_
    tier <- if (n_perm > 0L) {
      if (!is.finite(z_summary)) {
        NA_character_
      } else if (z_summary >= 10) "strong" else if (z_summary >= 2) "moderate" else "weak"
    } else {
      # uncalibrated legacy tiers
      if (pscore >= 0.5) "strong" else if (pscore >= 0.25) "moderate" else "weak"
    }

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
      test_edge_density = unname(obs[["test_edge_density"]]),
      z_gene_jaccard = z_vals[["z_gene_jaccard"]],
      z_test_edge_density = z_vals[["z_test_edge_density"]],
      z_pve_test = z_vals[["z_pve_test"]],
      z_summary = z_summary,
      tier = tier,
      stringsAsFactors = FALSE
    )
  }

  mod_df <- if (length(mod_rows) > 0L) {
    out <- do.call(rbind, mod_rows)
    out$hypergeom_padj <- stats::p.adjust(out$hypergeom_pvalue, method = "BH")
    out <- if (n_perm > 0L) {
      out[order(-out$z_summary, out$block, na.last = TRUE), , drop = FALSE]
    } else {
      out[order(-out$preservation_score, out$block), , drop = FALSE]
    }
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
      test_edge_density = numeric(0), z_gene_jaccard = numeric(0),
      z_test_edge_density = numeric(0), z_pve_test = numeric(0),
      z_summary = numeric(0),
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
              "edge_jaccard", "pred_r2_test", "preservation_score", "z_summary", "tier")
    out <- x$modules[, intersect(cols, names(x$modules)), drop = FALSE]
    for (nm in intersect(c("gene_jaccard", "edge_jaccard", "pred_r2_test",
                           "preservation_score", "z_summary"), names(out))) {
      out[[nm]] <- round(out[[nm]], 3)
    }
    out$hypergeom_padj <- signif(out$hypergeom_padj, 3)
    print(out, row.names = FALSE)
  }
  invisible(x)
}
