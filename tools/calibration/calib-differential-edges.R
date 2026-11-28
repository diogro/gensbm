# Null calibration and power of differential_edges().
#
# Usage: Rscript tools/calibration/calib-differential-edges.R [reps] [n_perm]
# Reports, per scenario, the fraction of tested edges with p < 0.05 (should be
# ~0.05 under the null), the fraction of replicates with any BH-significant
# edge (FDR control implies <= ~0.05 under the global null), the mean false
# discovery proportion (<= ~0.05), and power to detect truly changed edges.
# `fisher_frac_p05` is the same rate for the analytic Fisher-z test
# (n_perm = 0), for comparison. `null_union` measures 6 extra genes in each
# condition (genes = "union"); only the shared-gene tests count there.
suppressMessages(pkgload::load_all(quiet = TRUE))
options(width = 200)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 30L
n_perm <- if (length(args) >= 2L) as.integer(args[2L]) else 100L

make_omega <- function(N, flip = integer(0)) {
  Om <- matrix(0, N, N)
  half <- N / 2
  for (g in list(seq_len(half), half + seq_len(half))) {
    for (k in seq_along(g)) {
      i <- g[k]
      j <- g[(k %% length(g)) + 1L]
      Om[i, j] <- Om[j, i] <- -0.35
    }
  }
  for (e in flip) {
    i <- e
    j <- e + 1L
    Om[i, j] <- Om[j, i] <- -Om[i, j]
  }
  diag(Om) <- rowSums(abs(Om)) + 0.3
  Om
}
sim <- function(Om, n) {
  x <- t(matrix(rnorm(n * nrow(Om)), n) %*% chol(solve(Om)))
  rownames(x) <- paste0("G", seq_len(nrow(Om)))
  x
}

N <- 40L
flip_edges <- c(1L, 3L, 5L, 7L, 9L)  # pairs (1,2), (3,4), ...
scen <- list(
  null_equal   = list(na = 60L,  nb = 60L,  flip = integer(0)),
  null_unequal = list(na = 25L,  nb = 250L, flip = integer(0)),
  alt_equal    = list(na = 80L,  nb = 80L,  flip = flip_edges),
  alt_unequal  = list(na = 40L,  nb = 200L, flip = flip_edges),
  null_union   = list(na = 60L,  nb = 60L,  flip = integer(0), extra = 6L)
)

out <- list()
for (nm in names(scen)) {
  sc <- scen[[nm]]
  frac05 <- any_sig <- power <- fisher05 <- fdp <- numeric(reps)
  for (r in seq_len(reps)) {
    set.seed(1000L + r)
    ex <- if (is.null(sc$extra)) 0L else sc$extra
    a <- sim(make_omega(N + 2L * ex), sc$na)
    b <- sim(make_omega(N + 2L * ex, sc$flip), sc$nb)
    if (ex > 0L) {
      a <- a[-(N + ex + seq_len(ex)), , drop = FALSE]  # b-only genes missing from a
      b <- b[-(N + seq_len(ex)), , drop = FALSE]       # a-only genes missing from b
    }
    lg <- build_layered_expression_graph(list(a = a, b = b), density = 0.06,
                                         genes = if (ex > 0L) "union" else "intersect")
    de <- differential_edges(lg, n_perm = n_perm, seed = r)
    de_f <- differential_edges(lg, n_perm = 0L)
    de <- de[de$measured == "both", , drop = FALSE]
    de_f <- de_f[de_f$measured == "both", , drop = FALSE]
    true_ch <- paste(sc$flip, sc$flip + 1L)
    key <- paste(pmin(de$from, de$to), pmax(de$from, de$to))
    is_true <- key %in% true_ch
    frac05[r] <- mean(de$pvalue[!is_true] < 0.05)
    fisher05[r] <- mean(de_f$pvalue[!(paste(pmin(de_f$from, de_f$to), pmax(de_f$from, de_f$to)) %in% true_ch)] < 0.05)
    any_sig[r] <- any(de$padj[!is_true] <= 0.05)
    power[r] <- if (any(is_true)) mean(de$padj[is_true] <= 0.05) else NA
    n_disc <- sum(de$padj <= 0.05)
    fdp[r] <- if (n_disc > 0L) sum(de$padj[!is_true] <= 0.05) / n_disc else 0
  }
  out[[nm]] <- data.frame(
    scenario = nm, reps = reps,
    frac_p05_null_edges = mean(frac05),
    fisher_frac_p05 = mean(fisher05),
    frac_reps_any_false_sig = mean(any_sig),
    mean_fdp = mean(fdp),
    power = mean(power)
  )
}
res <- do.call(rbind, out)
print(res, row.names = FALSE, digits = 3, width = 200)
invisible(res)
