# Summary of outputs of functional-convergence.R: the log posterior over the
# run and its spread between and within chains, accepted moves, and, per
# level, the agreement (adjusted Rand index over groups of five or more
# genes) between single states, between chain consensus partitions, and
# between the consensus pooled over two halves of the chains.
# Usage: Rscript functional-convergence-summary.R <out.rds> [<out.rds> ...]
suppressMessages(library(rgraphtool))
ari <- function(a, b) { ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  t <- table(a, b); n <- sum(t); s <- sum(choose(t, 2)); sa <- sum(choose(rowSums(t), 2)); sb <- sum(choose(colSums(t), 2))
  e <- sa * sb / choose(n, 2); (s - e) / ((sa + sb) / 2 - e) }
big <- function(v, k = 5L) { tb <- table(v); v[v %in% as.integer(names(tb)[tb < k])] <- NA; v }
cons <- function(mats) { labs <- unlist(lapply(mats, function(m) lapply(seq_len(ncol(m)), function(j) match(m[, j], unique(m[, j])))), recursive = FALSE)
  mode_consensus(partition_mode_state(labs, relabel = TRUE, nested = FALSE)) }
pm <- function(parts) { n <- length(parts); v <- NULL; for (i in 1:(n - 1)) for (j in (i + 1):n) v <- c(v, ari(big(parts[[i]]), big(parts[[j]]))); mean(v) }
for (f in commandArgs(TRUE)) {
  r <- readRDS(f); if (!is.null(r$error)) { cat(f, r$error, "\n"); next }
  lp <- sapply(r$log_prob, rowSums); ns <- nrow(lp); nch <- ncol(lp)
  cat(sprintf("\n=== %s: %d chains x %d sweeps, %.0f min\n", basename(f), nch, ns, r$elapsed / 60))
  win <- (seq_len(ns) - 1) %/% (ns %/% 8)
  wm <- apply(lp, 2, function(x) tapply(x, win, mean))
  cat("log posterior by eighth of the run: mean over chains\n "); cat(round(rowMeans(wm)), "\n sd between chains\n "); cat(round(apply(wm, 1, sd)), "\n")
  late <- (ns %/% 2 + 1):ns
  cat(sprintf("second half: sd within chain %.0f, sd between %.0f, range %.0f\n", mean(apply(lp[late, ], 2, sd)), sd(colMeans(lp[late, ])), diff(range(colMeans(lp[late, ])))))
  tr <- sapply(r$trace, function(t) colMeans(t[late, intersect(c(paste0("B", 1:6), "split", "merge", "reshuffle", "split_upper", "merge_upper", "reshuffle_upper", "skipped"), colnames(t))]))
  print(round(rowMeans(tr), 3))
  A <- r$labels_all; nk <- dim(A[[1]])[3]
  for (part in list(c(nk %/% 4 + 1, nk %/% 2), c(nk %/% 2 + 1, nk))) {
    w <- seq(part[1], part[2], by = max(1, (part[2] - part[1]) %/% 50))
    for (h in seq_len(dim(A[[1]])[2])) {
      cs <- lapply(A, function(a) cons(list(a[, h, w])))
      last <- lapply(A, function(a) a[, h, part[2]])
      hh <- nch %/% 2; pp <- NULL
      for (rep in 1:3) { set.seed(rep); ix <- sample(nch); pp <- c(pp, ari(big(cons(lapply(A[ix[1:hh]], function(a) a[, h, w[seq(1, length(w), by = 4)]]))), big(cons(lapply(A[ix[(hh + 1):nch]], function(a) a[, h, w[seq(1, length(w), by = 4)]]))))) }
      cat(sprintf("samples %d-%d level %d: groups>=5 %.1f, genes in them %.2f; ARI single states %.2f, chain consensus %.2f, pooled halves %.2f\n",
                  part[1], part[2], h, mean(sapply(cs, function(v) sum(table(v) >= 5))), mean(sapply(cs, function(v) mean(!is.na(big(v))))), pm(last), pm(cs), mean(pp)))
    }
  }
  sz <- sapply(A, function(a) { s <- table(a[, 1, nk]); c(singletons = sum(s == 1), pairs = sum(s == 2), s3_4 = sum(s >= 3 & s <= 4), s5_19 = sum(s >= 5 & s < 20), s20plus = sum(s >= 20), largest = max(s)) })
  cat("level-1 block sizes at the end:\n"); print(round(rowMeans(sz), 1))
}
