# Summarize block_factor_posterior files (nested-block-factor-cpp.R output):
# per run and level, groups, robust modules (>= 5 genes, robustness >= 0.8
# between chains) and the share of genes in them, plus agreement of chains.
# Usage: Rscript nested-block-factor-cpp-summary.R <dir>
suppressPackageStartupMessages(library(rgraphtool))
dir <- commandArgs(trailingOnly = TRUE)[1L]
nmi <- function(x, y) { t <- table(x, y) / length(x); px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA); nz <- t > 0; 2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy) }
rows <- list()
for (f in list.files(dir, "\\.rds$", full.names = TRUE)) {
  p <- readRDS(f); N <- length(p$items); nc <- length(p$chains)
  tr <- do.call(rbind, lapply(p$chains, function(ch) ch$trace[ch$trace[, "sweep"] > max(ch$trace[, "sweep"]) / 2, , drop = FALSE]))
  for (h in seq_len(p$levels)) {
    rb <- if (nc > 1L) block_factor_robustness(p, level = h) else NULL
    labs <- lapply(seq_len(nc), function(k) block_factor_labels(p, h, k))
    pair <- if (nc > 1L) mean(combn(nc, 2, function(ix) { v <- nmi(labs[[ix[1]]], labs[[ix[2]]]); if (is.na(v)) 1 else v })) else NA
    # within-chain movement: NMI of each kept sample to the chain's last
    within <- mean(vapply(seq_len(nc), function(k) { s <- p$chains[[k]]$samples
      mean(vapply(s, function(x) { v <- nmi(x[, h], s[[length(s)]][, h]); if (is.na(v)) 1 else v }, 0)) }, 0))
    rows[[length(rows) + 1L]] <- data.frame(
      run = sub("\\.rds$", "", basename(f)), chains = nc, df = p$df, level = h,
      B = round(mean(tr[, paste0("B", h)]), 1), B_range = paste(range(tr[, paste0("B", h)]), collapse = "-"),
      genes_grouped = if (h == 1L) round(mean(tr[, "genes_grouped"]) / N, 3) else NA,
      modules_ge5 = if (is.null(rb)) NA else round(nrow(rb) / nc, 1),
      robust = if (is.null(rb)) NA else round(sum(rb$robustness >= 0.8) / nc, 1),
      genes_in_robust = if (is.null(rb)) NA else round(sum(rb$size[rb$robustness >= 0.8]) / (N * nc), 3),
      rob_wmean = if (is.null(rb) || !nrow(rb)) NA else round(sum(rb$robustness * rb$size) / sum(rb$size), 3),
      nmi_chains = round(pair, 3), within_nmi = round(within, 3),
      mins = round(p$secs / 60, 1))
  }
}
res <- do.call(rbind, rows)
options(width = 250)
print(res, row.names = FALSE)
write.csv(res, file.path(dir, "summary.csv"), row.names = FALSE)
