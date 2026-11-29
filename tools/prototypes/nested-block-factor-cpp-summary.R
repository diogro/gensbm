# Summarize block_factor_posterior files (nested-block-factor-cpp.R output):
# per run and level, groups, robust modules (>= 5 genes, robustness >= 0.8
# between chains) and the share of genes in them. Chains are represented
# by their consensus partition; the last-sample version and two halves of
# the chains are reported to show how steady the measure is.
# Usage: Rscript nested-block-factor-cpp-summary.R <dir>
suppressPackageStartupMessages(library(rgraphtool))
dir <- commandArgs(trailingOnly = TRUE)[1L]
nmi <- function(x, y) { t <- table(x, y) / length(x); px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA); nz <- t > 0; 2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy) }
share <- function(p, h, sample = "consensus", N = length(p$items)) {
  rb <- block_factor_robustness(p, level = h, sample = sample)
  c(modules = nrow(rb) / length(p$chains), robust = sum(rb$robustness >= 0.8) / length(p$chains),
    genes = sum(rb$size[rb$robustness >= 0.8]) / (N * length(p$chains)),
    wmean = if (nrow(rb)) sum(rb$robustness * rb$size) / sum(rb$size) else NA)
}
sub_chains <- function(p, idx) { p$chains <- p$chains[idx]; p }
rows <- list()
for (f in list.files(dir, "\\.rds$", full.names = TRUE)) {
  p <- readRDS(f); N <- length(p$items); nc <- length(p$chains)
  tr <- do.call(rbind, lapply(p$chains, function(ch) ch$trace[ch$trace[, "sweep"] > max(ch$trace[, "sweep"]) / 2, , drop = FALSE]))
  for (h in seq_len(p$levels)) {
    if (nc < 2L) next
    cs <- share(p, h); ls <- share(p, h, "last")
    half <- if (nc >= 4L) c(share(sub_chains(p, seq(1L, nc, by = 2L)), h)[["genes"]],
                            share(sub_chains(p, seq(2L, nc, by = 2L)), h)[["genes"]]) else c(NA, NA)
    labs <- lapply(seq_len(nc), function(k) block_factor_labels(p, h, k, sample = "consensus"))
    pair <- mean(combn(nc, 2, function(ix) { v <- nmi(labs[[ix[1]]], labs[[ix[2]]]); if (is.na(v)) 1 else v }))
    rows[[length(rows) + 1L]] <- data.frame(
      run = sub("\\.rds$", "", basename(f)), chains = nc, df = p$df, level = h,
      B = round(mean(tr[, paste0("B", h)]), 1), B_range = paste(range(tr[, paste0("B", h)]), collapse = "-"),
      modules_ge5 = round(cs[["modules"]], 1), robust = round(cs[["robust"]], 1),
      genes_in_robust = round(cs[["genes"]], 3), half_a = round(half[1L], 3), half_b = round(half[2L], 3),
      genes_last_sample = round(ls[["genes"]], 3), rob_wmean = round(cs[["wmean"]], 3),
      nmi_chains = round(pair, 3), mins = round(p$secs / 60, 1))
  }
}
res <- do.call(rbind, rows)
options(width = 250)
print(res, row.names = FALSE)
write.csv(res, file.path(dir, "summary.csv"), row.names = FALSE)
