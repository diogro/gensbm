# Summarize nested block-factor chains (nested-block-factor-cohort.R output):
# per cohort and level, blocks, modules of >= 5 genes and their robustness
# between chains (mean best Jaccard against each other chain's final state,
# every chain taking a turn as reference), and within-chain movement.
# Usage: Rscript nested-block-factor-summary.R <dir>
dir <- commandArgs(trailingOnly = TRUE)[1L]
fs <- list.files(dir, "_c[0-9]+\\.rds$", full.names = TRUE)
grp <- sub("_c[0-9]+\\.rds$", "", basename(fs))
nmi <- function(x, y) { t <- table(x, y) / length(x); px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0]))
  if (hx == 0 || hy == 0) return(NA); nz <- t > 0; 2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy) }
robust <- function(parts, min_module_size = 5L) {
  out <- list()
  for (r in seq_along(parts)) {
    p <- parts[[r]]; sz <- table(p); mods <- names(sz)[sz >= min_module_size]
    for (m in mods) {
      mem <- which(p == m)
      j <- vapply(parts[-r], function(q) max(vapply(split(seq_along(q), q), function(o)
        length(intersect(mem, o)) / length(union(mem, o)), 0)), 0)
      out[[length(out) + 1L]] <- data.frame(ref = r, size = length(mem), rob = mean(j))
    }
  }
  do.call(rbind, out)
}
rows <- list()
for (g in unique(grp)) {
  chs <- lapply(fs[grp == g], readRDS)
  N <- length(chs[[1L]]$genes)
  tr <- do.call(rbind, lapply(chs, function(ch) ch$trace[ch$trace[, "sweep"] > max(ch$trace[, "sweep"]) / 2, , drop = FALSE]))
  for (h in 1:3) {
    fin <- lapply(chs, function(ch) ch$samples[[length(ch$samples)]][[h]])
    within <- mean(vapply(chs, function(ch) { s <- ch$samples; mean(vapply(s, function(x) {
      v <- nmi(x[[h]], s[[length(s)]][[h]]); if (is.na(v)) 1 else v }, 0)) }, 0))
    rb <- if (length(chs) > 1L) robust(fin) else NULL
    pair <- if (length(chs) > 1L) mean(combn(length(fin), 2, function(ix) { v <- nmi(fin[[ix[1]]], fin[[ix[2]]]); if (is.na(v)) 1 else v })) else NA
    rows[[length(rows) + 1L]] <- data.frame(
      run = g, chains = length(chs), df = chs[[1L]]$df, level = h,
      B = round(mean(tr[, paste0("B", h)]), 1),
      B_range = paste(range(tr[, paste0("B", h)]), collapse = "-"),
      genes_grouped = if (h == 1L) round(mean(tr[, "genes_grouped"]) / N, 3) else NA,
      modules_ge5 = if (is.null(rb)) NA else round(nrow(rb) / length(chs), 1),
      robust_modules = if (is.null(rb)) NA else round(sum(rb$rob >= 0.8) / length(chs), 1),
      genes_in_robust = if (is.null(rb)) NA else round(sum(rb$size[rb$rob >= 0.8]) / (N * length(chs)), 3),
      rob_wmean = if (is.null(rb) || !nrow(rb)) NA else round(sum(rb$rob * rb$size) / sum(rb$size), 3),
      nmi_chains = round(pair, 3), within_nmi = round(within, 3),
      split_acc = round(sum(tr[, "split"]) / max(1, sum(tr[, "tried_split"])), 4),
      merge_acc = round(sum(tr[, "merge"]) / max(1, sum(tr[, "tried_merge"])), 4),
      mins = round(mean(vapply(chs, `[[`, 0, "secs")) / 60, 1))
  }
}
res <- do.call(rbind, rows)
options(width = 250)
print(res, row.names = FALSE)
write.csv(res, file.path(dir, "summary.csv"), row.names = FALSE)
