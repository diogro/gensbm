# Phase B go/no-go driver for the block-factor prototype.
# Usage: Rscript tools/prototypes/block-factor-gonogo.R <source> [B_max] [out_dir]
#   <source>: a cached cohort id (needs EXPCOVAR_CACHE_DIR; 1000 top genes) or
#   sim:<scenario> for a simulator from tools/calibration/lib-networks.R.
# For each variant (single membership; overlap = second factor allowed):
# divisive path to B_max, B chosen by description length, starts at that B,
# robustness among fits within `near` nats of the best.
args <- commandArgs(trailingOnly = TRUE)
src <- args[1]; B_max <- if (length(args) >= 2) as.integer(args[2]) else 100L
out_dir <- if (length(args) >= 3) args[3] else tempdir()
near <- 100
.here <- local({ fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1L]))) else "tools/prototypes" })
suppressPackageStartupMessages(library(gensbm)); options(width = 200)
source(file.path(.here, "block-factor.R"))
if (startsWith(src, "sim:")) {
  source(file.path(.here, "..", "calibration", "lib-networks.R"))
  set.seed(7)
  sim <- switch(sub("^sim:", "", src),
    assortative = sim_block_factor(200L, M = 200L),
    overlap = sim_block_factor(200L, M = 200L, overlap = 0.3),
    gradient = sim_gradient(200L, M = 200L),
    noise = sim_noise(200L, df = 50L))
  Z <- bf_residuals(sim$X); truth <- sim$truth$blocks
} else {
  ds <- gensbm::load_cached_expression(src, cache_dir = Sys.getenv("EXPCOVAR_CACHE_DIR"))
  des <- as.matrix(ds$design); rownames(des) <- colnames(ds$vst)
  des <- des[, c(TRUE, apply(des[, -1, drop = FALSE], 2, function(z) length(unique(z)) > 1)), drop = FALSE]
  genes <- rownames(gensbm::filter_expression_genes(ds$vst, nuisance = des, top_n = 1000L)$expr)
  Z <- bf_residuals(ds$vst[genes, ], design = des); truth <- NULL
}
nmi <- function(x, y) { if (is.null(y)) return(NA); t <- table(x, y) / length(x); px <- rowSums(t); py <- colSums(t)
  hx <- -sum(px[px > 0] * log(px[px > 0])); hy <- -sum(py[py > 0] * log(py[py > 0])); if (hx == 0 || hy == 0) return(NA)
  nz <- t > 0; 2 * sum(t[nz] * log(t[nz] / outer(px, py)[nz])) / (hx + hy) }
cat(src, ": genes", nrow(Z), " df", ncol(Z), "\n")
rows <- list(); keep <- list()
for (ov in c(FALSE, TRUE)) {
  tag <- if (ov) "overlap" else "single"
  set.seed(1); t0 <- proc.time()[[3]]
  path <- bf_path(Z, B_max = min(B_max, nrow(Z) %/% 5L), overlap = ov, verbose = TRUE)
  dl <- sapply(path, `[[`, "dl")
  B <- which.min(dl)
  st <- bf_starts(Z, B, n_random = 3L, overlap = ov,
                  extra = list(path = path[[B]]$blocks))
  dls <- sapply(st, `[[`, "dl"); best <- which.min(dls)
  near_ok <- which(dls - min(dls) <= near)
  rob <- bf_robustness(lapply(st[near_ok], `[[`, "blocks"), ref = which(near_ok == best))
  # across all starts too: with one near-optimal fit, `rob` is trivially 1
  rob_all <- bf_robustness(lapply(st, `[[`, "blocks"), ref = best)
  rows[[tag]] <- data.frame(source = src, variant = tag, B = B, B_path_max = length(path),
    B_at_max = B == length(path), dl_B1_minus_min = round(dl[1] - min(dl)),
    starts_dl_gap = paste(round(sort(dls - min(dls))), collapse = ";"), n_near = length(near_ok),
    best_start = names(st)[best], robust_modules = sum(rob$robustness >= 0.8), modules = nrow(rob),
    genes_in_robust = sum(rob$size[rob$robustness >= 0.8]),
    robustness_wmean = if (length(near_ok) > 1L) round(sum(rob$robustness * rob$size) / sum(rob$size), 3) else NA,
    robustness_all_starts = round(sum(rob_all$robustness * rob_all$size) / sum(rob_all$size), 3),
    robust_modules_all = sum(rob_all$robustness >= 0.8),
    second_loadings = st[[best]]$n_second, nmi_truth = round(nmi(st[[best]]$blocks, truth), 3),
    secs = round(proc.time()[[3]] - t0))
  print(rows[[tag]])
  cat("  DL by B (minus min), every 5th:", round((dl - min(dl))[seq(1, length(dl), by = 5)]), "\n")
  keep[[tag]] <- list(dl_path = dl, starts_dl = dls, best = st[[best]][c("blocks", "second", "B", "Theta", "dl")])
}
out <- do.call(rbind, rows)
write.csv(out, file.path(out_dir, paste0(gsub("[^A-Za-z0-9]", "_", src), ".csv")), row.names = FALSE)
saveRDS(keep, file.path(out_dir, paste0(gsub("[^A-Za-z0-9]", "_", src), ".rds")))
