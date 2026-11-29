# One chain of the nested block-factor sampler on a cached cohort (1000 top
# genes, as in phase B) or on matched noise (same genes x df, i.i.d.).
# Usage: Rscript nested-block-factor-cohort.R <cohort|noise:cohort> <chain> <sweeps> <out_dir> [positive]
args <- commandArgs(trailingOnly = TRUE)
src <- args[1L]; chain <- as.integer(args[2L]); sweeps <- as.integer(args[3L]); out_dir <- args[4L]
positive <- length(args) >= 5L && args[5L] == "positive"
.here <- local({ fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1L]))) else "." })
source(file.path(.here, "nested-block-factor.R"))
suppressPackageStartupMessages(library(gensbm))
cohort <- sub("^noise:", "", src)
ds <- gensbm::load_cached_expression(cohort, cache_dir = Sys.getenv("EXPCOVAR_CACHE_DIR"))
des <- as.matrix(ds$design); rownames(des) <- colnames(ds$vst)
des <- des[, c(TRUE, apply(des[, -1, drop = FALSE], 2, function(z) length(unique(z)) > 1)), drop = FALSE]
genes <- rownames(gensbm::filter_expression_genes(ds$vst, nuisance = des, top_n = 1000L)$expr)
Z <- gensbm:::.residualize(ds$vst[genes, ], design = des)$Z
if (startsWith(src, "noise:")) {
  set.seed(500L + chain)
  Z <- matrix(stats::rnorm(length(Z)), nrow(Z), ncol(Z), dimnames = dimnames(Z))
}
Z <- Z / sqrt(rowSums(Z^2) / ncol(Z))
cat(src, chain, ": genes", nrow(Z), " df", ncol(Z), " positive", positive, "\n")
set.seed(1000L * chain + 7L)
t0 <- proc.time()[[3]]
ch <- nbf_chain(Z, blocks = NULL, L = 3L, sweeps = sweeps, burnin = sweeps, thin = 5L,
                positive = positive, verbose = 10L)
ch$secs <- proc.time()[[3]] - t0
ch$genes <- rownames(Z); ch$df <- ncol(Z)
ch$state$Z <- NULL
tag <- paste0(gsub("[^A-Za-z0-9]", "_", src), if (positive) "_pos" else "", "_c", chain)
saveRDS(ch, file.path(out_dir, paste0(tag, ".rds")))
cat("done", round(ch$secs), "s\n")
