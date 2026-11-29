# Chains of rgraphtool::sample_block_factor() on a cached cohort (1000 top
# genes) or matched noise. Saves a block_factor_posterior.
# Usage: Rscript nested-block-factor-cpp.R <cohort|noise:cohort> <chains> <sweeps> <out_dir> [positive]
args <- commandArgs(trailingOnly = TRUE)
src <- args[1L]; chains <- as.integer(args[2L]); sweeps <- as.integer(args[3L]); out_dir <- args[4L]
positive <- length(args) >= 5L && args[5L] == "positive"
suppressPackageStartupMessages({ library(rgraphtool); library(gensbm) })
cat("rgraphtool", as.character(packageVersion("rgraphtool")), "\n")
cohort <- sub("^noise:", "", src)
ds <- gensbm::load_cached_expression(cohort, cache_dir = Sys.getenv("EXPCOVAR_CACHE_DIR"))
des <- as.matrix(ds$design); rownames(des) <- colnames(ds$vst)
des <- des[, c(TRUE, apply(des[, -1, drop = FALSE], 2, function(z) length(unique(z)) > 1)), drop = FALSE]
genes <- rownames(gensbm::filter_expression_genes(ds$vst, nuisance = des, top_n = 1000L)$expr)
Z <- gensbm:::.residualize(ds$vst[genes, ], design = des)$Z
if (startsWith(src, "noise:")) {
  set.seed(77)
  Z <- matrix(stats::rnorm(length(Z)), nrow(Z), ncol(Z), dimnames = dimnames(Z))
}
set.seed(2026)
t0 <- proc.time()[[3]]
p <- sample_block_factor(Z, positive = positive, sweeps = sweeps, burnin = sweeps, thin = 10L,
                         chains = chains, cores = chains)
p$secs <- proc.time()[[3]] - t0
print(p)
tag <- paste0(gsub("[^A-Za-z0-9]", "_", src), if (positive) "_pos" else "_free")
saveRDS(p, file.path(out_dir, paste0(tag, ".rds")))
cat("done", round(p$secs), "s\n")
