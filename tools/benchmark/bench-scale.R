# Scale benchmark: time and peak R memory of the main pipeline stages.
#
# Usage: Rscript tools/benchmark/bench-scale.R N [M] [stages]
#   N       number of genes
#   M       number of samples (default 200)
#   stages  comma-separated subset of: network,layered,diffedges,cilp,modules
# Launch with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 for comparable timings;
# GENSBM_BENCH_THREADS sets rgraphtool's thread count (default 1).
suppressMessages(pkgload::load_all(quiet = TRUE))
n_thr <- as.integer(Sys.getenv("GENSBM_BENCH_THREADS", "1"))
rgraphtool::rgraphtool_set_num_threads(n_thr)
args <- commandArgs(trailingOnly = TRUE)
N <- as.integer(args[1L])
M <- if (length(args) >= 2L) as.integer(args[2L]) else 200L
stages <- if (length(args) >= 3L) strsplit(args[3L], ",")[[1L]] else
  c("network", "layered", "diffedges", "cilp", "modules")

set.seed(1L)
B <- max(4L, N %/% 250L)
blk <- sort(rep_len(seq_len(B), N))
sim <- function(n) {
  f <- matrix(rnorm(B * n), B, n)
  x <- 0.6 * f[blk, , drop = FALSE] + matrix(rnorm(N * n), N, n)
  rownames(x) <- paste0("G", seq_len(N))
  colnames(x) <- paste0("S", seq_len(n))
  x
}
expr <- sim(M)
density <- min(0.05, 20 / N)  # average degree ~20

bench <- function(label, expr_call) {
  invisible(gc(reset = TRUE))
  t <- system.time(val <- force(expr_call))
  g <- gc()
  mem <- sum(g[, ncol(g)])  # "max used" (Mb)
  cat(sprintf("%-12s N=%6d M=%4d threads=%2d  %8.1f s  peak %8.0f MB\n",
              label, N, M, n_thr, t[["elapsed"]], mem))
  invisible(val)
}

net <- NULL
if ("network" %in% stages) {
  net <- bench("network", fit_expression_network(expr, method = "pcor_shrink",
                                                 blocks = "modular", density = density))
}
if ("modules" %in% stages && !is.null(net)) {
  bench("modules", list(module_eigengenes(expr, net$blocks), hub_genes(net)))
}
lg <- NULL
if (any(c("layered", "diffedges") %in% stages)) {
  e2 <- sim(M)
  lg <- bench("layered", build_layered_expression_graph(list(a = expr, b = e2),
                                                        density = density))
}
if ("diffedges" %in% stages && !is.null(lg)) {
  bench("diffedges", differential_edges(lg, n_perm = 20L, seed = 1L))
}
if ("cilp" %in% stages && !is.null(net)) {
  cd <- data.frame(cond = factor(rep(c("a", "b"), length.out = M)))
  bench("cilp_edges", fit_cilp(expr, net, ~ cond, cd, scope = "edges"))
  bench("cilp_blocks", fit_cilp(expr, net, ~ cond, cd, scope = "blocks"))
}
