# Calibration of differential_expression(method = "block_eb").
#
# Usage: Rscript tools/calibration/calib-block-eb.R [reps]
# Null: no DE. Reports the fraction of genes with eb_lfsr < 0.05 and with
#   padj < 0.05 (the latter should be ~0 under FDR control).
# Alternative: random gene effects with block-level means. Reports, among
#   genes with eb_lfsr < 0.05, the fraction whose estimated sign is wrong
#   (should be <= ~0.05), and the fraction of genes called.
suppressMessages(pkgload::load_all(quiet = TRUE))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 20L

N <- 400L; M <- 40L; B <- 8L
blocks <- rep(seq_len(B), each = N / B)
genes <- paste0("G", seq_len(N))
net <- structure(
  list(genes = genes, n_genes = N, blocks = blocks,
       graph = rgraphtool::graph_create(N, directed = FALSE),
       edges = data.frame(from = integer(0), to = integer(0)),
       state = list(blocks = blocks)),
  class = "gensbm_network"
)
cd <- data.frame(cond = factor(rep(c("a", "b"), each = M / 2)))

run <- function(effect_fun) {
  res <- vector("list", reps)
  for (r in seq_len(reps)) {
    set.seed(r)
    beta <- effect_fun()
    expr <- matrix(rnorm(N * M), N, M, dimnames = list(genes, NULL)) +
      outer(beta, as.numeric(cd$cond == "b"))
    de <- differential_expression(expr, net, ~ cond, cd, method = "block_eb")$genes
    de <- de[match(genes, de$gene), ]
    called <- de$eb_lfsr < 0.05
    res[[r]] <- data.frame(
      frac_lfsr05 = mean(called),
      frac_padj05 = mean(de$padj < 0.05),
      wrong_sign_among_called = if (any(called & beta != 0)) {
        mean(sign(de$effect[called & beta != 0]) != sign(beta[called & beta != 0]))
      } else NA_real_
    )
  }
  colMeans(do.call(rbind, res), na.rm = TRUE)
}

null <- run(function() rep(0, N))
alt <- run(function() {
  mu_b <- rnorm(B, 0, 0.4)
  mu_b[blocks] + rnorm(N, 0, 0.25)
})
print(rbind(null = null, alternative = alt), digits = 3)
