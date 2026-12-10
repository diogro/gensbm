# Between-condition tests on counts, with the noise filter and unequal depth.
#
# Usage: Rscript tools/calibration/calib-count-layered.R [reps] [cores]
#
# Two conditions of 60 samples with the same co-expression: four modules of
# 20 genes, 40 genes that vary on their own and 80 genes with no biological
# variation (counting noise only), at pseudobulk-like counts (median 8 per
# sample). Each condition is normalized on its own with
# prepare_expression(normalize = "deviance"), so each keeps the genes it can
# tell from counting noise, and the layered fits use the genes kept in both.
#
# The filter selects genes on the same samples the tests then use, and a
# shallower condition has noisier residuals, hence weaker correlations, with
# no change in biology. Neither is replayed by permuting condition labels.
# Scenarios:
#   null, equal depth          same structure, same depth
#   null, b at 1/4 depth       same structure, condition b four times shallower
#   null, 1/4 depth, no filter the same without the noise filter
#   null, b at 0.8 / 1/2 depth the same structure, smaller depth differences
#   null, 1/4 depth, matched   depths matched with match_depth() before normalizing
#   module lost, equal depth   module 4 holds together in condition a only
#   module lost, 1/4 depth     the same with b four times shallower
# Under a null the share of p-values below 0.05 should be 0.05.
suppressMessages(pkgload::load_all(quiet = TRUE))
options(width = 220)
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 100L
cores <- if (length(args) >= 2L) as.integer(args[2L]) else 1L

B <- 4L; p_b <- 20L; n_solo <- 40L; n_flat <- 80L; n_bg <- 1000L
N <- B * p_b + n_solo + n_flat
kind <- rep(c("module", "solo", "flat"), c(B * p_b, n_solo, n_flat))
block <- c(rep(seq_len(B), each = p_b), rep(NA_integer_, n_solo + n_flat))
genes <- sprintf("g%03d", seq_len(N))
n_cond <- 60L; bio_sd <- 0.4

simulate <- function(ratio = 1, lost = FALSE) {
  M <- 2L * n_cond
  cond <- rep(c("a", "b"), each = n_cond)
  f <- matrix(rnorm(B * M), B, M)
  lam <- runif(N, 0.6, 0.85)
  x <- matrix(rnorm(N * M), N, M)
  for (i in which(kind == "module")) {
    l <- rep(lam[i], M)
    if (lost && block[i] == 4L) l[cond == "b"] <- 0
    x[i, ] <- l * f[block[i], ] + sqrt(1 - l^2) * x[i, ]
  }
  x[kind == "flat", ] <- 0
  level <- exp(rnorm(N, log(8), 1))
  depth <- exp(rnorm(M, 0, 0.6)) * ifelse(cond == "b", ratio, 1)
  counts <- matrix(rpois(N * M, outer(level, depth) * exp(bio_sd * x - bio_sd^2 / 2)), N, M,
                   dimnames = list(genes, sprintf("s%03d", seq_len(M))))
  # background genes, only to estimate size factors as in a full dataset
  bg <- matrix(rpois(n_bg * M, outer(exp(rnorm(n_bg, log(30), 1)), depth)), n_bg, M)
  list(counts = counts, bg = bg, cond = cond)
}

one_rep <- function(r, ratio = 1, lost = FALSE, filter = TRUE, thinned = FALSE) {
  set.seed(r)
  d <- simulate(ratio, lost)
  if (thinned) {
    all_counts <- suppressMessages(match_depth(rbind(d$counts, d$bg), d$cond))$counts
    d$counts <- all_counts[seq_len(N), ]
    d$bg <- all_counts[-seq_len(N), ]
  }
  prep <- lapply(c(a = "a", b = "b"), function(cn) {
    j <- d$cond == cn
    sf <- estimate_size_factors(rbind(d$counts[, j], d$bg[, j]))
    suppressWarnings(suppressMessages(prepare_expression(
      d$counts[, j], normalize = "deviance", size_factors = sf,
      max_noise_padj = if (filter) 0.05 else NULL)))$expr
  })
  shared <- intersect(rownames(prep$a), rownames(prep$b))
  sh_kind <- kind[match(shared, genes)]
  out <- data.frame(n_a = nrow(prep$a), n_b = nrow(prep$b), n_shared = length(shared),
                    shared_module = sum(sh_kind == "module"), shared_flat = sum(sh_kind == "flat"),
                    dm_p = NA_real_, dm_split_p = NA_real_, dm_delta = NA_real_,
                    mod_null_p05 = NA_real_, mod_lost_p05 = NA_real_,
                    de_null_p05 = NA_real_, de_null_any = NA, de_lost_power = NA_real_)
  fit <- tryCatch(suppressMessages(fit_layered_functional_modules(
    prep, chains = 2, sweeps = 60, thin = 5, independent = FALSE, keep_posterior = FALSE)),
    error = function(e) NULL)
  dm <- if (is.null(fit)) NULL else
    tryCatch(differential_modularity(fit, n_perm = 199L, split = TRUE), error = function(e) NULL)
  if (!is.null(dm)) {
    out$dm_p <- dm$global$pvalue
    out$dm_split_p <- dm$global$pvalue_split
    out$dm_delta <- dm$global$delta
    if (!is.null(dm$modules) && nrow(dm$modules) > 0L) {
      g4 <- fit$genes$module[match(genes[which(block == 4L)], fit$genes$gene)]
      g4 <- g4[!is.na(g4)]
      m4 <- if (lost && length(g4)) names(which.max(table(g4))) else character()
      is4 <- as.character(dm$modules$module) %in% m4
      if (any(!is4)) out$mod_null_p05 <- mean(dm$modules$pvalue[!is4] < 0.05)
      if (any(is4)) out$mod_lost_p05 <- mean(dm$modules$pvalue[is4] < 0.05)
    }
  }
  de <- tryCatch({
    lg <- suppressMessages(build_layered_expression_graph(prep, density = 0.05))
    differential_edges(lg, n_perm = 100L, seed = r)
  }, error = function(e) NULL)
  if (!is.null(de) && nrow(de) > 0L) {
    b_from <- block[match(de$from_gene, genes)]; b_to <- block[match(de$to_gene, genes)]
    is_true <- lost & !is.na(b_from) & !is.na(b_to) & b_from == 4L & b_to == 4L
    out$de_null_p05 <- mean(de$pvalue[!is_true] < 0.05, na.rm = TRUE)
    out$de_null_any <- any(de$padj[!is_true] <= 0.05, na.rm = TRUE)
    if (any(is_true)) out$de_lost_power <- mean(de$padj[is_true] <= 0.05, na.rm = TRUE)
  }
  out
}

scen <- list(
  `null, equal depth` = list(),
  `null, b at 1/4 depth` = list(ratio = 0.25),
  `null, 1/4 depth, no filter` = list(ratio = 0.25, filter = FALSE),
  `null, b at 0.8 depth` = list(ratio = 0.8),
  `null, b at 1/2 depth` = list(ratio = 0.5),
  `null, 1/4 depth, matched` = list(ratio = 0.25, thinned = TRUE),
  `module lost, equal depth` = list(lost = TRUE),
  `module lost, 1/4 depth` = list(ratio = 0.25, lost = TRUE)
)
res <- lapply(names(scen), function(sn) {
  runs <- parallel::mclapply(seq_len(reps), function(r) do.call(one_rep, c(list(r = r), scen[[sn]])),
                             mc.cores = cores)
  x <- do.call(rbind, runs[vapply(runs, is.data.frame, logical(1))])
  data.frame(
    scenario = sn, reps = nrow(x),
    kept_a = mean(x$n_a), kept_b = mean(x$n_b), shared = mean(x$n_shared),
    shared_module = mean(x$shared_module), shared_flat = mean(x$shared_flat),
    dm_p05 = mean(x$dm_p < 0.05, na.rm = TRUE),
    dm_split_p05 = mean(x$dm_split_p < 0.05, na.rm = TRUE),
    dm_delta = mean(x$dm_delta, na.rm = TRUE),
    mod_null_p05 = mean(x$mod_null_p05, na.rm = TRUE),
    mod_lost_p05 = mean(x$mod_lost_p05, na.rm = TRUE),
    de_null_p05 = mean(x$de_null_p05, na.rm = TRUE),
    de_null_any = mean(x$de_null_any, na.rm = TRUE),
    de_lost_power = mean(x$de_lost_power, na.rm = TRUE),
    failed = mean(is.na(x$dm_p))
  )
})
res <- do.call(rbind, res)
cat(sprintf("%d reps; nominal rate 0.05 under a null. dm: differential_modularity(), de: differential_edges()\n",
            reps))
print(res, digits = 3, row.names = FALSE)
