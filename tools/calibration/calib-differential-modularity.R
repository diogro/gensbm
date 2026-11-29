# Calibration of differential_modularity().
#
# Usage: Rscript tools/calibration/calib-differential-modularity.R [reps]
#
# Four modules of 12 genes plus 12 unrelated genes, two conditions. The
# modules are fitted on each dataset with fit_layered_functional_modules()
# and then held fixed over the permutations, as in the function, so this
# checks whether fixing them is harmless.
#   null, equal sizes     same structure in both conditions, 50 + 50 samples
#   null, unequal sizes   same structure, 70 + 30 samples (chance correlation
#                         dilutes modularity more in the smaller condition)
#   null, with covariate  same structure, 50 + 50, a batch projected out
#   one module lost       module 4 holds together in the first condition only
# Under a null the share of p-values below 0.05 should be 0.05, globally and
# per module. global_split_p05 is the split-sample test (split = TRUE): the
# modules are refitted on half the samples and tested on the other half.
suppressMessages(pkgload::load_all(quiet = TRUE))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 200L

B <- 4L; p_b <- 12L; n_noise <- 12L; N <- B * p_b + n_noise
block <- c(rep(seq_len(B), each = p_b), rep(NA_integer_, n_noise))
genes <- sprintf("g%02d", seq_len(N))

simulate <- function(n1, n2, lost = FALSE, batch = FALSE) {
  M <- n1 + n2
  cond <- rep(c("a", "b"), c(n1, n2))
  prog <- rnorm(M)
  f <- t(vapply(seq_len(B), function(k) {
    a <- if (k <= 2L) 0.6 else 0          # modules 1 and 2 share a program
    a * prog + sqrt(1 - a^2) * rnorm(M)
  }, numeric(M)))
  lam <- runif(N, 0.6, 0.85)
  expr <- matrix(rnorm(N * M), N, M)
  for (i in which(!is.na(block))) {
    l <- rep(lam[i], M)
    if (lost && block[i] == 4L) l[cond == "b"] <- 0
    expr[i, ] <- l * f[block[i], ] + sqrt(1 - l^2) * expr[i, ]
  }
  cd <- data.frame(cond = cond, batch = factor(rep(c("x", "y"), length.out = M)))
  if (batch) expr <- expr + outer(rnorm(N), as.numeric(cd$batch == "y"))
  dimnames(expr) <- list(genes, sprintf("s%03d", seq_len(M)))
  rownames(cd) <- colnames(expr)
  list(expr = expr, cd = cd)
}

scen <- list(
  `null, equal sizes` = list(n1 = 50L, n2 = 50L),
  `null, unequal sizes` = list(n1 = 70L, n2 = 30L),
  `null, with covariate` = list(n1 = 50L, n2 = 50L, batch = TRUE),
  `one module lost` = list(n1 = 50L, n2 = 50L, lost = TRUE)
)
out <- list()
for (sn in names(scen)) {
  sc <- scen[[sn]]
  glob <- globs <- numeric(reps); modp <- lostp <- NULL
  for (r in seq_len(reps)) {
    set.seed(r)
    d <- do.call(simulate, sc)
    fit <- fit_layered_functional_modules(
      d$expr, condition = "cond", col_data = d$cd,
      design = if (isTRUE(sc$batch)) ~ batch else NULL,
      chains = 2, sweeps = 60, thin = 5, independent = FALSE, keep_posterior = FALSE
    )
    dm <- differential_modularity(fit, n_perm = 199L, split = TRUE)
    glob[r] <- dm$global$pvalue
    globs[r] <- dm$global$pvalue_split
    # the module holding most genes of simulated module 4
    m4 <- as.integer(names(which.max(table(fit$genes$module[which(block == 4L)]))))
    is4 <- dm$modules$module %in% m4
    lostp <- c(lostp, dm$modules$pvalue[is4])
    modp <- c(modp, dm$modules$pvalue[!is4])
  }
  out[[sn]] <- data.frame(
    scenario = sn, global_p05 = mean(glob < 0.05), global_split_p05 = mean(globs < 0.05),
    module4_p05 = mean(lostp < 0.05), other_modules_p05 = mean(modp < 0.05),
    n_other = length(modp)
  )
}
res <- do.call(rbind, out); rownames(res) <- NULL
cat(sprintf("differential_modularity(), %d reps, 199 permutations; nominal rate 0.05 under a null\n", reps))
print(res, digits = 3)
