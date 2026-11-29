# Calibration of direct_vs_propagated_de() on genes with no direct effect.
#
# Usage: Rscript tools/calibration/calib-direct-de.R [reps]
#
# Four groups of 12 genes, sparse direct links within groups, none between.
# The treatment acts on one hub gene in groups 1 and 2, on every gene of
# group 3 (alternating signs), and on no gene of group 4. A gene with no
# direct effect should have a uniform direct p-value, so the share with
# p < 0.05 should be 0.05.
#
# Arms, differing only in where the conditioning neighbours come from. The
# first four use cross_fit = FALSE, to condition on the given edges:
#   same     edges selected (top |partial correlation|) on the tested samples
#   indep    edges selected the same way on an independent sample
#   oracle   the true edges
#   same, global null   as "same", with no treatment effect anywhere
#   crossfit the function's default: the "same" network is given, and the
#            edges of each fold are re-selected on the other samples, twice
#            as many as the network has (edge_factor = 2)
#   crossfit, 1x   the same with edge_factor = 1
# For "crossfit", shifted_neighbour refers to the given network's edges.
# Genes are split by whether a conditioning neighbour has a mean shift.
suppressMessages(pkgload::load_all(quiet = TRUE))
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 200L

B <- 4L; p_b <- 12L; N <- B * p_b; M <- 200L; density <- 0.12
group <- rep(seq_len(B), each = p_b)
genes <- paste0("G", seq_len(N))
cond <- factor(rep(c("control", "treated"), each = M / 2L))
cd <- data.frame(condition = cond)

make_net <- function(from, to, weight) {
  structure(
    list(genes = genes, n_genes = N, blocks = group,
         graph = rgraphtool::graph_create(N, directed = FALSE),
         edges = data.frame(from = from, to = to, weight = weight),
         state = list(blocks = group)),
    class = "gensbm_network"
  )
}
select_net <- function(expr, cols = seq_len(M)) {
  res <- project_fixed_effects(expr[, cols], ~ condition, col_data = cd[cols, , drop = FALSE])$residuals
  pc <- rgraphtool::shrink_pcor(res, matrix = TRUE)$matrix
  ut <- which(upper.tri(pc), arr.ind = TRUE)
  w <- pc[ut]
  keep <- order(abs(w), decreasing = TRUE)[seq_len(round(density * nrow(ut)))]
  make_net(ut[keep, 1L], ut[keep, 2L], w[keep])
}
simulate <- function(Sig, delta_mu) {
  e <- t(matrix(rnorm(M * N), M, N) %*% chol(Sig)) + outer(delta_mu, as.numeric(cond == "treated"))
  dimnames(e) <- list(genes, paste0("S", seq_len(M)))
  e
}

rows <- list()
power <- list()
for (r in seq_len(reps)) {
  set.seed(r)
  Om <- matrix(0, N, N)
  for (b in seq_len(B)) {
    pr <- utils::combn(which(group == b), 2L)
    lk <- pr[, runif(ncol(pr)) < 0.3, drop = FALSE]
    Om[t(lk)] <- Om[t(lk[2:1, , drop = FALSE])] <- -0.2
  }
  diag(Om) <- rowSums(abs(Om)) + 0.15
  Sig <- solve(Om)
  deg <- rowSums(Om != 0) - 1
  drivers <- c(which(group == 1L)[which.max(deg[group == 1L])],
               which(group == 2L)[which.max(deg[group == 2L])])
  delta_eta <- numeric(N)
  delta_eta[drivers] <- c(1.6, -1.6)
  delta_eta[group == 3L] <- ifelse(seq_len(p_b) %% 2L == 1L, 1.6, -1.6)
  delta_mu <- as.numeric(Sig %*% delta_eta)

  expr <- simulate(Sig, delta_mu)
  true_ed <- which(upper.tri(Om) & Om != 0, arr.ind = TRUE)
  nets <- list(
    same = select_net(expr),
    indep = select_net(simulate(Sig, delta_mu)),
    oracle = make_net(true_ed[, 1L], true_ed[, 2L], -Om[true_ed])
  )
  expr0 <- simulate(Sig, numeric(N))
  arms <- c(lapply(nets, function(n) list(net = n, expr = expr, shift = delta_mu)),
            list(`same, global null` = list(net = select_net(expr0), expr = expr0, shift = numeric(N))))
  for (a in names(arms)) {
    arm <- arms[[a]]
    g <- direct_vs_propagated_de(arm$expr, arm$net, design = ~ condition, col_data = cd,
                                 contrast = c("condition", "treated", "control"),
                                 cross_fit = FALSE)$genes
    g <- g[match(genes, g$gene), ]
    ed <- arm$net$edges
    shifted_nb <- vapply(seq_len(N), function(i) {
      nb <- c(ed$to[ed$from == i], ed$from[ed$to == i])
      any(abs(arm$shift[nb]) > 0.5)
    }, logical(1))
    null_direct <- if (a == "same, global null") rep(TRUE, N) else delta_eta == 0
    rows[[length(rows) + 1L]] <- data.frame(
      arm = a, gene_group = ifelse(group == 4L, "group 4", "groups 1-3"),
      shifted_neighbour = shifted_nb, p = g$direct_pvalue,
      conditioned = g$n_neighbors > 0L
    )[null_direct, ]
  }

  # cross-fitting inside the function, given the same network
  ed <- nets$same$edges
  shifted_nb <- vapply(seq_len(N), function(i) {
    nb <- c(ed$to[ed$from == i], ed$from[ed$to == i])
    any(abs(delta_mu[nb]) > 0.5)
  }, logical(1))
  for (a in c("crossfit", "crossfit, 1x")) {
    g <- direct_vs_propagated_de(expr, nets$same, design = ~ condition, col_data = cd,
                                 contrast = c("condition", "treated", "control"), seed = r,
                                 edge_factor = if (a == "crossfit") 2 else 1)$genes
    g <- g[match(genes, g$gene), ]
    if (a == "crossfit") p_cf <- g$direct_pvalue
    rows[[length(rows) + 1L]] <- data.frame(
      arm = a, gene_group = ifelse(group == 4L, "group 4", "groups 1-3"),
      shifted_neighbour = shifted_nb, p = g$direct_pvalue, conditioned = g$n_neighbors > 0L
    )[delta_eta == 0, ]
  }
  # power on the genes the treatment acts on
  truth <- delta_eta != 0
  g_same <- direct_vs_propagated_de(expr, nets$same, design = ~ condition, col_data = cd,
                                    contrast = c("condition", "treated", "control"),
                                    cross_fit = FALSE)$genes
  g_same <- g_same[match(genes, g_same$gene), ]
  power[[length(power) + 1L]] <- c(same = mean(g_same$direct_pvalue[truth] < 0.05),
                                   crossfit = mean(p_cf[truth] < 0.05))
}
res <- do.call(rbind, rows)
res <- res[res$conditioned, ]
res$arm <- factor(res$arm, levels = c("same", "indep", "oracle", "same, global null", "crossfit, 1x", "crossfit"))
out <- aggregate(p ~ shifted_neighbour + gene_group + arm, data = res,
                 FUN = function(p) c(n = length(p), rate_p05 = mean(p < 0.05), rate_p001 = mean(p < 0.001)))
out <- cbind(out[, 1:3], as.data.frame(out$p))
out$se_p05 <- sqrt(out$rate_p05 * (1 - out$rate_p05) / out$n)
cat(sprintf("direct_vs_propagated_de() on genes with no direct effect, %d reps; nominal rate_p05 = 0.05\n", reps))
print(out, row.names = FALSE, digits = 3)
cat("\nPower at p < 0.05 on genes the treatment acts on:\n")
print(round(colMeans(do.call(rbind, power)), 3))
