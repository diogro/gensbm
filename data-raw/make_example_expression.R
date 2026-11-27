## Reproducible generator for `data/example_expression.rda`
## Preserves the exact schema, gene names, sample IDs, metadata columns,
## gene sets, primary block assignments, and bridge TFs documented in R/data.R.

pkg_dir <- normalizePath(".", mustWork = TRUE)
pkgload::load_all(pkg_dir, quiet = TRUE)
data("example_expression", package = "gensbm", envir = environment())

make_reg_adj <- function(n, deg) {
  repeat {
    A <- matrix(0, n, n)
    for (i in seq_len(n)) {
      j <- (i %% n) + 1L
      A[i, j] <- 1
      A[j, i] <- 1
    }
    cur_deg <- 2L
    ok <- TRUE
    while (cur_deg < deg) {
      added <- FALSE
      for (att in seq_len(80L)) {
        perm <- sample(seq_len(n))
        pairs <- matrix(perm, ncol = 2L)
        if (all(A[pairs] == 0)) {
          A[pairs] <- 1
          A[pairs[, 2:1, drop = FALSE]] <- 1
          cur_deg <- cur_deg + 1L
          added <- TRUE
          break
        }
      }
      if (!added) {
        ok <- FALSE
        break
      }
    }
    if (ok) return(A)
  }
}

make_ramanujan_signed <- function(n, deg, n_tries = 60L) {
  best_lmax <- Inf
  best_S <- NULL
  best_A <- NULL
  for (tr in seq_len(n_tries)) {
    A <- make_reg_adj(n, deg)
    ut <- which(upper.tri(A) & A != 0)
    S <- matrix(0, n, n)
    S[ut] <- sample(rep(c(1, -1), length.out = length(ut)))
    S <- S + t(S)
    lm <- max(abs(eigen(S, symmetric = TRUE, only.values = TRUE)$values))
    if (lm < best_lmax) {
      best_lmax <- lm
      best_S <- S
      best_A <- A
    }
  }
  list(S = best_S, A = best_A, lmax = best_lmax)
}

set.seed(2026L)

N <- 120L
M_c <- 120L
M_t <- 120L
genes <- rownames(example_expression$expr)
samples <- colnames(example_expression$expr)
tb <- as.integer(example_expression$true_blocks)
gene_sets <- example_expression$gene_sets
bridge_genes <- example_expression$bridge_genes
cd <- example_expression$col_data[, c("sample", "condition", "batch"), drop = FALSE]

stopifnot(
  length(genes) == N,
  length(samples) == M_c + M_t,
  length(tb) == N,
  length(gene_sets) == 8L,
  identical(bridge_genes, c("MYC", "MTOR", "TP53", "NFKB1", "SIRT1", "HIF1A")),
  sum(cd$condition == "control") == M_c,
  sum(cd$condition == "treated") == M_t
)

mod_idx <- lapply(1:5, function(k) which(tb == k & !(genes %in% bridge_genes)))
br_idx <- match(bridge_genes, genes)
br_spec <- list(
  c(br_idx[1L], 1L, 3L),
  c(br_idx[2L], 1L, 2L),
  c(br_idx[3L], 3L, 5L),
  c(br_idx[4L], 4L, 5L),
  c(br_idx[5L], 2L, 5L),
  c(br_idx[6L], 5L, 2L)
)

Om_c <- diag(N)
Om_t <- diag(N)

# Modules 1-3: conserved signed sparse Ramanujan-like GMRFs (deg = 5)
for (k in 1:3) {
  idx <- mod_idx[[k]]
  n <- length(idx)
  rm <- make_ramanujan_signed(n, 5L, n_tries = 60L)
  Om_c[idx, idx] <- diag(n) - (0.96 / rm$lmax) * rm$S
  Om_t[idx, idx] <- diag(n) - (0.96 / rm$lmax) * rm$S
}

# Module 4 (22 genes): control has deg = 4; treated activates to deg = 8 (+44 gained)
# plus Mod 4 <-> Mod 5 cross-talk in treated.
idx4 <- mod_idx[[4L]]
n4 <- length(idx4)
rm4 <- make_ramanujan_signed(n4, 4L, n_tries = 60L)
Om_c[idx4, idx4] <- diag(n4) - (0.95 / rm4$lmax) * rm4$S

repeat {
  A4t <- rm4$A
  added <- 0L
  for (att in seq_len(400L)) {
    perm <- sample(seq_len(n4))
    pairs <- matrix(perm, ncol = 2L)
    if (all(A4t[pairs] == 0)) {
      A4t[pairs] <- 1
      A4t[pairs[, 2:1, drop = FALSE]] <- 1
      added <- added + 1L
      if (added >= 4L) break
    }
  }
  if (added >= 4L) break
}
ut4c <- which(upper.tri(rm4$A) & rm4$A != 0)
ut4t <- which(upper.tri(A4t) & A4t != 0)
new4 <- setdiff(ut4t, ut4c)
best_l4t <- Inf
best_S4t <- NULL
for (tr in seq_len(60L)) {
  St <- matrix(0, n4, n4)
  St[ut4c] <- rm4$S[ut4c]
  St[new4] <- sample(rep(c(1, -1), length.out = length(new4)))
  St <- St + t(St)
  lt <- max(abs(eigen(St, symmetric = TRUE, only.values = TRUE)$values))
  if (lt < best_l4t) {
    best_l4t <- lt
    best_S4t <- St
  }
}
Om_t[idx4, idx4] <- diag(n4) - (0.96 / best_l4t) * best_S4t

# Module 5 (20 genes): control has deg = 5 (ring weight 1.85, chords 0.60);
# treated drops chords (lost) and sign-flips the 20 base-ring edges strongly,
# plus mild Mod 4 <-> Mod 5 stress-immune cross-talk in treated.
idx5 <- mod_idx[[5L]]
n5 <- length(idx5)
ring5 <- matrix(0, n5, n5)
for (i in seq_len(n5)) {
  j <- (i %% n5) + 1L
  ring5[i, j] <- 1
  ring5[j, i] <- 1
}
rm5 <- make_ramanujan_signed(n5, 5L, n_tries = 60L)
S5c_raw <- rm5$S
S5c_weighted <- ifelse(ring5 != 0, 1.85 * S5c_raw, 0.60 * S5c_raw)
lm5c <- max(abs(eigen(S5c_weighted, symmetric = TRUE, only.values = TRUE)$values))
Om_c[idx5, idx5] <- diag(n5) - (0.97 / lm5c) * S5c_weighted

S5t <- ifelse(ring5 != 0, -S5c_raw, 0)
lm5t <- max(abs(eigen(S5t, symmetric = TRUE, only.values = TRUE)$values))
Om_t[idx5, idx5] <- diag(n5) - (0.96 / lm5t) * S5t

# Keep Mod 4 treated + Mod 5 treated strictly PD without attenuating S5t:
# scale Mod 4 treated slightly softer (0.85/best_l4t) and add Mod4<->Mod5 cross-talk (0.09)
Om_t[idx4, idx4] <- diag(n4) - (0.86 / best_l4t) * best_S4t
xtalk_4 <- sample(idx4, 14L, replace = FALSE)
xtalk_5 <- sample(idx5, 14L, replace = FALSE)
xtalk_sgn <- sample(rep(c(1, -1), length.out = 14L))
for (ii in seq_len(14L)) {
  u <- xtalk_4[ii]
  v <- xtalk_5[ii]
  Om_t[u, v] <- Om_t[v, u] <- -xtalk_sgn[ii] * 0.08
}

# 6 Bridge TFs: 2 edges to primary module, 2 edges to secondary module
for (sp in br_spec) {
  b <- sp[1L]
  m1 <- sp[2L]
  m2 <- sp[3L]
  t1 <- sample(mod_idx[[m1]], 2L)
  t2 <- sample(mod_idx[[m2]], 2L)
  s1 <- c(1, -1)
  s2 <- c(1, -1)
  for (ii in 1:2) {
    Om_c[b, t1[ii]] <- Om_c[t1[ii], b] <- -s1[ii] * 0.19
    Om_t[b, t1[ii]] <- Om_t[t1[ii], b] <- -s1[ii] * 0.19
    Om_c[b, t2[ii]] <- Om_c[t2[ii], b] <- -s2[ii] * 0.19
    Om_t[b, t2[ii]] <- Om_t[t2[ii], b] <- -s2[ii] * 0.19
  }
}

ev_c <- min(eigen(Om_c, symmetric = TRUE, only.values = TRUE)$values)
ev_t <- min(eigen(Om_t, symmetric = TRUE, only.values = TRUE)$values)
if (ev_c <= 0.04) diag(Om_c) <- diag(Om_c) + (0.04 - ev_c)
if (ev_t <= 0.04) diag(Om_t) <- diag(Om_t) + (0.04 - ev_t)

Sig_c <- stats::cov2cor(solve(Om_c))
Sig_t <- stats::cov2cor(solve(Om_t))

Xc <- t(matrix(stats::rnorm(M_c * N), nrow = M_c, ncol = N) %*% chol(Sig_c))
Xt <- t(matrix(stats::rnorm(M_t * N), nrow = M_t, ncol = N) %*% chol(Sig_t))

expr <- matrix(0, nrow = N, ncol = M_c + M_t)
idx_c <- cd$condition == "control"
expr[, idx_c] <- Xc
expr[, !idx_c] <- Xt

# Add technical batch offsets and per-gene baseline expression
b_eff <- matrix(stats::rnorm(N * 3L, 0, 0.35), nrow = N, ncol = 3L)
b_idx <- as.integer(factor(cd$batch))
for (j in seq_len(ncol(expr))) {
  expr[, j] <- expr[, j] + b_eff[, b_idx[j]]
}
expr <- expr + stats::rnorm(N, mean = 8, sd = 1.2)
expr[idx4, !idx_c] <- expr[idx4, !idx_c] + 0.8

rownames(expr) <- genes
colnames(expr) <- samples

# Align phenotypic traits with each module's 1st eigengene on expr
me_true <- vapply(1:5, function(k) {
  sv <- svd(scale(t(expr[mod_idx[[k]], , drop = FALSE])), nu = 1L, nv = 0L)
  as.numeric(scale(sv$u[, 1L]))
}, numeric(ncol(expr)))

cd$growth_rate         <- round(as.numeric(scale(me_true[, 1L] + stats::rnorm(240L, 0, 0.30))), 3L)
cd$metabolic_score     <- round(as.numeric(scale(me_true[, 2L] + stats::rnorm(240L, 0, 0.30))), 3L)
cd$proliferation_index <- round(as.numeric(scale(me_true[, 3L] + stats::rnorm(240L, 0, 0.30))), 3L)
cd$inflammation_score  <- round(as.numeric(scale(me_true[, 4L] + 0.5 * (!idx_c) + stats::rnorm(240L, 0, 0.30))), 3L)
cd$stress_index        <- round(as.numeric(scale(me_true[, 5L] + stats::rnorm(240L, 0, 0.30))), 3L)
rownames(cd) <- NULL

example_expression <- list(
  expr = expr,
  col_data = cd,
  gene_sets = gene_sets,
  true_blocks = tb,
  bridge_genes = bridge_genes
)

save(
  example_expression,
  file = file.path(pkg_dir, "data", "example_expression.rda"),
  compress = "xz"
)
message("Saved regenerated data/example_expression.rda")
