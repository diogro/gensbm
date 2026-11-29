# R reference for the nested block-factor model (ROADMAP milestone 11,
# phase D). This file fixes the model and checks the sampler before the C++
# state in rgraphtool is written.
#
# Model: a forest of latent factors on the correlation scale. Every node has
# a d-vector (d = residual df) with unit variance per coordinate.
#   genes      z_j = lambda_j y_{b(j)} + sqrt(1 - lambda_j^2) e_j
#   level h    y_g = a_g y_{p(g)} + sqrt(1 - a_g^2) e_g    (non-root nodes)
#   roots      y_g ~ N(0, I)
# Loadings are uniform on a grid in (-1, 1); with positive = TRUE, gene
# loadings are in (0, 1), so anti-correlated genes separate. Higher-level
# loadings always keep a free sign, so anti-correlated programs share a
# parent. Partitions at every level take graph-tool's nonparametric prior
# (B uniform, sizes uniform given B, labels uniform given sizes). Every node
# above the genes is either a root or has a parent, and the number of roots
# per level is coded too. A gene in a singleton root group is pure noise,
# z ~ N(0, I): on noise every gene stays a singleton. That is the "no shared
# factor" answer, distinct from one block (one general factor).
#
# No N x N or B x B matrix: given the tree, every latent is Gaussian with
# isotropic covariance, so sufficient statistics per node are a scalar
# precision and a d-vector.
#
# Sampler (a partially collapsed Gibbs sweep, exact for the grid model):
#   1. draw every latent top-down from its full conditional;
#   2. for h = 1..L, move each item at level h-1 (genes for h = 1) between
#      groups at level h, with level-<=h latents integrated out and level-h+1
#      latents fixed at their draws. The move samples the group and the
#      item's loading jointly. Options: an existing group, a new root group,
#      and (for h >= 2) making the item a root. Groups with one child are
#      always roots (see .move_level), so groups form as roots and attach to
#      parents at the next level's step.
# Each step integrates out a superset of what the previous step integrated
# out, and step 1 redraws everything, so the sweep is a valid partially
# collapsed sampler (van Dyk and Park 2008).

# --- small helpers ---------------------------------------------------------

.rlse <- function(M) {
  m <- apply(M, 1L, max)
  m + log(rowSums(exp(M - m)))
}
.lse <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}
.draw_log <- function(lp) {
  p <- exp(lp - max(lp))
  sample.int(length(p), 1L, prob = p)
}

# Partition prior terms (minus log probability, unlabeled partitions).
# n items in B groups; slg = sum(lgamma(size + 1)).
.Tpart <- function(n, B, slg) {
  if (n <= 0) return(0)
  lchoose(n - 1, B - 1) + lgamma(n + 1) - slg - lgamma(B + 1) + log(n)
}
# Root indicators among B nodes at a level below the top: R roots.
.Troot <- function(B, R) if (B <= 0) 0 else log(B + 1) + lchoose(B, R)

nbf_grid <- function(G = 50L, positive = FALSE) {
  if (positive) (seq_len(G) - 0.5) / G else -1 + (2 * seq_len(G) - 1) / G
}

# Log evidence (dropping -d/2 log 2 pi) of an item with ||x||^2 = xx and
# observation variance e under N(a m, (1 - a^2 (1 - v) + e) I). Takes
# per-option vectors xm = x.m, mm = ||m||^2, v and returns options x grid.
.ev_grid <- function(xx, xm, mm, v, e, a, d) {
  no <- length(xm); G <- length(a)
  A <- matrix(a, no, G, byrow = TRUE); A2 <- A * A
  s2 <- 1 - A2 * (1 - v) + e
  -0.5 * d * log(s2) - (xx - 2 * A * xm + A2 * mm) / (2 * s2)
}

# --- state -----------------------------------------------------------------

.new_level <- function(cap, d) {
  list(alive = logical(cap), parent = rep(NA_integer_, cap), a = numeric(cap),
       Hc = matrix(0, cap, d), Pc = numeric(cap), size = integer(cap),
       Y = matrix(0, cap, d))
}
.grow_level <- function(lv, d) {
  cap <- length(lv$alive); add <- max(16L, cap)
  lv$alive <- c(lv$alive, logical(add)); lv$parent <- c(lv$parent, rep(NA_integer_, add))
  lv$a <- c(lv$a, numeric(add)); lv$Pc <- c(lv$Pc, numeric(add)); lv$size <- c(lv$size, integer(add))
  lv$Hc <- rbind(lv$Hc, matrix(0, add, d)); lv$Y <- rbind(lv$Y, matrix(0, add, d))
  lv
}

# Z: genes x df, rows scaled to ||z||^2 = df. `blocks`: initial gene
# partition (NULL = every gene its own root group). Upper levels start
# empty (every level-1 group a root).
nbf_init <- function(Z, blocks = NULL, L = 3L, G = 50L, positive = FALSE) {
  N <- nrow(Z); d <- ncol(Z)
  if (is.null(blocks)) blocks <- seq_len(N)
  blocks <- match(blocks, unique(blocks))
  B <- max(blocks)
  ag <- nbf_grid(G, positive); af <- nbf_grid(G, FALSE)
  st <- list(Z = Z, xx = rowSums(Z^2), N = N, d = d, L = L, a_gene = ag, a_free = af,
             g0 = blocks, lam = numeric(N), lev = vector("list", L), positive = positive)
  st$lev[[1L]] <- .new_level(B + 32L, d)
  st$lev[[1L]]$alive[seq_len(B)] <- TRUE
  for (h in seq_len(L)[-1L]) st$lev[[h]] <- .new_level(32L, d)
  # loadings from the correlation with the group mean, snapped to the grid
  for (k in seq_len(B)) {
    i <- which(blocks == k)
    m <- colMeans(Z[i, , drop = FALSE])
    r <- if (length(i) > 1L && sum(m^2) > 0) as.numeric(Z[i, , drop = FALSE] %*% m) / sqrt(d * sum(m^2)) else rep(0, length(i))
    st$lam[i] <- ag[max.col(-abs(outer(r, ag, "-")), ties.method = "first")]
  }
  st
}

# Children statistics of every node, bottom-up: Pc and Hc from the node's
# children (items), excluding its own parent prior.
.recompute <- function(st) {
  d <- st$d
  for (h in seq_len(st$L)) {
    lv <- st$lev[[h]]
    lv$Hc[] <- 0; lv$Pc[] <- 0; lv$size[] <- 0L
    if (h == 1L) {
      x <- st$Z; e <- 0; mem <- st$g0; a <- st$lam
    } else {
      pv <- st$lev[[h - 1L]]
      idx <- which(pv$alive & !is.na(pv$parent))
      if (!length(idx)) { st$lev[[h]] <- lv; next }
      x <- pv$Hc[idx, , drop = FALSE] / pv$Pc[idx]; e <- 1 / pv$Pc[idx]
      mem <- pv$parent[idx]; a <- pv$a[idx]
    }
    den <- 1 - a^2 + e
    w <- a^2 / den
    u <- (a / den) * x
    gs <- sort(unique(mem))
    lv$Pc[gs] <- as.numeric(rowsum(w, mem, reorder = TRUE))
    lv$Hc[gs, ] <- rowsum(u, mem, reorder = TRUE)
    lv$size[gs] <- tabulate(mem, length(lv$alive))[gs]
    st$lev[[h]] <- lv
  }
  st
}

# Prior mean (divided by s0) and precision 1/s0 that each level-h node
# receives from its parent's drawn latent.
.parent_prior <- function(st, h, g) {
  lv <- st$lev[[h]]
  par <- lv$parent[g]
  if (h == st$L || is.na(par)) return(list(h0 = numeric(st$d), p0 = 1))
  s0 <- 1 - lv$a[g]^2
  list(h0 = (lv$a[g] / s0) * st$lev[[h + 1L]]$Y[par, ], p0 = 1 / s0)
}

.draw_latents <- function(st) {
  d <- st$d
  for (h in rev(seq_len(st$L))) {
    lv <- st$lev[[h]]
    for (g in which(lv$alive)) {
      pp <- .parent_prior(st, h, g)
      P <- lv$Pc[g] + pp$p0
      lv$Y[g, ] <- (lv$Hc[g, ] + pp$h0) / P + stats::rnorm(d) / sqrt(P)
    }
    st$lev[[h]] <- lv
  }
  st
}

# --- one level of moves ------------------------------------------------------

# Structure rules. Level 1: a gene's group may be a singleton (a noise gene);
# singleton groups are roots and are not items at level 2 (a single-child
# group with a parent would only duplicate "gene in a group"). Levels >= 2:
# every group has at least two children (a single-child group only rescales
# its child). Groups above the genes therefore form by a pair move (two root
# items start a new root group together) and a size-2 root group dissolves
# when one child leaves, the exact reverse. Leaving a non-root group of size
# 2 would break the rules (or cascade upwards) and is skipped; no move enters
# such a state, so the kernel stays reversible.
#
# Prior: graph-tool's partition term per level (restricted to the allowed
# partitions, unnormalized on that set, which is still a proper prior on the
# finite space) and root indicators coded for groups with >= 2 children.

# Discrete distribution of mu = a * a' for loadings on grids ai and ag:
# unique values, log weights, and the pairs behind each value.
.product_grid <- function(ai, ag) {
  pr <- outer(ai, ag)
  key <- round(pr, 12)
  u <- sort(unique(as.numeric(key)))
  id <- match(key, u)
  list(mu = u, logw = log(tabulate(id, length(u)) / length(pr)), id = id,
       ia = as.integer(row(pr)), ig = as.integer(col(pr)))
}

.move_level <- function(st, h) {
  d <- st$d; L <- st$L
  lv <- st$lev[[h]]
  has_up <- h < L
  a_item <- if (h == 1L) st$a_gene else st$a_free
  logw_item <- rep(-log(length(a_item)), length(a_item))
  if (h == 1L) {
    items <- seq_len(st$N)
    X <- st$Z; ee <- rep(0, st$N); xx <- st$xx
    mem <- st$g0; ld <- st$lam
  } else {
    pv <- st$lev[[h - 1L]]
    items <- which(pv$alive & pv$size >= 2L)
    if (length(items) < 2L) return(st)
    X <- matrix(0, length(pv$alive), d); ee <- rep(Inf, length(pv$alive))
    X[items, ] <- pv$Hc[items, , drop = FALSE] / pv$Pc[items]
    ee[items] <- 1 / pv$Pc[items]
    xx <- rowSums(X^2)
    mem <- pv$parent; ld <- pv$a
    Bf_l <- length(items)
    pg <- .product_grid(a_item, a_item)
    ev_root_all <- -0.5 * d * log(1 + ee) - xx / (2 * (1 + ee))
  }
  Hf <- lv$Hc; Pf <- lv$Pc
  for (g in which(lv$alive)) {
    pp <- .parent_prior(st, h, g)
    Hf[g, ] <- Hf[g, ] + pp$h0; Pf[g] <- Pf[g] + pp$p0
  }
  HH <- rowSums(Hf^2)
  n_skip <- 0L
  alloc <- function() {
    free <- which(!lv$alive)
    if (!length(free)) {
      lv <<- .grow_level(lv, d)
      grow <- length(lv$alive) - nrow(Hf)
      Hf <<- rbind(Hf, matrix(0, grow, d)); Pf <<- c(Pf, numeric(grow)); HH <<- c(HH, numeric(grow))
      free <- which(!lv$alive)
    }
    g <- free[1L]
    lv$alive[g] <<- TRUE; lv$size[g] <<- 0L; lv$parent[g] <<- NA_integer_; lv$a[g] <<- 0
    Hf[g, ] <<- 0; Pf[g] <<- 1; HH[g] <<- 0
    g
  }
  add_to <- function(g, i, a) {
    den <- 1 - a^2 + ee[i]
    Hf[g, ] <<- Hf[g, ] + (a / den) * X[i, ]
    Pf[g] <<- Pf[g] + a^2 / den
    HH[g] <<- sum(Hf[g, ]^2)
    lv$size[g] <<- lv$size[g] + 1L
    mem[i] <<- g; ld[i] <<- a
  }
  for (c in items[sample.int(length(items))]) {
    x <- X[c, ]; e <- ee[c]
    cur <- mem[c]
    if (!is.na(cur)) {
      if (lv$size[cur] == 2L && !is.na(lv$parent[cur])) { n_skip <- n_skip + 1L; next }
      if (h >= 2L && lv$size[cur] == 2L) {
        # dissolve a size-2 root group: the other child becomes a root
        other <- setdiff(items[mem[items] %in% cur], c)
        mem[other] <- NA_integer_; ld[other] <- 0
        lv$alive[cur] <- FALSE; lv$size[cur] <- 0L
      } else {
        den <- 1 - ld[c]^2 + e
        Hf[cur, ] <- Hf[cur, ] - (ld[c] / den) * x
        Pf[cur] <- Pf[cur] - ld[c]^2 / den
        HH[cur] <- sum(Hf[cur, ]^2)
        lv$size[cur] <- lv$size[cur] - 1L
        if (lv$size[cur] == 0L) { lv$alive[cur] <- FALSE; lv$parent[cur] <- NA_integer_ }
      }
      mem[c] <- NA_integer_
    }
    gl <- which(lv$alive)
    sz <- lv$size[gl]
    n_h <- sum(sz); B_h <- length(gl); slg_h <- sum(lgamma(sz + 1))
    Bf_h <- sum(sz >= 2L); Rf_h <- sum(sz >= 2L & is.na(lv$parent[gl]))
    Rr <- function(B, R) if (has_up) .Troot(B, R) else 0
    if (h >= 2L) {
      roots_o <- setdiff(items[is.na(mem[items])], c)    # other root items
      Ro_l <- length(roots_o)
      Rl <- function(R) .Troot(Bf_l, R)
    } else Rl <- function(R) 0
    ev_root <- -0.5 * d * log(1 + e) - xx[c] / (2 * (1 + e))
    lp <- numeric(0); kind <- character(0); tgt <- integer(0)
    if (h >= 2L) {
      lp <- c(lp, -(.Tpart(n_h, B_h, slg_h) + Rr(Bf_h, Rf_h) + Rl(Ro_l + 1L)) + ev_root)
      kind <- c(kind, "root"); tgt <- c(tgt, NA_integer_)
    }
    if (B_h > 0L) {
      m_xm <- as.numeric(Hf[gl, , drop = FALSE] %*% x) / Pf[gl]
      m_mm <- HH[gl] / Pf[gl]^2
      ev <- .rlse(sweep(.ev_grid(xx[c], m_xm, m_mm, 1 / Pf[gl], e, a_item, d), 2L, logw_item, "+"))
      one <- sz == 1L
      rr <- if (has_up) ifelse(one, .Troot(Bf_h + 1L, Rf_h + 1L), .Troot(Bf_h, Rf_h)) else 0
      pri <- -(.Tpart(n_h + 1, B_h, slg_h + log(sz + 1)) + rr + Rl(Ro_l))
      lp <- c(lp, pri + ev); kind <- c(kind, rep("join", B_h)); tgt <- c(tgt, gl)
    }
    if (h == 1L) {
      lp <- c(lp, -(.Tpart(n_h + 1, B_h + 1, slg_h) + Rr(Bf_h, Rf_h)) + ev_root)
      kind <- c(kind, "new_root"); tgt <- c(tgt, NA_integer_)
    } else if (Ro_l > 0L) {
      # pair with another root item under a new root group: per coordinate
      # (x_c, x_o) ~ N2(0, [[1 + e, mu], [mu, 1 + e_o]]), mu = a a'
      xo <- as.numeric(X[roots_o, , drop = FALSE] %*% x)
      s1 <- 1 + e; s2 <- 1 + ee[roots_o]
      MU <- matrix(pg$mu, Ro_l, length(pg$mu), byrow = TRUE)
      det <- s1 * s2 - MU^2
      llp <- -0.5 * d * log(det) - (s2 * xx[c] - 2 * MU * xo + s1 * xx[roots_o]) / (2 * det)
      llp <- sweep(llp, 2L, pg$logw, "+")
      evp <- .rlse(llp) - ev_root_all[roots_o]
      pri <- -(.Tpart(n_h + 2, B_h + 1, slg_h + lgamma(3)) + Rr(Bf_h + 1L, Rf_h + 1L) + Rl(Ro_l - 1L))
      lp <- c(lp, pri + evp); kind <- c(kind, rep("pair", Ro_l)); tgt <- c(tgt, roots_o)
    }
    o <- .draw_log(lp)
    k <- kind[o]
    if (k == "root") { mem[c] <- NA_integer_; ld[c] <- 0; next }
    if (k == "join") {
      g <- tgt[o]
      lpa <- .ev_grid(xx[c], sum(Hf[g, ] * x) / Pf[g], HH[g] / Pf[g]^2, 1 / Pf[g], e, a_item, d)[1L, ]
      add_to(g, c, a_item[.draw_log(lpa)])
    } else if (k == "new_root") {
      g <- alloc()
      add_to(g, c, sample(a_item, 1L))
    } else {
      oi <- tgt[o]
      row_o <- match(oi, roots_o)
      im <- .draw_log(llp[row_o, ])
      pairs <- which(pg$id == im)
      pk <- pairs[sample.int(length(pairs), 1L)]
      g <- alloc()
      add_to(g, c, a_item[pg$ia[pk]])
      add_to(g, oi, a_item[pg$ig[pk]])
    }
  }
  if (h == 1L) {
    st$g0 <- mem; st$lam <- ld
  } else {
    st$lev[[h - 1L]]$parent <- mem; st$lev[[h - 1L]]$a <- ld
  }
  st$lev[[h]] <- lv
  attr(st, "skipped") <- c(attr(st, "skipped"), n_skip)
  st
}

# --- merge-split at the gene level -------------------------------------------

# Log marginal of a group's items with its latent integrated out, given the
# parent prior (h0 = mu0 / s0, p0 = 1 / s0); constants in 2 pi dropped
# consistently with .ev_grid.
.group_logM <- function(Xm, xx, a, e, h0, p0, d) {
  s2 <- 1 - a^2 + e
  P <- p0 + sum(a^2 / s2)
  H <- h0 + colSums((a / s2) * Xm)
  sum(-0.5 * d * log(s2) - xx / (2 * s2)) + 0.5 * d * log(p0) - sum(h0^2) / (2 * p0) -
    0.5 * d * log(P) + sum(H^2) / (2 * P)
}

# Level-1 partition prior terms that a split or merge changes: the gene
# partition and the root indicators of groups with >= 2 genes.
.lev1_prior <- function(sizes, root, has_up) {
  n <- sum(sizes)
  t <- .Tpart(n, length(sizes), sum(lgamma(sizes + 1)))
  if (has_up) t <- t + .Troot(sum(sizes >= 2L), sum(sizes >= 2L & root))
  t
}

# Sequentially allocated merge-split (Dahl 2003), loadings proposed with the
# allocation. Pick gene i; with probability 1/2 propose to split its group
# (j drawn from the group), otherwise to merge it with another group (drawn
# uniformly, j drawn inside it). The group holding i keeps the original
# parent; the group holding j is a root, and a merge needs it to be one. The
# pair-selection probabilities enter the ratio, so the move is exact for
# the target of the level-1 step (latents of level 1 integrated, level-2
# latents fixed).
.split_merge1 <- function(st, n_prop) {
  d <- st$d; L <- st$L; has_up <- L > 1L
  lv <- st$lev[[1L]]
  ag <- st$a_gene; lw <- -log(length(ag))
  Z <- st$Z; xxs <- st$xx
  acc <- c(split = 0L, merge = 0L, tried_split = 0L, tried_merge = 0L)
  pprior <- function(g) .parent_prior(st, 1L, g)
  # sequential allocation of `rest` to sides (i side, j side) or to one group
  seq_alloc <- function(first, rest, fixed_side = NULL, fixed_a = NULL, two = TRUE, pri) {
    # pri: list of parent priors per side (h0, p0); returns side, loadings, log q
    ns <- if (two) 2L else 1L
    H <- lapply(seq_len(ns), function(s) pri[[s]]$h0); P <- vapply(seq_len(ns), function(s) pri[[s]]$p0, 0)
    n <- integer(ns)
    side <- integer(0); aa <- numeric(0); lq <- 0
    ord <- c(first, rest)
    for (t in seq_along(ord)) {
      k <- ord[t]; x <- Z[k, ]
      lpm <- do.call(rbind, lapply(seq_len(ns), function(s)
        .ev_grid(xxs[k], sum(H[[s]] * x) / P[s], sum(H[[s]]^2) / P[s]^2, 1 / P[s], 0, ag, d)[1L, ] + lw))
      if (t <= length(first)) {
        # the anchors: side fixed (i -> 1, j -> 2), loading drawn given the side
        s_fix <- if (two) t else 1L
        row <- lpm[s_fix, ]; lpn <- row - .lse(row)
        if (is.null(fixed_a)) { ia <- .draw_log(row) } else ia <- match(fixed_a[t], ag)
        lq <- lq + lpn[ia]; s <- s_fix
      } else {
        w <- lpm + log(pmax(n, 1))   # size weights for the allocation
        if (!two) w <- lpm
        lz <- .lse(w)
        if (is.null(fixed_a)) {
          o <- .draw_log(as.numeric(t(w)))      # row-major over (side, a)
          s <- (o - 1L) %/% length(ag) + 1L; ia <- (o - 1L) %% length(ag) + 1L
        } else {
          s <- if (is.null(fixed_side)) 1L else fixed_side[t]
          ia <- match(fixed_a[t], ag)
        }
        lq <- lq + w[s, ia] - lz
      }
      a <- ag[ia]; s2 <- 1 - a^2
      H[[s]] <- H[[s]] + (a / s2) * x; P[s] <- P[s] + a^2 / s2; n[s] <- n[s] + 1L
      side <- c(side, s); aa <- c(aa, a)
    }
    list(side = side, a = aa, lq = lq, ord = ord)
  }
  for (it in seq_len(n_prop)) {
    i <- sample.int(st$N, 1L)
    gi <- st$g0[i]
    gl <- which(lv$alive)
    sizes <- lv$size[gl]; root <- is.na(lv$parent[gl])
    base_prior <- .lev1_prior(sizes, root, has_up)
    if (stats::runif(1) < 0.5) {
      # split proposal
      mem <- which(st$g0 == gi)
      n_g <- length(mem)
      if (n_g < 2L) next
      acc["tried_split"] <- acc["tried_split"] + 1L
      j <- mem[mem != i][sample.int(n_g - 1L, 1L)]
      rest <- setdiff(mem, c(i, j)); rest <- rest[sample.int(length(rest))]
      pri_g <- pprior(gi)
      sa <- seq_alloc(c(i, j), rest, two = TRUE, pri = list(pri_g, list(h0 = numeric(d), p0 = 1)))
      S1 <- sa$ord[sa$side == 1L]; S2 <- sa$ord[sa$side == 2L]
      if (length(S1) == 1L && !is.na(lv$parent[gi])) next     # a non-root singleton: not allowed
      # reverse: merge from the split state, loadings drawn in the same order
      ma <- seq_alloc(c(i, j), rest, fixed_a = st$lam[c(i, j, rest)], two = FALSE, pri = list(pri_g))
      # need the merged loadings' probability in the merged group; fixed_a gives it
      a_old <- st$lam[sa$ord]
      lM_old <- .group_logM(Z[sa$ord, , drop = FALSE], xxs[sa$ord], a_old, 0, pri_g$h0, pri_g$p0, d)
      a1 <- sa$a[sa$side == 1L]; a2 <- sa$a[sa$side == 2L]
      lM_new <- .group_logM(Z[S1, , drop = FALSE], xxs[S1], a1, 0, pri_g$h0, pri_g$p0, d) +
        .group_logM(Z[S2, , drop = FALSE], xxs[S2], a2, 0, numeric(d), 1, d)
      k_old <- match(gi, gl)
      sizes_new <- c(sizes[-k_old], length(S1), length(S2))
      root_new <- c(root[-k_old], root[k_old], TRUE)
      lp_new <- -.lev1_prior(sizes_new, root_new, has_up)
      B_new <- length(gl) + 1L
      # pair selection: split picks j in the group (1 / (n_g - 1)); the reverse
      # merge picks the j group among the others (1 / (B_new - 1)) and j in it
      lsel_f <- -log(n_g - 1L); lsel_r <- -log(B_new - 1L) - log(length(S2))
      logA <- (lM_new + lp_new) - (lM_old - base_prior) + (ma$lq + lsel_r) - (sa$lq + lsel_f)
      if (log(stats::runif(1)) < logA) {
        acc["split"] <- acc["split"] + 1L
        free <- which(!lv$alive)
        if (!length(free)) { lv <- .grow_level(lv, d); free <- which(!lv$alive) }
        gj <- free[1L]
        lv$alive[gj] <- TRUE; lv$parent[gj] <- NA_integer_; lv$a[gj] <- 0
        lv$size[gi] <- length(S1); lv$size[gj] <- length(S2)
        st$g0[S2] <- gj
        st$lam[sa$ord] <- sa$a
      }
    } else {
      # merge proposal
      others <- gl[gl != gi]
      if (!length(others)) next
      gj <- others[sample.int(length(others), 1L)]
      if (!is.na(lv$parent[gj])) next                     # j's group must be a root
      acc["tried_merge"] <- acc["tried_merge"] + 1L
      M2 <- which(st$g0 == gj)
      j <- M2[sample.int(length(M2), 1L)]
      M1 <- which(st$g0 == gi)
      rest <- setdiff(c(M1, M2), c(i, j)); rest <- rest[sample.int(length(rest))]
      pri_g <- pprior(gi)
      ma <- seq_alloc(c(i, j), rest, two = FALSE, pri = list(pri_g))
      # reverse split reproducing the current sides and loadings
      ord <- c(i, j, rest)
      side_now <- ifelse(st$g0[ord] == gi, 1L, 2L)
      sa <- seq_alloc(c(i, j), rest, fixed_side = side_now, fixed_a = st$lam[ord], two = TRUE,
                      pri = list(pri_g, list(h0 = numeric(d), p0 = 1)))
      lM_old <- .group_logM(Z[M1, , drop = FALSE], xxs[M1], st$lam[M1], 0, pri_g$h0, pri_g$p0, d) +
        .group_logM(Z[M2, , drop = FALSE], xxs[M2], st$lam[M2], 0, numeric(d), 1, d)
      lM_new <- .group_logM(Z[ord, , drop = FALSE], xxs[ord], ma$a, 0, pri_g$h0, pri_g$p0, d)
      ki <- match(gi, gl); kj <- match(gj, gl)
      sizes_new <- c(sizes[-c(ki, kj)], length(M1) + length(M2))
      root_new <- c(root[-c(ki, kj)], root[ki])
      lp_new <- -.lev1_prior(sizes_new, root_new, has_up)
      n_merged <- length(M1) + length(M2)
      lsel_f <- -log(length(gl) - 1L) - log(length(M2)); lsel_r <- -log(n_merged - 1L)
      logA <- (lM_new + lp_new) - (lM_old - base_prior) + (sa$lq + lsel_r) - (ma$lq + lsel_f)
      if (log(stats::runif(1)) < logA) {
        acc["merge"] <- acc["merge"] + 1L
        st$g0[M2] <- gi
        st$lam[ord] <- ma$a
        lv$size[gi] <- n_merged; lv$size[gj] <- 0L; lv$alive[gj] <- FALSE
      }
    }
  }
  st$lev[[1L]] <- lv
  attr(st, "sm") <- acc
  st
}

nbf_sweep <- function(st, sm = 0L) {
  attr(st, "skipped") <- NULL
  st <- .recompute(st)
  st <- .draw_latents(st)
  for (h in seq_len(st$L)) {
    st <- .recompute(st)
    st <- .move_level(st, h)
    if (h == 1L && sm > 0L) st <- .split_merge1(st, sm)
  }
  st
}

# Gene-level labels at level h: each gene's ancestor at level h, or, when the
# chain stops at a root below h, that root (labelled by level and id).
nbf_labels <- function(st, h = 1L) {
  lab <- paste0("1:", st$g0)
  cur <- st$g0; lvl <- rep(1L, st$N)
  for (k in seq_len(h)[-1L]) {
    pv <- st$lev[[k - 1L]]
    par <- pv$parent[cur]
    go <- lvl == k - 1L & !is.na(par)
    cur[go] <- par[go]; lvl[go] <- k
  }
  paste0(lvl, ":", cur)
}

nbf_summary <- function(st) {
  sz <- tabulate(st$g0)
  sz <- sz[sz > 0]
  B <- vapply(seq_len(st$L), function(h) sum(st$lev[[h]]$alive), integer(1))
  roots <- vapply(seq_len(st$L), function(h) sum(st$lev[[h]]$alive & is.na(st$lev[[h]]$parent)), integer(1))
  c(setNames(B, paste0("B", seq_len(st$L))), setNames(roots, paste0("R", seq_len(st$L))),
    groups2 = sum(sz >= 2L), genes_grouped = sum(sz[sz >= 2L]), largest = max(sz))
}

# Run one chain: `sweeps` after `burnin`, keeping every `thin`-th state's
# gene labels at levels 1..L and the summary.
nbf_chain <- function(Z, blocks = NULL, L = 3L, sweeps = 200L, burnin = 50L, thin = 5L,
                      positive = FALSE, G = 50L, sm = NULL, verbose = 0L) {
  if (is.null(sm)) sm <- max(20L, nrow(Z) %/% 5L)
  st <- nbf_init(Z, blocks, L = L, G = G, positive = positive)
  keep <- list(); summ <- list()
  for (s in seq_len(burnin + sweeps)) {
    st <- nbf_sweep(st, sm)
    sm_ <- nbf_summary(st)
    summ[[s]] <- c(sweep = s, sm_, skipped = sum(attr(st, "skipped")),
                   if (is.null(attr(st, "sm"))) NULL else attr(st, "sm"))
    if (verbose && s %% verbose == 0L) cat(sprintf("  sweep %d: %s\n", s, paste(names(summ[[s]])[-1], summ[[s]][-1], sep = "=", collapse = " ")))
    if (s > burnin && (s - burnin) %% thin == 0L) {
      keep[[length(keep) + 1L]] <- lapply(seq_len(L), function(h) nbf_labels(st, h))
    }
  }
  list(state = st, samples = keep, trace = do.call(rbind, summ))
}
