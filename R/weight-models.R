# Edge-weight models for partial-correlation networks and their comparison.
#
# A thresholded partial-correlation graph keeps only the strongest pairs, so
# the kept weights z = atanh(pcor) are bimodal: positive and negative mass with
# nothing near zero. How a block model should treat their sign is a modelling
# choice with biological meaning:
#   * sign as edge-level (regulation): a module may mix activating and
#     repressing partners, so only the magnitude |z| depends on blocks and
#     signs are coded once for the whole graph ("magnitude");
#   * sign as block-level (broad shifts): module pairs have a typical sign, so
#     each block pair gets its own sign probability ("sign");
#   * weights carry no block information: blocks shape only which edges exist
#     and the weights follow one global distribution ("topology");
#   * the signed weight z with one normal per block pair ("signed"), which
#     rewards splitting blocks by sign because one normal fits the bimodal z
#     badly.
# All four encode the same data, so their description lengths are comparable
# and weight_model = "auto" keeps the shortest.
#
# Weight scale. With weight_scale = "raw" the models describe z itself. A
# normal fits the thresholded z (or |z|) badly: it is skewed, cut off at the
# selection threshold. Block partitions then pay for themselves by turning one
# misfitting normal into a mixture, so pure noise split into 2 blocks with a
# 55-113 nat gain at any df, and the gain changed with the units of z. With
# weight_scale = "rank" (the default) the models describe normal scores of
# ranks instead, whose overall distribution is exactly normal, so blocks can
# only gain by carrying real differences in weight between block pairs. The
# data every model then encodes is the signs plus the order of |z| within each
# sign:
#   * signed: v = qnorm(rank(z) / (E + 1)), plus where zero falls among the
#     ranks (log(E + 1));
#   * magnitude, sign: m = qnorm(rank of |z| within its sign / (n_sign + 1)),
#     plus the signs (coded globally, or by the "sign" model per block pair).
# A score vector's density f gives its ranks probability ~ f * spacing, with
# spacing 1 / ((n + 1) phi(score)), so each model's description length gains
# sum(log(n + 1) + log(phi(score))) to become a code length for the ranks.

.WEIGHT_MODELS <- c("signed", "magnitude", "sign", "topology")

# Excess scale (the default). The kept magnitudes are the tail of |z| above
# the selection threshold t = min |z|, and the excess |z| - t of a normal tail
# is close to exponential. "magnitude" and "sign" model the excess as
# exponential, which fits the tail without a mixture, so blocks gain only from
# real differences between block pairs, while keeping the scale of z (rank
# scores lose it: they recovered no weight-only blocks in our tests). The
# excess is |z| shifted by one constant (Jacobian 1), so these densities stay
# comparable with the signed model's density on z; t costs 0.5 log E.

.WEIGHT_SCALES <- c("excess", "rank", "raw")

.weight_model_spec <- function(wm, scale = .WEIGHT_SCALES) {
  scale <- match.arg(scale)
  zp <- if (scale == "rank") "z_score" else "z_pcor"
  ap <- switch(scale, rank = "abs_z_score", raw = "abs_z_pcor", excess = "excess_z")
  at <- if (scale == "excess") "real-exponential" else "real-normal"
  switch(wm,
    signed = list(weights = zp, types = "real-normal", params = "microcanonical"),
    magnitude = list(weights = ap, types = at, params = "microcanonical"),
    sign = list(weights = c(ap, "sign_pos"), types = c(at, "discrete-binomial"),
                params = list("microcanonical", list(N = 1))),
    topology = list(weights = NULL, types = NULL, params = "microcanonical"))
}

# Rank-normal edge scores (see the header): `z_score` for the signed model,
# `abs_z_score` (|z| ranked within each sign) for the magnitude and sign models.
.weight_scores <- function(z) {
  E <- length(z)
  z_score <- stats::qnorm(rank(z, ties.method = "first") / (E + 1))
  abs_z_score <- numeric(E)
  for (s in c(TRUE, FALSE)) {
    i <- which((z > 0) == s)
    if (length(i)) {
      abs_z_score[i] <- stats::qnorm(rank(abs(z[i]), ties.method = "first") / (length(i) + 1))
    }
  }
  list(z_score = z_score, abs_z_score = abs_z_score)
}

# Code length turning a score vector's density into the probability of its
# ranks: sum(log(n + 1) + log(phi(score))), n counted per rank group.
.rank_code_correction <- function(scores, groups = rep.int(1L, length(scores))) {
  n <- as.numeric(table(groups)[as.character(groups)])
  sum(log(n + 1) + stats::dnorm(scores, log = TRUE))
}

# Code length of the edge signs given once for the whole graph: the number of
# positive edges, then which edges they are.
.global_sign_dl <- function(z) {
  E <- length(z)
  k <- sum(z > 0)
  log(E + 1) + lchoose(E, k)
}

# Weight part of a weighted state at B = 1 (weights coded with one global
# distribution).
.global_weight_part <- function(g, spec, degree_corrected, degree_prior) {
  if (is.null(spec$weights)) return(0)
  one <- rep.int(1L, rgraphtool::graph_num_vertices(g))
  W <- if (length(spec$weights) > 1L) {
    do.call(cbind, lapply(spec$weights, function(p) as.numeric(rgraphtool::graph_edge_property(g, p))))
  } else {
    as.numeric(rgraphtool::graph_edge_property(g, spec$weights))
  }
  st <- rgraphtool::weighted_block_state(g, weights = W, types = spec$types, params = spec$params,
                                         blocks = one, degree_corrected = degree_corrected,
                                         degree_prior = degree_prior)
  rgraphtool::weighted_description_length(st) -
    rgraphtool::block_description_length(rgraphtool::block_state(g, one, degree_corrected),
                                         degree_prior = degree_prior)
}

# Constant added to a weight model's fitted description length so that all
# models encode the same data: the global sign code for "magnitude", and for
# "topology" the best block-independent weight code (plus log 3 for choosing
# it among the three).
# With weight_scale = "rank" the rank code corrections are added too (see the
# header), and the signed model codes where zero falls among the ranks.
.weight_model_offset <- function(wm, g, degree_corrected, degree_prior, scale = .WEIGHT_SCALES) {
  scale <- match.arg(scale)
  if (rgraphtool::graph_num_edges(g) == 0L) return(0)
  z <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
  rank_signed <- rank_abs <- 0
  # the excess models also code the threshold t once
  if (scale == "excess") rank_abs <- 0.5 * log(length(z))
  if (scale == "rank") {
    E <- length(z)
    rank_signed <- log(E + 1) +
      .rank_code_correction(as.numeric(rgraphtool::graph_edge_property(g, "z_score")))
    rank_abs <- .rank_code_correction(as.numeric(rgraphtool::graph_edge_property(g, "abs_z_score")),
                                      groups = z > 0)
  }
  part <- function(m) .global_weight_part(g, .weight_model_spec(m, scale), degree_corrected, degree_prior)
  switch(wm,
    signed = rank_signed,
    sign = rank_abs,
    magnitude = .global_sign_dl(z) + rank_abs,
    topology = log(3) + min(
      part("signed") + rank_signed,
      part("magnitude") + .global_sign_dl(z) + rank_abs,
      part("sign") + rank_abs))
}
