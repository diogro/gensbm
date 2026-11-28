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
# All four encode the same data (every signed weight), so their description
# lengths are comparable and weight_model = "auto" keeps the shortest.

.WEIGHT_MODELS <- c("signed", "magnitude", "sign", "topology")

.weight_model_spec <- function(wm) {
  switch(wm,
    signed = list(weights = "z_pcor", types = "real-normal", params = "microcanonical"),
    magnitude = list(weights = "abs_z_pcor", types = "real-normal", params = "microcanonical"),
    sign = list(weights = c("abs_z_pcor", "sign_pos"), types = c("real-normal", "discrete-binomial"),
                params = list("microcanonical", list(N = 1))),
    topology = list(weights = NULL, types = NULL, params = "microcanonical"))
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
.weight_model_offset <- function(wm, g, degree_corrected, degree_prior) {
  if (rgraphtool::graph_num_edges(g) == 0L) return(0)
  z <- as.numeric(rgraphtool::graph_edge_property(g, "z_pcor"))
  switch(wm,
    signed = 0,
    sign = 0,
    magnitude = .global_sign_dl(z),
    topology = log(3) + min(
      .global_weight_part(g, .weight_model_spec("signed"), degree_corrected, degree_prior),
      .global_weight_part(g, .weight_model_spec("magnitude"), degree_corrected, degree_prior) +
        .global_sign_dl(z),
      .global_weight_part(g, .weight_model_spec("sign"), degree_corrected, degree_prior)))
}
