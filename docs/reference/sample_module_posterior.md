# Sample partitions from the posterior and measure each gene's certainty

Samples block partitions by MCMC for a fitted `"gensbm_network"` or
`"gensbm_layered_network"` (or reuses stored samples), groups them into
posterior modes with
[`rgraphtool::mode_cluster_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.html),
and computes each gene's module probabilities, their entropy, and
whether the gene is in the core of a module or between modules.

## Usage

``` r
sample_module_posterior(
  network,
  nsamples = 100L,
  thin = 5L,
  burnin = 50L,
  level = 0L,
  certainty_threshold = 0.8,
  multiflip = TRUE,
  nthreads = NULL,
  chains = 4L,
  cores = NULL
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- nsamples:

  Number of thinned posterior partition samples to collect (default
  `100L`).

- thin:

  Thinning interval between posterior samples (default `5L`).

- burnin:

  Number of burn-in sweeps before collecting samples (default `50L`).

- level:

  Hierarchy level (`0L` = finest) at which to compute per-gene marginal
  probabilities and consensus modules.

- certainty_threshold:

  Minimum posterior probability `max_prob` for a gene to be labelled
  `"core"` rather than `"bridge"` (default `0.8`).

- multiflip:

  Whether to use merge-split / multiflip MCMC moves when calling
  [`rgraphtool::sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)
  (default `TRUE`).

- nthreads:

  Number of `rgraphtool` threads (`NULL` leaves the current setting
  unchanged).

- chains:

  Number of MCMC chains (default `4L`). Chain 1 starts from the fitted
  partition, the others from independent fresh fits of the same model,
  and all samples are pooled before modes are identified. A single chain
  rarely leaves the mode it starts in, so one chain hides multimodality:
  on real cohorts, 4 chains found 2-4 modes that no chain moved between.
  Planted-partition, dynamics and layered fits use 1 chain.

- cores:

  Optional number of forked processes for the chains (see
  [`rgraphtool::parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.html)).

## Value

An object of class `"gensbm_posterior"` containing `consensus`,
`marginals`, `gene_certainty`, `modes`, `primary_mode`, `mode_summary`,
`mode_table`, `mode_agreement`, `module_robustness`, `chain_modes`,
`chains`, `chains_mix`, `n_modes`, `mode_weights`, `is_multimodal`,
`uncertainty`, `posterior_entropy`, `nsamples`, `level`,
`certainty_threshold`, and `network`.

## Details

**Modes.** Partitions of real co-expression networks often have several
posterior modes with similar description lengths: different groupings of
the same genes that the data support about equally. `mode_table` lists
them with their sample share, the chains that reached them, mean
description length, within-mode entropy `S`, and an approximate evidence
`log_evidence = -mean_dl + S`. `S` is an upper bound, and differences of
a few tens of nats decide the evidence weights, so read them as a
ranking, not as probabilities. `chains_mix` is `FALSE` when no chain
visited more than one mode; sample shares then reflect where the chains
started.

**What holds across modes.** Rather than trusting one mode, check what
every mode agrees on. `module_robustness` gives, for each module of the
primary mode, its best Jaccard overlap with a block of each other mode
(`robustness` is the mean; modes with under 5% of the samples are left
out as transient): modules near 1 are found whatever the mode; low
values mark modules that exist in one reading of the data only.
`gene_certainty$cross_mode_stability` is the fraction of other modes in
which a gene stays with the bulk of its module. `mode_agreement` holds
the NMI between the modes' consensus partitions.

Per-gene marginals, `max_prob` and `role` are conditional on the primary
mode (the largest approximate evidence); genes that switch modules
*between* modes can look certain within it. Read `role` together with
`cross_mode_stability`. Consensus labels (and the marginal columns and
`second_block`) are matched to `network$blocks` at `level` by maximum
gene overlap, so block `k` refers to the same module as in the fitted
network, its eigengene `ME<k>` and
[`hub_genes()`](https://diogro.github.io/gensbm/reference/hub_genes.md);
posterior blocks with no counterpart get new labels above the network's.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 50L
Om <- matrix(0, N, N)
for (g in list(1:10, 11:20)) {
  pairs <- t(combn(g, 2L))
  for (r in seq_len(nrow(pairs))) {
    Om[pairs[r, 1L], pairs[r, 2L]] <- Om[pairs[r, 2L], pairs[r, 1L]] <- -0.14
  }
}
diag(Om) <- rowSums(abs(Om)) + 0.15
expr <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
post <- sample_module_posterior(net, nsamples = 20L, thin = 2L, burnin = 10L)
post
#> <gensbm_posterior: 1 samples, K = 1 mode, B = 1, core = 20, bridge = 0, mean certainty = 1.000>
#>  mode M weight B uncertainty posterior_entropy description_length
#>     1 1      1 1           0                 0           57.05578
```
