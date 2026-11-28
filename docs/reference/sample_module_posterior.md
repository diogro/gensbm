# Sample posterior module partitions and quantify gene membership certainty

Draws or reuses MCMC posterior block partitions for a fitted
`"gensbm_network"` or `"gensbm_layered_network"`, aligns and clusters
competing posterior modes via
[`rgraphtool::mode_cluster_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.html),
and computes per-gene posterior module probabilities, Shannon entropy,
and core vs. bridge classification.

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
  nthreads = NULL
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

  Minimum posterior probability `max_prob` for a gene to be labeled
  `"core"` rather than `"bridge"` (default `0.8`).

- multiflip:

  Logical; whether to use merge-split / multiflip MCMC moves when
  calling
  [`rgraphtool::sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)
  (default `TRUE`).

- nthreads:

  Optional number of OpenMP/C++ threads.

## Value

An S3 object of class `"gensbm_posterior"` containing `consensus`,
`marginals`, `gene_certainty`, `modes`, `primary_mode`, `mode_summary`,
`n_modes`, `mode_weights`, `is_multimodal`, `uncertainty`,
`posterior_entropy`, `nsamples`, `level`, `certainty_threshold`, and
`network`.

## Details

Per-gene marginals, `max_prob` and `role` are conditional on the
dominant partition mode (the mode with the largest posterior weight);
genes that switch modules *between* modes can look certain within it.
Check `is_multimodal` / `mode_table` before reading `role` as global
certainty. Consensus labels (and the marginal columns and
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
#>     1 1      1 1           0                 0           72.00561
```
