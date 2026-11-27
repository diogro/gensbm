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
#> <gensbm_posterior: 20 samples, K = 1 mode, B = 2, core = 17, bridge = 3, mean certainty = 0.940>
#>  mode  M weight B uncertainty posterior_entropy description_length
#>     1 20      1 2        0.06          2.383196           105.0228
```
