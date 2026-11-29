# Polish SBM block partitions with MCMC equilibration, simulated annealing, or restarts

Refines the fitted stochastic block model partition on complex or rugged
co-expression landscapes where fast greedy heuristics can settle in
local optima. Wraps
[`rgraphtool::mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
[`rgraphtool::mcmc_anneal()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
[`rgraphtool::mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html),
and multi-start restarts (plus optional zero-temperature merge-split
quenching `beta = Inf`), keeping the minimum description-length
partition when `keep_best = TRUE`.

## Usage

``` r
polish_network(
  network,
  method = c("equilibrate", "anneal", "mcmc", "restarts"),
  beta = 1,
  beta_range = c(1, 10),
  niter = 50L,
  wait = 100L,
  nbreaks = 2L,
  max_niter = 500L,
  multiflip = TRUE,
  quench = TRUE,
  quench_niter = 15L,
  keep_best = TRUE,
  nruns = 3L,
  cores = NULL,
  joint = FALSE,
  history = FALSE,
  mcmc_args = list(),
  expr = NULL,
  min_module_size = 2L,
  nthreads = NULL,
  verbose = FALSE
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- method:

  Polishing strategy: `"equilibrate"` (default, Markov-chain
  equilibration via
  [`rgraphtool::mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)),
  `"anneal"` (simulated annealing cooling over `beta_range` via
  [`rgraphtool::mcmc_anneal()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)),
  `"mcmc"` (fixed-temperature multiflip sweeps via
  [`rgraphtool::mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)),
  or `"restarts"` (multiple perturbed simulated-annealing /
  equilibration runs).

- beta:

  Inverse temperature for `method = "mcmc"` (or finite-T dynamics sweeps
  when `joint = TRUE`, default `1`).

- beta_range:

  Length-2 positive vector `c(beta_start, beta_end)` for
  `method = "anneal"` and `"restarts"` (default `c(1, 10)`).

- niter:

  Number of sweeps per pass (`method = "mcmc"` / `"anneal"`, or coupled
  `reconstruct_dynamics()` iterations when `joint = TRUE`, default
  `50L`).

- wait:

  Equilibration patience sweeps passed to
  [`rgraphtool::mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html)
  (default `100L`).

- nbreaks:

  Number of plateau breaks for equilibration convergence (default `2L`).

- max_niter:

  Hard cap on sweeps inside equilibration (default `500L`).

- multiflip:

  Logical; whether to use merge-split multiflip MCMC proposals (default
  `TRUE`).

- quench:

  Logical; whether to finish each pass with a zero-temperature greedy
  quench (`beta = Inf`, default `TRUE`).

- quench_niter:

  Number of greedy quench sweeps when `quench = TRUE` (default `15L`).

- keep_best:

  Logical; keep the lower description-length partition between
  pre-polish and post-polish states (default `TRUE`).

- nruns:

  Number of multi-start runs when `method = "restarts"` (default `3L`).

- cores:

  Number of worker processes running the `restarts` in parallel (see
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)).

- joint:

  Logical; for `"mdl_cov"` / `"shrink_cov"` dynamics states, whether to
  re-run coupled network+block reconstruction via
  [`rgraphtool::reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.html)
  (`TRUE`) or polish blocks on the extracted weighted graph (`FALSE`,
  default).

- history:

  Logical; whether to record per-sweep entropy/temperature traces for
  [`plot_polish_history()`](https://diogro.github.io/gensbm/reference/plot_polish_history.md)
  (default `FALSE`).

- mcmc_args:

  Named list of extra arguments forwarded to
  [`rgraphtool::mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.html).

- expr:

  Optional expression matrix/object matching `network` used to refresh
  `network$eigengenes` after polishing single-condition networks.

- min_module_size:

  Minimum module size passed to
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  when refreshing eigengenes (default `2L`).

- nthreads:

  Optional number of OpenMP/C++ threads.

- verbose:

  Logical; print C++ equilibration/annealing progress.

## Value

The updated `"gensbm_network"` or `"gensbm_layered_network"` object with
refreshed `blocks`, `blocks_l1`, `state`, `entropy`, `is_modular`, and a
`polish` summary list. Stored posterior samples (`bs_samples`) are
cleared, so
[`sample_module_posterior()`](https://diogro.github.io/gensbm/reference/sample_module_posterior.md)
draws fresh samples. For a dynamics network polished with
`joint = FALSE`, `entropy` keeps the joint dynamics description length
and the SBM description lengths are reported in `polish$dl_before` /
`polish$dl_after`.

## Examples

``` r
set.seed(42)
N <- 20L
Om <- matrix(0, N, N)
for (i in 1:9) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
for (i in 11:19) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
diag(Om) <- rowSums(abs(Om)) + 0.2
expr <- t(matrix(rnorm(36 * N), 36, N) %*% chol(solve(Om)))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.2)
net_p <- polish_network(net, method = "anneal", niter = 10L, wait = 15L,
                        max_niter = 40L, history = TRUE)
net_p
#> <gensbm_network (pcor_shrink, null): 20 genes, 38 edges, B0 = 1, df_resid = 35, DL = 61.91 [null: no modular structure] [polished: anneal, dS = 0.00]>
#>   blocks gain 0.0 nats over one block
```
