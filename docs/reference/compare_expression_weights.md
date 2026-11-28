# Compare edge-weight likelihood models on a co-expression graph

Wraps
[`rgraphtool::compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.html)
on a `gensbm_network` or weighted `rgraphtool_graph` to test which
continuous or transformed edge-weight distribution best explains
observed co-expression edge weights.

## Usage

``` r
compare_expression_weights(
  network,
  weights = NULL,
  candidates = NULL,
  nested = TRUE,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  method = c("map", "posterior"),
  evidence_method = c("variational", "importance"),
  nruns = 5L,
  cores = NULL,
  nsamples = 200L,
  thin = 5L,
  burnin = NULL,
  mle = TRUE,
  B_min = 1L,
  B_max = Inf,
  refine = TRUE
)
```

## Arguments

- network:

  A `gensbm_network` object or weighted `rgraphtool_graph`.

- weights:

  Optional numeric edge-weight vector or edge property name (defaults to
  `"z_pcor"` or `"weight"`).

- candidates:

  Optional candidate weight specs passed to
  [`rgraphtool::compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.html).

- nested:

  Logical; whether to compare nested (`TRUE`, default) or flat weighted
  SBMs.

- degree_corrected:

  Logical; whether to use degree-corrected SBMs.

- degree_prior:

  Degree sequence prior (`"distributed"` or `"uniform"`).

- method:

  Comparison criterion (`"map"` or `"posterior"`).

- evidence_method:

  Evidence estimator when `method = "posterior"`.

- nruns:

  Number of greedy restarts per candidate (default `5L`).

- cores:

  Number of worker processes running the `nruns` starts in parallel (see
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)).

- nsamples, thin, burnin, mle:

  Posterior evidence sampling parameters.

- B_min, B_max:

  Minimum and maximum number of blocks.

- refine:

  Logical; whether to run local merge-split refinement.

## Value

An `"rgraphtool_weight_model_comparison"` object.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 30L
g_true <- rgraphtool::graph_create(N, directed = FALSE)
rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
expr <- rgraphtool::simulate_normal_dynamics(
  g_true, weights = 0.35, sigma = 0.7, n_samples = M, burnin = 80L,
  mode = "equilibrium"
)
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
wcmp <- compare_expression_weights(net, candidates = c("real-normal"))
wcmp
#> <weighted SBM model comparison (nested, DC, MAP)>
#>        model B description_length jacobian_adj delta posterior_weight
#>  real-normal 1              2.909            0     0                1
#> Best weight model: real-normal
```
