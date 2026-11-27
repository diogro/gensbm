# Compare stochastic block model classes and the B = 1 null model

Compares hierarchical (`"sbm_nested"`), flat (`"sbm_flat"`),
planted-partition (`"pp"`, `"pp_uniform"`), and homogeneous single-block
(`"null"`, \$B = 1\$) models on an inferred co-expression network via
minimum description length (`method = "map"`) or Bayesian marginal
likelihood (`method = "posterior"`).

## Usage

``` r
compare_expression_models(
  network,
  models = c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null"),
  weights = NULL,
  types = "real-normal",
  params = "microcanonical",
  weighted = TRUE,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  method = c("map", "posterior"),
  evidence_method = c("variational", "importance"),
  nruns = 1L,
  nsamples = 200L,
  thin = 5L,
  burnin = NULL,
  mle = TRUE,
  B_min = 1L,
  B_max = Inf,
  refine = TRUE,
  nthreads = NULL
)
```

## Arguments

- network:

  A `gensbm_network` object returned by
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md),
  or an `rgraphtool_graph`.

- models:

  Character vector of candidate models from
  `c("sbm_nested", "sbm_flat", "pp", "pp_uniform", "null")`.

- weights:

  Optional numeric edge-weight vector or edge property name. When `NULL`
  and `weighted = TRUE`, uses `"z_pcor"` or `"weight"` from `network`.

- types:

  Edge covariate likelihood type passed to `rgraphtool` (default
  `"real-normal"`).

- params:

  Edge covariate parameter mode (default `"microcanonical"`).

- weighted:

  Logical; whether to include edge weights (default `TRUE`).

- degree_corrected:

  Logical; whether to use degree-corrected SBMs (default `TRUE`).

- degree_prior:

  Degree sequence prior (`"distributed"` or `"uniform"`).

- method:

  Comparison criterion: `"map"` (description length) or `"posterior"`
  (marginal likelihood via
  [`rgraphtool::model_evidence()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.html)).

- evidence_method:

  Evidence estimator when `method = "posterior"` (`"variational"` or
  `"importance"`).

- nruns:

  Number of greedy restarts per model class (default `1L`).

- nsamples:

  Posterior MCMC samples when `method = "posterior"`.

- thin:

  Thinning interval when `method = "posterior"`.

- burnin:

  Burn-in sweeps when `method = "posterior"`.

- mle:

  Whether to initialize posterior sampling at MLE when
  `method = "posterior"`.

- B_min, B_max:

  Minimum and maximum number of blocks for non-null models.

- refine:

  Logical; whether to run local merge-split refinement.

- nthreads:

  Optional number of OpenMP/C++ threads (`NULL` leaves the current
  `rgraphtool` setting unchanged).

## Value

An S3 object of class `"gensbm_model_comparison"` containing `summary`,
`best_model`, `best_state`, `states`, `log_bayes_factors`, `is_modular`,
`log_bf_vs_null`, `weighted`, `types`, `degree_corrected`,
`degree_prior`, `method`, and `evidence_method`.

## Examples

``` r
set.seed(42)
N <- 24L
M <- 36L
g_true <- rgraphtool::graph_create(N, directed = FALSE)
rgraphtool::graph_add_edges(
  g_true,
  rbind(t(combn(1:8, 2L)), t(combn(9:16, 2L)), t(combn(17:24, 2L)))
)
expr <- rgraphtool::simulate_normal_dynamics(
  g_true, weights = 0.35, sigma = 0.7, n_samples = M, burnin = 80L,
  mode = "equilibrium"
)
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.25)
cmp <- compare_expression_models(net)
cmp
#> <gensbm_model_comparison (DC, MAP, weighted (real-normal))>
#>       model B description_length delta posterior_weight log_bf_vs_null
#>  pp_uniform 5            107.935 0.000            0.652          2.014
#>        null 1            109.949 2.014            0.087          0.000
#>  sbm_nested 1            109.949 2.014            0.087          0.000
#>    sbm_flat 1            109.949 2.014            0.087          0.000
#>          pp 1            109.949 2.014            0.087          0.000
#> Best model: pp_uniform (modular structure supported over B = 1 null)
```
