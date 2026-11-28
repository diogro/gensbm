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
  types = NULL,
  params = "microcanonical",
  weighted = TRUE,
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
  and `weighted = TRUE`, prefers `network$weight_attr` (or
  `"abs_z_pcor"`, `"z_pcor"`, `"weight"` in that order); a network
  fitted with `weight_model = "unweighted"` is compared unweighted. A
  numeric vector is read in `network$edges` row order for a
  `gensbm_network`, and in
  [`rgraphtool::graph_edges()`](https://diogro.github.io/rgraphtool/reference/graph.html)
  order for an `rgraphtool_graph`.

- types:

  Optional edge covariate likelihood type passed to `rgraphtool`. When
  `NULL` (default), inferred from the selected weight attribute
  (`"real-exponential"` for `"abs_z_pcor"`, otherwise `"real-normal"`).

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

  Number of greedy restarts per model class (default `5L`); the best run
  is kept.

- cores:

  Number of worker processes running the `nruns` starts in parallel (see
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)).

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
#> <gensbm_model_comparison (DC, MAP, weighted (real-exponential, discrete-binomial))>
#>       model B description_length delta posterior_weight log_bf_vs_null
#>        null 1             46.912     0              0.2              0
#>  sbm_nested 1             46.912     0              0.2              0
#>    sbm_flat 1             46.912     0              0.2              0
#>          pp 1             46.912     0              0.2              0
#>  pp_uniform 1             46.912     0              0.2              0
#> Best model: null (no modular structure supported over B = 1 null)
```
