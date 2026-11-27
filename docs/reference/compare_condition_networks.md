# Compare conserved vs. rewired layered co-expression models

Tests whether co-expression across conditions/cohorts is best explained
by a conserved block affinity structure (`edge_covariates`,
`pp_edge_covariates`) or by condition-specific rewiring
(`independent_layers`, `pp_independent_layers`), using
[`rgraphtool::compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.html).

## Usage

``` r
compare_condition_networks(
  network,
  condition = NULL,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  blocks = c("auto", "general", "modular"),
  models = NULL,
  nested = TRUE,
  weighted = TRUE,
  types = "real-normal",
  params = "microcanonical",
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
  nthreads = NULL,
  ...
)
```

## Arguments

- network:

  A `"gensbm_layered_network"`, `"gensbm_layered_graph"`, or raw
  expression input accepted by
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md).

- condition, col_data, design, assay:

  Passed to
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  when `network` is raw expression data.

- blocks:

  Candidate model scope when `models = NULL`: `"auto"` (compares both
  general layered SBMs and assortative layered planted-partition
  models), `"general"`, or `"modular"`.

- models:

  Optional character vector overriding `blocks` (subset of valid models
  in
  [`rgraphtool::compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.html)).

- nested:

  Logical; whether layered SBMs should be hierarchical (`TRUE`, default)
  or flat (`FALSE`).

- weighted:

  Logical; whether to include `"z_pcor"` edge weights (default `TRUE`).

- types, params:

  Edge covariate specification passed to `rgraphtool`.

- degree_corrected, degree_prior:

  Degree sequence options.

- method:

  Comparison criterion: `"map"` (description length) or `"posterior"`
  (marginal likelihood via `model_evidence()`).

- evidence_method:

  Evidence estimator when `method = "posterior"`.

- nruns, nsamples, thin, burnin, mle, B_min, B_max, refine, nthreads:

  Passed to
  [`rgraphtool::compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.html).

- ...:

  Additional arguments forwarded to
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  when `network` is raw expression data.

## Value

An S3 object of class `"gensbm_condition_comparison"`.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 30L
g_true <- rgraphtool::graph_create(N, directed = FALSE)
rgraphtool::graph_add_edges(g_true, rbind(t(combn(1:10, 2L)), t(combn(11:20, 2L))))
e1 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
                                           n_samples = M, burnin = 80L,
                                           mode = "equilibrium")
e2 <- rgraphtool::simulate_normal_dynamics(g_true, weights = 0.3, sigma = 0.7,
                                           n_samples = M, burnin = 80L,
                                           mode = "equilibrium")
rownames(e1) <- rownames(e2) <- paste0("G", seq_len(N))
cmp <- compare_condition_networks(list(ctrl = e1, treat = e2), density = 0.25)
cmp
#> <gensbm_condition_comparison (nested, 2 layers [ctrl, treat], MAP, weighted)>
#>                  model independent B description_length delta posterior_weight
#>        edge_covariates       FALSE 1            129.468 0.000          0.49600
#>     pp_edge_covariates       FALSE 1            129.468 0.000          0.49600
#>     independent_layers        TRUE 1            134.247 4.779          0.00417
#>  pp_independent_layers        TRUE 1            134.247 4.779          0.00417
#> Verdict: conserved co-expression supported (best = edge_covariates, logBF_rewired = -4.779)
```
