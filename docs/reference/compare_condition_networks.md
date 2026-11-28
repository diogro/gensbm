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
  nruns = 5L,
  cores = NULL,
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
  `nruns` (default `5L`) is the number of independent minimizations per
  model; the conserved-vs-rewired call compares the best of each, and a
  single run can land in a poor local optimum that flips the call.

- cores:

  Number of worker processes running the `nruns` starts in parallel (see
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)).

- ...:

  Additional arguments forwarded to
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  when `network` is raw expression data.

## Value

An S3 object of class `"gensbm_condition_comparison"`, including
`shared_genes`, the genes the models were fitted on.

## Details

The models are compared on the genes measured in every condition. For a
graph built with `genes = "union"`, each condition's network is
re-estimated on those shared genes first (see
[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md));
the fitted `states` then refer to `shared_genes`, not to all genes of
the layered graph.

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
#>        edge_covariates       FALSE 1            156.233 0.000          0.48500
#>     pp_edge_covariates       FALSE 1            156.233 0.000          0.48500
#>     independent_layers        TRUE 1            159.436 3.203          0.01970
#>  pp_independent_layers        TRUE 1            160.129 3.896          0.00986
#> Verdict: conserved co-expression supported (best = edge_covariates, logBF_rewired = -3.203)
```
