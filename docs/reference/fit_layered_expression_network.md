# Fit one block model to the networks of several conditions

Takes or builds a
[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
and fits a layered stochastic block model to it (`"general"`,
`"modular"`, or `"auto"`). It can also compare shared against separate
conditions with
[`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md).

## Usage

``` r
fit_layered_expression_network(
  expr,
  condition = NULL,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  method = c("pcor_shrink", "auto", "mdl_cov", "shrink_cov"),
  blocks = c("auto", "general", "modular"),
  layers_mode = c("auto", "independent", "conserved"),
  nested = TRUE,
  comparison_method = c("map", "posterior"),
  weighted = TRUE,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  density = 0.02,
  top_n = NULL,
  transform = c("zscore", "nonparanormal", "none"),
  nthreads = NULL,
  min_module_size = 2L,
  nruns = 5L,
  cores = NULL,
  polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
  polish_args = list(),
  ...
)
```

## Arguments

- expr:

  A `"gensbm_layered_graph"` or expression data accepted by
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md).

- condition, col_data, design, assay, method, density, top_n, transform:

  Passed to
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  when `expr` is not already a `"gensbm_layered_graph"`.

- blocks:

  Block model: `"auto"` (default, compares general and modular layered
  models), `"general"` (layered weighted SBM), or `"modular"` (layered
  weighted planted-partition).

- layers_mode:

  How the layers are coupled: `"auto"` (default, tests conserved vs.
  rewired via
  [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md)),
  `"conserved"` (`independent = FALSE`), or `"independent"`
  (`independent = TRUE`).

- nested:

  Whether general layered SBMs are hierarchical (`TRUE`, default) or
  flat (`FALSE`).

- comparison_method:

  Criterion (`"map"` or `"posterior"`) when `blocks` or `layers_mode` is
  `"auto"`.

- weighted, degree_corrected, degree_prior:

  Model fitting options passed to `rgraphtool`.

- nthreads:

  Number of `rgraphtool` threads (`NULL` leaves the current setting
  unchanged).

- min_module_size:

  Minimum module size for per-layer
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  calculation (default `2L`).

- nruns:

  Number of independent minimizations per fitted model (default `5L`);
  the best one is kept.

- cores:

  Number of worker processes running the `nruns` starts in parallel (see
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)).

- polish:

  Optional post-fit SBM refinement via
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md):
  `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or
  `"restarts"`.

- polish_args:

  Optional named list of arguments forwarded to
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).

- ...:

  Further arguments passed to
  [`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
  or
  [`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md).

## Value

An object of class `"gensbm_layered_network"`.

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
lnet <- fit_layered_expression_network(list(ctrl = e1, treat = e2), density = 0.25)
lnet
#> <gensbm_layered_network (edge_covariates, conserved): 20 genes, 2 layers [ctrl, treat], B0 = 1, B1 = 1, DL = 156.23>
```
