# Build an aligned multilayer co-expression graph across conditions or cohorts

Harmonizes shared genes across two or more conditions/cohorts, projects
out optional nuisance covariates per layer, estimates each condition's
network (`"pcor_shrink"`, `"shrink_cov"`, `"mdl_cov"`, or `"auto"`), and
constructs an aligned undirected multilayer `rgraphtool` graph with
`"layer"` and `"z_pcor"` edge attributes.

## Usage

``` r
build_layered_expression_graph(
  expr,
  condition = NULL,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  method = c("pcor_shrink", "auto", "mdl_cov", "shrink_cov"),
  density = 0.02,
  top_n = NULL,
  transform = c("zscore", "nonparanormal", "none"),
  fallback = TRUE,
  xdelta = 0.001,
  xl1 = NULL,
  refresh_every = 3L,
  merge_split = TRUE,
  niter = 25L,
  nthreads = NULL
)
```

## Arguments

- expr:

  Either a named list of expression matrices / `SummarizedExperiment` /
  `DGEList` objects (one per condition), or a single expression object
  split by `condition`.

- condition:

  When `expr` is a single object, a column name in `col_data` or a
  vector of length `ncol(expr)` with at least 2 levels.

- col_data:

  Sample metadata `data.frame` (or list of `data.frame`s when `expr` is
  a list).

- design:

  Optional nuisance formula or design matrix (or list thereof) projected
  out per condition via
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md).

- assay:

  Optional assay name or index for `SummarizedExperiment` inputs.

- method:

  Per-layer network estimation method: `"pcor_shrink"` (default, gives
  dense aligned layers for cross-condition comparison), `"auto"`,
  `"mdl_cov"`, or `"shrink_cov"`.

- density:

  Target upper-triangle edge density per layer when using
  `"pcor_shrink"` (default `0.02`).

- top_n:

  Optional cap on shared genes ranked by mean across-layer residual
  variance.

- transform:

  Row scaling/transformation applied per layer: `"zscore"` (default),
  `"nonparanormal"`, or `"none"`.

- fallback:

  Logical; whether `"auto"` falls back on 0-edge collapse (default
  `TRUE`).

- xdelta, xl1, refresh_every, merge_split, niter:

  `PseudoNormal` options when using `"mdl_cov"` or `"shrink_cov"`.

- nthreads:

  Optional number of OpenMP/C++ threads.

## Value

An S3 object of class `"gensbm_layered_graph"`.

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
lg <- build_layered_expression_graph(list(ctrl = e1, treat = e2), density = 0.2)
lg
#> <gensbm_layered_graph: 20 genes, 2 layers (ctrl, treat), 76 total edges (69 unique pairs)>
#>  layer layer_name n_samples df_resid      method n_edges
#>      1       ctrl        30       30 pcor_shrink      38
#>      2      treat        30       30 pcor_shrink      38
```
