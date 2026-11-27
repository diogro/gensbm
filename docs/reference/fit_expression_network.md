# Fit a regime-aware gene co-expression network and SBM hierarchy

High-level entry point wrapping covariate orthogonalization, two-stage
automatic model selection (Stage 1 graph estimator with 0-edge collapse
guardrail when `method = "auto"` and `fallback = TRUE`; Stage 2
community structure selection across general SBMs, assortative
planted-partition modules, and the `B = 1` null model), and module
eigengene extraction.

## Usage

``` r
fit_expression_network(
  expr,
  col_data = NULL,
  design = NULL,
  assay = NULL,
  method = c("auto", "mdl_cov", "shrink_cov", "pcor_shrink"),
  blocks = c("auto", "general", "modular"),
  nested = TRUE,
  fallback = TRUE,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  weight_model = c("magnitude", "signed", "unweighted"),
  density = 0.02,
  transform = c("zscore", "nonparanormal", "none"),
  xdelta = 0.001,
  xl1 = NULL,
  refresh_every = 3L,
  merge_split = TRUE,
  niter = 25L,
  nsamples = 0L,
  nthreads = NULL,
  min_module_size = 2L,
  polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
  polish_args = list()
)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix (genes x samples), a
  `SummarizedExperiment` (including `DESeqTransform`), or a `DGEList`.

- col_data:

  Optional `data.frame` of sample metadata when `design` is a formula.
  Extracted automatically from Bioconductor containers when omitted.

- design:

  Optional nuisance formula or `M x p` design matrix to project out via
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)
  before inference.

- assay:

  Optional assay name or index when `expr` is a `SummarizedExperiment`.

- method:

  Inference backend: `"auto"` (default, chooses via
  [`select_network_method()`](https://diogro.github.io/gensbm/reference/select_network_method.md)
  with automatic collapse guardrail if `fallback` is `TRUE`),
  `"mdl_cov"`, `"shrink_cov"`, or `"pcor_shrink"`.

- blocks:

  Community block structure: `"auto"` (default, compares general SBMs,
  assortative planted-partition modules, and the `B = 1` null model when
  `method = "pcor_shrink"`, or uses the coupled nested SBM for
  covariance-based `PseudoNormal`), `"general"` (full block-affinity
  SBM, hierarchical when `nested = TRUE`), or `"modular"` (strictly
  assortative planted-partition co-expression modules via
  [`compare_expression_models()`](https://diogro.github.io/gensbm/reference/compare_expression_models.md)).

- nested:

  Logical; whether `"general"` SBMs should be hierarchical (`TRUE`,
  default) or flat (`FALSE`).

- fallback:

  Logical; when `method = "auto"`, automatically fall back from
  `"mdl_cov"` to `"shrink_cov"` to `"pcor_shrink"` if reconstruction
  collapses to `0` edges (default `TRUE`).

- degree_corrected:

  Logical; whether to use degree-corrected block models (default
  `TRUE`).

- degree_prior:

  Degree sequence prior (`"distributed"` or `"uniform"`).

- weight_model:

  Edge-weight likelihood mode when `method = "pcor_shrink"`:
  `"magnitude"` (default, positive `abs(atanh(pcor))` with
  `"real-exponential"` to avoid bimodal sign-splitting artifacts on
  two-sided `abs(pcor)`-thresholded graphs), `"signed"` (signed
  `atanh(pcor)` with `"real-normal"`), or `"unweighted"` (topology
  only).

- density:

  Target upper-triangle edge density when `method = "pcor_shrink"`
  (default `0.02`).

- transform:

  Row scaling/transformation applied to input residuals: `"zscore"`
  (default), `"nonparanormal"`, or `"none"`.

- xdelta:

  Quantization precision for edge weights in `PseudoNormal` (default
  `1e-3`).

- xl1:

  Optional L1 weight penalty (`NULL` uses `1.0` for `"mdl_cov"` and
  `0.25` for `"shrink_cov"`).

- refresh_every:

  Active-set candidate refresh cadence in Phase 1 (default `3L`).

- merge_split:

  Whether to enable `DynBlockPrior::merge_split_sweep()` during dynamics
  reconstruction (default `TRUE`).

- niter:

  Number of greedy reconstruction iterations (default `25L`).

- nsamples:

  Number of Phase 2 posterior samples (default `0L`).

- nthreads:

  Optional number of OpenMP/C++ threads (`NULL` leaves the current
  `rgraphtool` setting unchanged).

- min_module_size:

  Minimum module size passed to
  [`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
  (default `2L`).

- polish:

  Optional post-fit SBM refinement via
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md):
  `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or
  `"restarts"`.

- polish_args:

  Optional named list of arguments forwarded to
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).

## Value

An S3 object of class `"gensbm_network"` containing `method`,
`block_structure`, `model`, `df_resid`, `n_genes`, `genes`, `edges`,
`blocks`, `blocks_l1`, `graph`, `state`, `entropy`, `is_modular`,
`model_comparison`, `fallback_from`, `weight_attr`, `weight_type`,
`eigengenes`, and `projection`.

## Examples

``` r
set.seed(42)
N <- 20L
M <- 25L
g_true <- rgraphtool::graph_create(N, directed = FALSE)
rgraphtool::graph_add_edges(g_true, rbind(cbind(1:9, 2:10), cbind(11:19, 12:20)))
expr <- rgraphtool::simulate_normal_dynamics(
  g_true, weights = 0.5, sigma = 0.7, n_samples = M, burnin = 80L,
  mode = "equilibrium"
)
rownames(expr) <- paste0("Gene", seq_len(N))
net <- fit_expression_network(expr, method = "pcor_shrink", density = 0.15)
net
#> <gensbm_network (pcor_shrink, null): 20 genes, 28 edges, B0 = 1, df_resid = 25, DL = 39.49 [null: no modular structure]>
```
