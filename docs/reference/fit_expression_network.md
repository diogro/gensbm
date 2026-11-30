# Fit a gene co-expression network and its blocks

The main entry point. It projects out the nuisance `design`, estimates
the network, chooses the block structure, and computes module
eigengenes. With `method = "auto"` the estimator is chosen from the
sample size, and with `fallback = TRUE` another estimator is tried if
the first returns no edges. The block structure is chosen among general
SBMs, planted-partition modules, and a single block with no modules
(`B = 1`).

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
  weight_model = c("auto", "signed", "magnitude", "sign", "topology", "unweighted"),
  weight_scale = c("excess", "rank", "raw"),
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
  eigengenes = c("residuals", "raw"),
  nruns = 5L,
  cores = NULL,
  polish = c("none", "equilibrate", "anneal", "mcmc", "restarts"),
  polish_args = list(),
  null_reps = NULL,
  pcor_lambda = NULL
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
  `"mdl_cov"`, `"shrink_cov"`, or `"pcor_shrink"`. Both `"mdl_cov"` and
  `"shrink_cov"` reconstruct a PseudoNormal network from the exact
  residual second moments. `"mdl_cov"` puts quantized MDL priors on the
  edge weights and halves the pseudo-likelihood, the composite-
  likelihood correction for counting each edge's evidence in both
  endpoint conditionals. `"shrink_cov"` puts continuous Laplace (L1)
  priors on the weights at full pseudo-likelihood weight, which gives
  fewer edges at higher precision. `"pcor_shrink"` thresholds shrinkage
  partial correlations at `density`.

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

  How edge weights (`z = atanh(pcor)`) enter the block model when
  `method = "pcor_shrink"`. Each option is a hypothesis about what the
  weights say about blocks, and all four encode the same data, so their
  description lengths are comparable:

  - `"auto"` (default) fits all four and keeps the shortest description
    length; the comparison is returned as `weight_model_comparison`.

  - `"topology"`: blocks shape only which edges exist; the weights
    follow one global distribution. `"unweighted"` is an alias.

  - `"magnitude"`: the magnitude `|z|` depends on blocks (one normal per
    block pair); signs are edge-level and coded once for the whole
    graph, e.g. a module mixing activating and repressing partners.

  - `"sign"`: `|z|` and the sign probability both depend on blocks, e.g.
    anti-correlated module pairs from broad shifts between modules.

  - `"signed"`: one normal on `z` per block pair. A thresholded graph
    keeps only large `|z|`, so `z` is bimodal and one normal per block
    pair rewards splitting blocks by sign. It was the default before
    gensbm 0.11 and fitted worst in our comparisons (see NEWS).

- weight_scale:

  What the weight models describe when `method = "pcor_shrink"` (see
  `R/weight-models.R`):

  - `"excess"` (default): `"magnitude"` and `"sign"` model the excess
    `|z| - t` over the selection threshold `t` as exponential, which
    fits a thresholded tail; `"signed"` models `z` as normal.

  - `"rank"`: normal scores of the weights' ranks. No false splits on
    noise, but it also loses the scale of `z` and with it most
    weight-only block structure.

  - `"raw"`: a normal on `z` or `|z|`. The thresholded, skewed weights
    fit a normal badly and splitting blocks pays as a mixture: pure
    noise split into 2 blocks at any sample size. Kept for comparison.

- density:

  Target upper-triangle edge density when `method = "pcor_shrink"`
  (default `0.02`).

- transform:

  Residual scaling/transformation (see
  [`project_fixed_effects()`](https://diogro.github.io/gensbm/reference/project_fixed_effects.md)):
  `"zscore"` (default), `"nonparanormal"`, or `"none"`. Without a
  `design`, an intercept-only design is projected out, so one residual
  degree of freedom is spent on each gene's mean.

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

- eigengenes:

  Expression used for module eigengenes: `"residuals"` (default) uses
  the sample-space residuals after projecting out `design`, so
  eigengenes carry no nuisance (e.g. batch) signal; `"raw"` uses the
  input matrix.

- nruns:

  Number of independent SBM minimizations per model (default `5L`); the
  fit with the smallest description length is kept. Single runs can stop
  in poor local optima: on `example_expression` with
  `weight_model = "signed"`, one seed in six gave 3 modules with block
  assortativity 0.14 instead of 4 modules at 0.98. Applies to the SBM
  fits on `pcor_shrink` graphs and to the modular comparison of dynamics
  graphs.

- cores:

  Number of worker processes running the `nruns` starts in parallel
  (forked; `NULL` uses `getOption("gensbm.cores")`, then
  `getOption("rgraphtool.cores", 1L)`). Results do not depend on
  `cores`; total CPU use is `cores` x `nthreads`. Unavailable on
  Windows.

- polish:

  Optional post-fit SBM refinement via
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md):
  `"none"` (default), `"equilibrate"`, `"anneal"`, `"mcmc"`, or
  `"restarts"`.

- polish_args:

  Optional named list of arguments forwarded to
  [`polish_network()`](https://diogro.github.io/gensbm/reference/polish_network.md).

- null_reps:

  Low-df guard for `method = "pcor_shrink"`: the number of matched
  pure-noise datasets (same genes, residual df and density) whose
  description-length gain over a single block the network must beat to
  be called modular: the gain must exceed both their maximum and their
  mean + 3 sd. `NULL` (default) uses 3 when there are more than 10 genes
  per residual degree of freedom and 0 otherwise: with many genes per df
  the correlation graph of pure noise already looks modular (500 genes
  on 10 df gave 20-30 blocks). `0` turns it off. The noise gains and
  threshold are returned in `null_calibration`.

- pcor_lambda:

  Optional fixed shrinkage intensity in `[0, 1]` for
  `method = "pcor_shrink"` (`NULL` estimates it). The low-df guard uses
  it to shrink matched noise as hard as the data.

## Value

An S3 object of class `"gensbm_network"` containing `method`,
`block_structure`, `model`, `df_resid`, `n_genes`, `genes`, `edges`,
`blocks`, `blocks_l1`, `graph`, `state`, `entropy`, `is_modular`,
`model_comparison`, `fallback_from`, `weight_attr`, `weight_type`,
`dl_gap_vs_null` (description-length gain over a single block),
`null_calibration` (the matched-noise gains, when the low-df guard ran),
`shrink_lambda` (the pcor shrinkage intensity), `weight_params`,
`weight_scale`, `weight_model` (the model used; under `"auto"` the one
chosen), `weight_model_comparison` (description lengths of the weight
models, comparable across them), `eigengenes`, `eigengene_input`, and
`projection`.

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
#> <gensbm_network (pcor_shrink, null): 20 genes, 28 edges, B0 = 1, df_resid = 24, DL = 18.90 [null: no modular structure]>
#>   blocks gain 0.0 nats over one block
```
