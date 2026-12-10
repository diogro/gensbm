# Build a layered co-expression graph, one layer per condition

Matches the genes of two or more conditions or cohorts, projects out
nuisance covariates within each, estimates each condition's network
(`"pcor_shrink"`, `"shrink_cov"`, `"mdl_cov"`, or `"auto"`), and puts
the networks in one undirected `rgraphtool` graph as layers, with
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
  nthreads = NULL,
  shrinkage = c("common", "per_layer"),
  genes = c("intersect", "union")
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

  Optional cap on genes ranked by mean across-layer residual variance
  (averaged over the layers measuring each gene).

- transform:

  Row scaling/transformation applied per layer: `"zscore"` (default),
  `"nonparanormal"`, or `"none"`.

- fallback:

  Whether `"auto"` tries the next estimator when a network has no edges
  (default `TRUE`).

- xdelta, xl1, refresh_every, merge_split, niter:

  `PseudoNormal` options when using `"mdl_cov"` or `"shrink_cov"`.

- nthreads:

  Number of `rgraphtool` threads (`NULL` leaves the current setting
  unchanged).

- shrinkage:

  Partial-correlation shrinkage across layers: `"common"` (default) uses
  one intensity estimated from the pooled layers, so conditions of
  different size are shrunk equally and their partial correlations are
  comparable; `"per_layer"` estimates one per layer. With
  `genes = "union"` the common intensity is estimated on the genes
  measured in every layer.

- genes:

  Which genes enter the graph: `"intersect"` (default) keeps the genes
  measured in every condition; `"union"` keeps every gene measured in
  any condition (see Details). When the conditions have different genes,
  `"intersect"` reports how many are dropped and which condition limits
  the set (a warning when more than half are dropped). This is the usual
  case after the per-cell-type noise filter of
  [`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md).

## Value

An object of class `"gensbm_layered_graph"`.

## Details

With `method = "auto"`, one estimator is chosen for all layers from the
smallest layer's residual df, so every layer is estimated the same way.

With `genes = "union"`, each condition's network is estimated on the
genes measured in that condition, and the graph has one vertex per gene
in the union. `gene_present` (genes x layers) records where each gene
was measured; it is passed as the known per-layer vertex set to the
independent-layers fits (see
[`rgraphtool::layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.html)),
so a gene's absence from a condition is not read as loss of all its
edges. Partial correlations condition on all genes of a layer, so for
shared pairs they differ between conditions partly because the gene sets
differ. The between-condition analyses
([`compare_condition_networks()`](https://diogro.github.io/gensbm/reference/compare_condition_networks.md),
[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md),
[`differential_hubs()`](https://diogro.github.io/gensbm/reference/differential_hubs.md),
[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md))
therefore re-estimate the compared layers on their shared genes. Edges
of genes measured in only one condition are reported separately rather
than tested. Union-edge `weight` and `z` are `NA` in layers that do not
measure both genes.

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
#> <gensbm_layered_graph: 20 genes, 2 layers (ctrl, treat), 76 total edges (70 unique pairs)>
#>  layer layer_name n_genes n_samples df_resid      method n_edges    lambda
#>      1       ctrl      20        30       29 pcor_shrink      38 0.6726657
#>      2      treat      20        30       29 pcor_shrink      38 0.6726657
```
