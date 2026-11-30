# Module eigengenes (first principal component, sign-aligned)

Module eigengenes (first principal component, sign-aligned)

## Usage

``` r
module_eigengenes(expr, blocks, level = 0L, min_module_size = 2L, assay = NULL)
```

## Arguments

- expr:

  Numeric `N x M` expression matrix, a `SummarizedExperiment`, or a
  `DGEList`.

- blocks:

  Integer block vector of length `N`, a `gensbm_network` object, or an
  `rgraphtool` flat, nested, or dynamics block state.

- level:

  Hierarchy level (`0L` = finest) for hierarchical states or
  `gensbm_network` objects.

- min_module_size:

  Minimum number of genes required to compute a module eigengene.

- assay:

  Optional assay name or index when `expr` is a `SummarizedExperiment`.

## Value

List with `eigengenes` (`M x B_kept` matrix), `pve` (variance explained
by PC1 per module), and `block_sizes`.

## Examples

``` r
set.seed(1)
expr <- matrix(rnorm(12 * 20), nrow = 12, ncol = 20)
blocks <- rep(1:3, each = 4)
me <- module_eigengenes(expr, blocks)
dim(me$eigengenes)
#> [1] 20  3
```
