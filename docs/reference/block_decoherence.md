# Attribute regulatory decoherence across SBM modules and edge structure

Integrates block-level and edge-level CILP tests (Lea et al. 2019,
*eLife* 8:e40538) with
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
to classify each SBM module as `"decoherent"` (systematic weakening of
coordination), `"hypercoherent"` (gain of coordination), `"mixed"`, or
`"stable"`.

## Usage

``` r
block_decoherence(
  x,
  network = NULL,
  formula = NULL,
  col_data = NULL,
  contrast = NULL,
  padj_threshold = 0.05,
  ...
)
```

## Arguments

- x:

  Either expression data (`matrix`/`SummarizedExperiment`/`DGEList`) or
  a pre-fitted `"gensbm_cilp"` object (with `scope = "blocks"` or
  `"edges"`).

- network:

  `"gensbm_network"` or `"gensbm_layered_network"` (optional when `x`
  already carries `network`).

- formula:

  Sample-level formula passed to
  [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  when computing block and edge CILP from raw expression.

- col_data:

  Sample metadata `data.frame`.

- contrast:

  Contrast passed to
  [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md).

- padj_threshold:

  BH FDR cutoff (default `0.05`).

- ...:

  Additional arguments forwarded to
  [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md).

## Value

An S3 object of class `"gensbm_decoherence"` containing `modules`
(per-block decoherence + assortativity summary), `cilp_blocks`,
`cilp_edges`, and `global`.

## Examples

``` r
data(tcga_brca_example)
net <- fit_expression_network(
  tcga_brca_example$expr,
  col_data = tcga_brca_example$col_data,
  design = ~ sample_type + age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
dec <- block_decoherence(
  tcga_brca_example$expr, net,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  strata = "sample_type"
)
dec
#> <gensbm_decoherence: 2 blocks (contrast = sample_typetumor, mean shift = +0.007)>
#>   Status: 0 decoherent, 0 hypercoherent, 2 mixed, 0 stable
#>  module size assort blk_est blk_padj wk_ed st_ed status
#>      M2   71   0.64  -0.076    0.178    25     9  mixed
#>      M1   79   0.64   0.090    0.178     4     7  mixed
```
