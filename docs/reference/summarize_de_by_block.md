# Summarize a differential expression table by block

Takes a gene-level table from `DESeq2`, `edgeR`, `limma` or `gensbm`.
For each block of a network, or module of a functional-modules fit, it
counts the DE genes, measures how far they agree in direction, and tests
the block for an excess of DE genes (hypergeometric test).

## Usage

``` r
summarize_de_by_block(
  de_table,
  network,
  level = 0L,
  gene_col = NULL,
  lfc_col = NULL,
  stat_col = NULL,
  padj_col = NULL,
  padj_threshold = 0.05
)
```

## Arguments

- de_table:

  Data frame (or `DESeqResults`-coercible table) containing gene-level
  differential expression statistics.

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object, or a
  `"gensbm_functional_modules"` fit
  ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)),
  whose reported modules (`level = 1L` for programs) are then
  summarized.

- level:

  SBM hierarchy level (`0L` = finest).

- gene_col, lfc_col, stat_col, padj_col:

  Optional column names; when `NULL`, auto-detects rownames plus
  standard `DESeq2`, `edgeR`, `limma`, or `gensbm` column names.

- padj_threshold:

  Adjusted p-value cutoff defining DE genes (default `0.05`).

## Value

A `data.frame` with one row per SBM block containing `block`, `module`,
`size`, `n_matched`, `n_sig`, `frac_sig`, `mean_lfc`, `median_lfc`,
`concordance`, `top_gene`, `enrichment_pvalue`, and `enrichment_padj`.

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
de_eb <- differential_expression(
  tcga_brca_example$expr, net,
  design = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor"
)
summarize_de_by_block(de_eb$genes, net)
#>   block module size n_matched n_sig  frac_sig   mean_lfc median_lfc concordance
#> 1     2     M2   53        53    51 0.9622642 -0.3777940  0.8619499  0.20754717
#> 2     1     M1   97        97    88 0.9072165 -0.4238625  0.2010507  0.05154639
#>   top_gene enrichment_pvalue enrichment_padj
#> 1     TPX2         0.1837648       0.3675296
#> 2  COL10A1         0.9485382       0.9485382
```
