# Summarize external DESeq2, edgeR, limma, or gensbm DE results by SBM block

Maps an external differential-expression table onto the modules of a
`gensbm_network` or `gensbm_layered_network` and computes per-block DE
counts, directional concordance, and exact hypergeometric
block-enrichment p-values for DE genes.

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

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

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
#> 1     2     M2   78        78    73 0.9358974 -0.2874196  0.5131677  0.17948718
#> 2     1     M1   72        72    66 0.9166667 -0.5378883  0.1232516  0.02777778
#>   top_gene enrichment_pvalue enrichment_padj
#> 1  COL10A1         0.4441078       0.7774791
#> 2  COL11A1         0.7774791       0.7774791
```
