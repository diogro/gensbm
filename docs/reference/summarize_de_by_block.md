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
#> 1     2     M2   49        49    47 0.9591837 -0.6162618   0.293340   0.1020408
#> 2     1     M1  101       101    92 0.9108911 -0.2936849   0.327409   0.1089109
#>   top_gene enrichment_pvalue enrichment_padj
#> 1  COL11A1         0.2389091       0.4778182
#> 2  COL10A1         0.9260775       0.9260775
```
