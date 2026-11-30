# TCGA breast cancer example: paired tumour and normal samples

150 genes in 200 samples of TCGA breast invasive carcinoma (TCGA-BRCA):
a `"Solid Tissue Normal"` and a `"Primary Tumor"` sample from each of
100 donors, retrieved with `recount3`. Expression is library-size
normalized \\\log_2(\text{CPM} + 1)\\. The genes are 125 breast-cancer
hallmark genes from six pathways and the 25 highest-variance expressed
genes.

## Usage

``` r
data(tcga_brca_example)
```

## Format

A list with 3 elements:

- expr:

  Numeric `150 x 200` normalized expression matrix (`genes x samples`).

- col_data:

  `data.frame` of sample metadata (`sample`, `donor_id`, `sample_type`
  with levels `c("normal", "tumor")`, `age` at initial pathologic
  diagnosis, and `tissue_site`).

- gene_sets:

  Named list of 6 breast-cancer hallmark gene sets
  (`Cell_Cycle_Proliferation`, `Luminal_ER_Signaling`,
  `Adipose_Normal_Stroma`, `ECM_Remodeling`, `Immune_Interferon`,
  `Basal_Myoepithelial`).

## Source

Derived locally from TCGA-BRCA raw counts via `recount3`.

## References

Cancer Genome Atlas Network (2012). Comprehensive molecular portraits of
human breast tumours. *Nature*, 490(7418), 61–70.

Wilks, C., Zheng, S. C., Chen, F. Y., Charles, R., Solomon, B., Ling, J.
P., Imada, E. L., Zhang, D., Joseph, L., Leek, J. T., Jaffe, A. E.,
Nellore, A., Collado-Torres, L., Hansen, K. D., & Langmead, B. (2021).
recount3: summaries and queries for large-scale RNA-seq expression and
splicing. *Genome Biology*, 22, 323.
