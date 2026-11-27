# Curated paired TCGA-BRCA Tumor vs. Normal RNA-seq benchmark dataset

A real human breast invasive carcinoma (TCGA-BRCA) RNA-seq benchmark
dataset containing `150` expressed genes measured across `200` paired
samples (`100` `"Solid Tissue Normal"` and `100` `"Primary Tumor"` from
`100` paired donors) retrieved via `recount3`. Expression values are
library-size normalized \\(\log_2(\text{CPM} + 1)\\) across `125`
curated breast-cancer hallmark genes spanning six pathways plus the `25`
highest-variance expressed genes.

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
