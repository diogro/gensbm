# Single-cell data: from cells to modules per cell type

This article goes through the analysis of a single-cell RNA-seq dataset
with several donors: which genes vary together across donors within a
cell type, and whether that differs between cell types. The steps are:

1.  Sum the counts of each donor’s cells within each cell type
    ([`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)).
2.  Look at the depth of each cell type.
3.  Drop the genes that are only counting noise, within each cell type.
4.  Find modules in one cell type
    ([`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)).
5.  Compare cell types
    ([`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md),
    [`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)),
    after matching their depths.

[`vignette("count-data")`](https://diogro.github.io/gensbm/articles/count-data.md)
explains the count model behind steps 1 to 3.

``` r

library(gensbm)
```

## 1. A simulated dataset

The data are simulated so that the right answer is known: 60 donors, two
cell types, and 400 genes.

- 100 genes form four modules of 25. Within a module, the genes’ levels
  rise and fall together across donors.
- 300 genes have the same level in every donor. Their counts differ
  between donors only by counting noise.
- T cells are four times as common as B cells (about 80 and 20 cells per
  donor).
- Module 4 holds together in T cells only. In B cells its genes still
  vary between donors, but each on its own. This is the one real
  difference between the cell types.

``` r

set.seed(1)
n_donor <- 60L
donors <- sprintf("D%02d", seq_len(n_donor))
n_cells <- rbind(T = rpois(n_donor, 80), B = rpois(n_donor, 20))

n_module <- 4L; per_module <- 25L; n_flat <- 300L
n_gene <- n_module * per_module + n_flat
genes <- sprintf("g%03d", seq_len(n_gene))
true_module <- c(rep(seq_len(n_module), each = per_module), rep(NA, n_flat))
names(true_module) <- genes
level <- exp(rnorm(n_gene, log(0.3), 0.8))       # mean count per cell

# each gene's level in each donor, relative to its mean
donor_effect <- function(lost = integer()) {
  program <- matrix(rnorm(n_module * n_donor), n_module)
  x <- matrix(0, n_gene, n_donor)
  for (i in which(!is.na(true_module))) {
    load <- if (true_module[i] %in% lost) 0 else 0.8
    x[i, ] <- load * program[true_module[i], ] + sqrt(1 - load^2) * rnorm(n_donor)
  }
  exp(0.4 * x)
}
effect <- list(T = donor_effect(), B = donor_effect(lost = 4L))

cells <- do.call(rbind, lapply(c("T", "B"), function(ct) {
  data.frame(donor = rep(donors, n_cells[ct, ]), cell_type = ct)
}))
cells$age <- round(runif(n_donor, 20, 80))[match(cells$donor, donors)]
cell_depth <- exp(rnorm(nrow(cells), 0, 0.4))
rate <- vapply(seq_len(nrow(cells)), function(k) {
  level * effect[[cells$cell_type[k]]][, match(cells$donor[k], donors)] * cell_depth[k]
}, numeric(n_gene))
sc_counts <- matrix(rpois(length(rate), rate), n_gene,
                    dimnames = list(genes, sprintf("cell%04d", seq_len(nrow(cells)))))
rownames(cells) <- colnames(sc_counts)
dim(sc_counts)
#> [1]  400 6007
round(mean(sc_counts == 0), 2)
#> [1] 0.69
```

`sc_counts` is a `genes x cells` matrix of read counts, mostly zeros,
and `cells` has one row per cell with its donor, cell type and the
donor’s age. Section 2 shows how to start from a `SingleCellExperiment`,
a `Seurat` object or an AnnData file instead.

## 2. From cells to donors

The cells of one donor are not independent samples. Co-expression across
cells mixes differences between donors, between cell states and between
cells’ depths, and the number of cells says little about how much
information there is on any of them. `gensbm` works on the donors: it
sums the counts of each donor’s cells within each cell type
(pseudobulk), and asks which genes vary together across donors.

``` r

pb <- aggregate_pseudobulk(sc_counts, sample_id = "donor", cell_type = "cell_type",
                           col_data = cells, min_cells = 10L, normalize = "deviance")
#> Cell types differ in depth (median, relative to the deepest: T 1.00, B 0.24). A shallower cell type has weaker correlations with no change in biology, which tests comparing co-expression between cell types (differential_modularity()) report as a difference. Use match_depth = TRUE before such comparisons.
#> Warning: Genes whose variation between samples is no more than counting noise
#> explains (FDR 0.05) were dropped within each cell type: they carry no
#> recoverable co-expression there. Genes kept: T 106 of 400, B 89 of 400. More
#> than half were dropped in: T, B. Set max_noise_padj = NULL to keep every gene.
pb
#> <gensbm_pseudobulk: 400 genes x 120 pseudobulk profiles across 2 cell types (T, B) (median 44 cells/profile, normalize = 'deviance')>
```

- `min_cells` drops the donor and cell type pairs with too few cells.
- `normalize = "deviance"` scales every count by its own counting noise,
  around each cell type’s own gene means. Give it read counts, not
  normalized values, and every counted gene: the size factors are
  estimated from all of them.
- Columns of `cells` that are constant within a donor (here `age`) are
  carried over to `pb$col_data`.

The call printed two reports. The next two sections go through them.

### Starting from your own object

[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
needs two things: read counts with genes in rows and cells in columns,
and a donor and a cell type for every cell. The counts must be raw.
Normalized or log-transformed values, or counts “corrected” for batch,
do not have counting noise that can be modelled.

A **`SingleCellExperiment`** (or `SummarizedExperiment`) goes in
directly. The counts are read from the assay named `"counts"` and the
donor and cell type from columns of its `colData`:

``` r

pb <- aggregate_pseudobulk(sce, sample_id = "donor", cell_type = "cell_type",
                           normalize = "deviance")
# another assay name: assay = "X"
```

From a **`Seurat`** object, take the count layer and the cell metadata:

``` r

counts <- SeuratObject::LayerData(seu, assay = "RNA", layer = "counts")
# Seurat before version 5: Seurat::GetAssayData(seu, assay = "RNA", slot = "counts")
pb <- aggregate_pseudobulk(counts, sample_id = "donor", cell_type = "cell_type",
                           col_data = seu[[]], normalize = "deviance")
```

An **AnnData** file (`.h5ad`, from scanpy) can be read as a
`SingleCellExperiment`. Check where the raw counts are: `X` often holds
normalized values, with the counts in a layer or in `raw`.

``` r

sce <- zellkonverter::readH5AD("cells.h5ad")
SummarizedExperiment::assayNames(sce)          # e.g. "X", "counts"
pb <- aggregate_pseudobulk(sce, sample_id = "donor_id", cell_type = "cell_type",
                           assay = "counts", normalize = "deviance")
```

With **no object at all**, a (sparse) count matrix and one vector per
cell are enough:

``` r

pb <- aggregate_pseudobulk(counts, sample_id = donor_of_cell,
                           cell_type = type_of_cell, normalize = "deviance")
```

The cell types can be annotations that came with the data, or clusters.
The companion package [`scsbm`](https://github.com/diogro/scsbm) groups
cells from the same count matrix, and its clusters go in as the cell
type:

``` r

fit <- scsbm::cluster_cells(counts)            # genes x cells read counts
pb <- aggregate_pseudobulk(counts, sample_id = donor_of_cell,
                           cell_type = fit$cluster, normalize = "deviance")
```

Cells with a missing donor or cell type are left out.

`pb$by_cell_type` has one matrix per cell type, with donors in columns:

``` r

sapply(pb$by_cell_type, dim)
#>        T  B
#> [1,] 106 89
#> [2,]  60 60
```

## 3. Depth of each cell type

A cell type with fewer cells per donor has fewer reads per pseudobulk
sample, so more counting noise:

``` r

round(pb$depth, 2)
#>    T    B 
#> 1.00 0.24
```

`pb$depth` is the median depth of each cell type’s samples relative to
the deepest. B cells have about a quarter of the reads of T cells. This
does not matter for the modules of one cell type, where all reads should
be used. It matters a great deal when cell types are compared (section
6).

## 4. Genes that are only counting noise

Within each cell type,
[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
tests every gene for variation between donors beyond what counting noise
explains, and drops the genes that show none. Such a gene carries no
recoverable co-expression in that cell type, but a module model would
still place it somewhere.

`pb$reliability` has the test for every gene and cell type, including
the dropped ones:

``` r

rel <- pb$reliability
rel$simulated <- ifelse(is.na(true_module[rel$gene]), "noise only", "in a module")
table(rel$cell_type, rel$simulated, kept = rel$kept)
#> , , kept = FALSE
#> 
#>    
#>     in a module noise only
#>   B          16        295
#>   T           0        294
#> 
#> , , kept = TRUE
#> 
#>    
#>     in a module noise only
#>   B          84          5
#>   T         100          6
```

In T cells all 100 module genes are kept, with 6 of the 300 noise-only
genes. In B cells, with a quarter of the reads, 16 module genes can no
longer be told from counting noise. The report is a warning here because
more than half of the genes were dropped, which is by construction:
three quarters of the simulated genes have no biology. In real data most
genes of a rare cell type are often dropped too. That is information
about what the data can support, not an error.

So the two matrices hold different genes. A gene missing from a cell
type was not told from noise there. That is not evidence that it lost
its co-expression.

## 5. Modules in one cell type

Each matrix of `pb$by_cell_type` goes into
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
like any expression matrix. Donor covariates go in `col_data` and
`design`, and are removed before the fit:

``` r

donors_T <- pb$col_data[pb$col_data$cell_type == "T", ]
rownames(donors_T) <- donors_T$sample_id
set.seed(2)
fm_T <- fit_functional_modules(pb$by_cell_type$T, col_data = donors_T, design = ~ age,
                               chains = 4, sweeps = 200, keep_posterior = FALSE)
table(found = fm_T$genes$module, simulated = true_module[fm_T$genes$gene],
      useNA = "ifany")
#>      simulated
#> found  1  2  3  4 <NA>
#>     1 25  0  0  0    2
#>     2  0 25  0  0    2
#>     3  0  0 25  0    1
#>     4  0  0  0 25    1
```

The four modules are recovered. The few noise-only genes that passed the
filter (the `NA` column) were attached to them.
[`vignette("functional-modules")`](https://diogro.github.io/gensbm/articles/functional-modules.md)
covers what to do with the modules next: eigengenes, enrichment,
robustness between chains.

## 6. Comparing cell types

[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
finds one set of modules for both cell types and describes each module
in each of them, and
[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
tests whether the genes hold together more in one cell type than in the
other.

### Without matching depth

``` r

set.seed(3)
lfm_raw <- fit_layered_functional_modules(pb$by_cell_type, chains = 4, sweeps = 200,
                                          keep_posterior = FALSE)
#> Conditions have different genes (T 106, B 89). Only the 84 genes present in every condition are used; 27 present in some are dropped. 'B' limits the set most (it lacks 22). A gene absent from a condition was not measured or not told from noise there, which is not evidence that its co-expression is lost.
dm_raw <- differential_modularity(lfm_raw, n_perm = 999L, seed = 1L)
dm_raw
#> Differential modularity, B against T (999 permutations of the condition labels)
#>   modularity: T 0.497, B 0.358; difference -0.140 (z = -3.11, p = 0.002)
#>   modules: 2 of 5 differ at padj <= 0.05
#>  module size modularity_T modularity_B     delta       z pvalue   padj
#>       5   10       0.0402      0.00320 -0.037000 -3.8300  0.001 0.0025
#>       4   12       0.0431      0.00694 -0.036100 -3.6300  0.001 0.0025
#>       2   21       0.1550      0.11400 -0.040800 -1.5800  0.112 0.1870
#>       3   21       0.1450      0.11800 -0.026200 -1.0500  0.274 0.3420
#>       1   20       0.1140      0.11500  0.000533  0.0508  0.957 0.9570
```

The fit first reports that the cell types have different genes, and that
only those kept in both are used.

The test says that B cells are less modular than T cells (difference
-0.14, p = 0.002). Part of that is module 4, which was simulated. The
rest is depth: B cells have a quarter of the reads, so more counting
noise in every gene and weaker correlations in every module. Permuting
the cell-type labels cannot separate the two, because depth goes with
the label. In simulations with no difference at all between two
conditions, this test rejected in 85% of datasets when one condition had
a quarter of the depth of the other.

### With matched depth

`match_depth = TRUE` removes reads at random from the deeper cell types,
before normalizing, until all have the same distribution of depths:

``` r

pb_m <- aggregate_pseudobulk(sc_counts, sample_id = "donor", cell_type = "cell_type",
                             col_data = cells, min_cells = 10L, normalize = "deviance",
                             match_depth = TRUE, seed = 1L)
#> Counts thinned to the same depth in every condition, so that depth does not drive differences between them. Reads kept: T 24%, B 100%.
#> Warning: Genes whose variation between samples is no more than counting noise
#> explains (FDR 0.05) were dropped within each cell type: they carry no
#> recoverable co-expression there. Genes kept: T 90 of 400, B 89 of 400. More
#> than half were dropped in: T, B. Set max_noise_padj = NULL to keep every gene.
round(pb_m$depth, 2)
#>    T    B 
#> 0.97 1.00
sapply(pb_m$by_cell_type, nrow)
#>  T  B 
#> 90 89
```

T cells now keep about as many genes as B cells: reads were discarded,
and with them the ability to tell some genes from noise. That is the
cost of a comparison that depth does not drive.

``` r

set.seed(3)
lfm <- fit_layered_functional_modules(pb_m$by_cell_type, chains = 4, sweeps = 200,
                                      keep_posterior = FALSE)
#> Conditions have different genes (T 90, B 89). Only the 76 genes present in every condition are used; 27 present in some are dropped. 'B' limits the set most (it lacks 14). A gene absent from a condition was not measured or not told from noise there, which is not evidence that its co-expression is lost.
dm <- differential_modularity(lfm, n_perm = 999L, seed = 1L)
dm
#> Differential modularity, B against T (999 permutations of the condition labels)
#>   modularity: T 0.346, B 0.363; difference +0.017 (z = 0.38, p = 0.709)
#>   modules: 2 of 5 differ at padj <= 0.05
#>  module size modularity_T modularity_B    delta      z pvalue  padj
#>       5   10       0.0318      0.00391 -0.02790 -3.340  0.001 0.005
#>       4    5       0.0106      0.00307 -0.00753 -2.200  0.016 0.040
#>       1   18       0.0879      0.11800  0.03040  0.891  0.450 0.707
#>       3   18       0.1020      0.11500  0.01350  0.593  0.566 0.707
#>       2   20       0.1150      0.12300  0.00765  0.202  0.879 0.879
```

The overall difference is gone (+0.02, p = 0.71): it came mostly from
depth. One module of four is too small a part of the total to move the
overall test here, and the real difference shows in the module table,
where 2 modules differ at `padj <= 0.05`. All of them are made of genes
of the simulated module 4, the one that holds together in T cells only:

``` r

table(found = lfm$genes$module, simulated = true_module[lfm$genes$gene],
      useNA = "ifany")
#>       simulated
#> found   1  2  3  4
#>   1    18  0  0  0
#>   2     0 20  0  0
#>   3     0  0 18  0
#>   4     0  0  0  5
#>   5     0  0  0 10
#>   <NA>  0  0  0  5
```

The fit can split module 4 in two, or leave some of its genes out: the
modules are shared by both cell types, and in B cells these genes have
nothing in common.

``` r

contrib <- as.matrix(dm$modules[, grep("^modularity_", names(dm$modules))])
rownames(contrib) <- paste("module", dm$modules$module)
colnames(contrib) <- sub("^modularity_", "", colnames(contrib))
old <- par(mar = c(4, 4, 1, 1))
barplot(t(contrib), beside = TRUE, las = 1, col = c("grey30", "grey75"),
        ylim = c(0, 1.3 * max(contrib)), ylab = "contribution to modularity", legend.text = colnames(contrib),
        args.legend = list(x = "topright", bty = "n"))
```

![](single-cell_files/figure-html/plot-modularity-1.png)

``` r

par(old)
```

### Edges

[`build_layered_expression_graph()`](https://diogro.github.io/gensbm/reference/build_layered_expression_graph.md)
and
[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
compare single edges between cell types
([`vignette("differential-coexpression")`](https://diogro.github.io/gensbm/articles/differential-coexpression.md)).
With `genes = "union"` each cell type keeps every gene it detects, and
edges of genes detected in only one cell type are reported but not
tested.
[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
kept its level under unequal depth in the same simulations, but at
pseudobulk counts it has little power for single edges. A module-level
test finds changes that no single edge shows.

## 7. In practice

- **Aggregate by donor and cell type** with `normalize = "deviance"`,
  from read counts of every gene. Choose `min_cells` so that the
  profiles left have enough reads. The number of donors, not of cells,
  is the sample size.
- **Read both reports.** The depth of each cell type tells you which
  comparisons need matching. The noise filter tells you how many genes
  each cell type can support.
- **For the modules of one cell type, use all its reads**: the unmatched
  `by_cell_type` matrix.
- **To compare cell types, match depth first** (`match_depth = TRUE`),
  and fix the `seed`: the thinning is random. If the conclusion matters,
  repeat it with another seed.
- **A gene absent from a cell type is not a finding.** It could not be
  told from noise there.
- **Donor covariates** (age, sex, batch) go into `design`, from
  `pb$col_data`.
- **Many cell types.** Depth is matched to the shallowest one, so a rare
  cell type costs all the others their reads. Leave very rare cell types
  out of the comparison, or compare cell types in groups of similar
  depth.

The depth matching uses the size factors of the pseudobulk profiles,
which assume that most genes are expressed alike in the cell types
compared. For very different cell types,
[`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)
on the pseudobulk counts accepts other measures of depth, such as total
counts.
