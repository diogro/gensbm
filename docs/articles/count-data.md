# Count data: normalization and counting noise

RNA-seq data are counts, and counts carry a kind of noise that the usual
transforms do not remove. This article shows what that noise does to
co-expression modules, and the two steps `gensbm` takes against it:

- **`normalize = "deviance"`** scales every count by its own noise.
- **The noise filter** drops the genes whose variation between samples
  is no more than counting noise explains.

Both are part of
[`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md).
The article ends with the results on real data that support them as
defaults.

``` r

library(gensbm)
```

## 1. Two sources of variation

A count varies between samples for two reasons.

- **Biology.** The expression of the gene differs between samples. This
  is the signal that networks and modules describe.
- **Counting.** Reads are sampled from the library, so a gene expected
  to give 4 reads gives 2 in one sample and 7 in another. This is noise.

In the model behind this article, a count is Poisson around
`size factor x gene level x exp(biological effect)`. Its variance is
then `mu + bio_cv2 * mu^2`, where `mu` is the expected count. The first
term is counting noise and the second is biology.

Counting noise is not the same for every observation. It is larger,
relative to the signal, in low-count genes and in shallow samples. Two
consequences follow, and the rest of the article is about them:

1.  After a log transform, shallow samples are noisier than deep ones,
    in a way that depends on the expression level of the gene. Genes of
    similar level then share a pattern across samples that follows
    depth. A module model reads that shared pattern as a module.
2.  A low-count gene can be almost all counting noise. It has no
    recoverable co-expression, and leaving it in makes the modules of
    the other genes worse.

## 2. Simulated counts

The example has 300 genes in 200 samples. Counts are low (a median of 8
per gene and sample) and depth varies several-fold between samples, as
in pseudobulk profiles of single-cell data.

- 160 genes form four modules of 40. Each module follows its own driver.
- 140 genes have no biological variation at all, only counting noise.

``` r

set.seed(1)
M <- 200; per <- 40; n_mod <- 4; n_flat <- 140
depth <- exp(rnorm(M, 0, 0.8))
depth <- depth / exp(mean(log(depth)))
true_module <- c(rep(seq_len(n_mod), each = per), rep(NA, n_flat))
N <- length(true_module)
level <- exp(rnorm(N, log(8), 1.2))

drivers <- matrix(rnorm(n_mod * M), n_mod, M)
in_mod <- !is.na(true_module)
loading <- runif(sum(in_mod), 0.6, 0.85)
bio <- matrix(0, N, M)
bio[in_mod, ] <- 0.35 * (loading * drivers[true_module[in_mod], ] +
  sqrt(1 - loading^2) * matrix(rnorm(sum(in_mod) * M), sum(in_mod), M))

counts <- matrix(rpois(N * M, outer(level, depth) * exp(bio)), N, M,
                 dimnames = list(sprintf("gene%03d", 1:N), sprintf("s%03d", 1:M)))
```

A real dataset has thousands of other genes. They matter for the size
factors (next section), so the example adds 2000 of them.

``` r

other <- matrix(rpois(2000 * M, outer(exp(rnorm(2000, log(8), 1.2)), depth) *
                        exp(0.3 * matrix(rnorm(2000 * M), 2000, M))), 2000, M,
                dimnames = list(sprintf("other%04d", 1:2000), colnames(counts)))
all_counts <- rbind(counts, other)
```

A second matrix has the same gene levels and depths and no biology at
all. Any module found in it is false.

``` r

noise_counts <- matrix(rpois(N * M, outer(level, depth)), N, M,
                       dimnames = dimnames(counts))
```

## 3. Size factors

A size factor is the relative depth of a sample.
[`estimate_size_factors()`](https://diogro.github.io/gensbm/reference/estimate_size_factors.md)
uses the median of ratios (Anders and Huber 2010): each sample’s counts
are divided by the genes’ geometric means, and the size factor is the
median of those ratios.

``` r

sf <- estimate_size_factors(all_counts)
attr(sf, "method")
#> [1] "ratio"
cor(log(sf), log(depth))
#> [1] 0.9996794
```

Estimate size factors from every counted gene, before choosing the genes
to analyse. The genes of a module rise and fall together, and size
factors estimated from a few modules alone absorb part of that signal.
[`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
does this by itself when it gets the full count matrix. Here the genes
of interest are a subset, so the size factors are passed in.

Counts must be read counts at their real depth. Counts rescaled to a
common library size have lost the information about how noisy each
sample is.

## 4. A log transform finds modules in noise

Start with the matrix that has no biology. `log2(1 + CPM)` is the usual
transform:

``` r

log_cpm <- function(y) log2(1 + 1e6 * sweep(y, 2, colSums(all_counts), "/"))
set.seed(3)
fm_noise_log <- fit_functional_modules(log_cpm(noise_counts), chains = 4, sweeps = 200,
                                       keep_posterior = FALSE)
fm_noise_log
#> Functional modules (nested block-factor model): 300 genes, 199 residual df, 4 chains
#>   genes sharing a driver: 99.1%
#>   level 1: 20 modules holding 70% of genes; 4 robust across chains, holding 15%
#>   level 2: 6 programs holding 58% of genes; 0 robust across chains, holding 0%
#>   level 3: 1 groups holding 58% of genes; 0 robust across chains (too few for a stable share)
#>   chains: log posterior spread 18 between chains, 25 within; agreement with the reported modules 0.79
#>   -> report the robust modules; chain agreement does not prove modules are discrete
```

The fit reports 20 modules holding 70% of the genes, in data where no
two genes are related. The modules are not random: they follow depth.
The eigengene of the module most tied to depth has an R² of 0.51 with
the log size factor.

![](count-data_files/figure-html/noise-log-plot-1.png)

Now the same counts as deviance residuals:

``` r

prep_noise <- prepare_expression(noise_counts, normalize = "deviance", size_factors = sf,
                                 min_samples = 1L, max_noise_padj = NULL)
set.seed(3)
fm_noise_dev <- fit_functional_modules(prep_noise$expr, chains = 4, sweeps = 200,
                                       keep_posterior = FALSE)
fm_noise_dev
#> Functional modules (nested block-factor model): 300 genes, 199 residual df, 4 chains
#>   genes sharing a driver: 1.6%
#>   level 1: no modules
#>   level 2: no programs
#>   level 3: no groups
#>   chains: log posterior spread 2 between chains, 21 within; agreement with the reported modules 1.00
#>   -> no shared structure: genes do not co-vary beyond noise
```

No modules. (`max_noise_padj = NULL` turns off the noise filter of
section 6, which would otherwise remove nearly every gene of this matrix
before the fit.)

## 5. Deviance residuals

`normalize = "deviance"` fits each gene a mean proportional to the size
factors, and replaces each count by its deviance residual under a
negative binomial model with one dispersion for all genes. Each residual
is the distance of the count from its expected value, in units of that
observation’s own standard deviation. A count of 2 where 4 were expected
in a shallow sample and a count of 2000 where 4000 were expected in a
deep one are no longer on the same footing. At high counts the residuals
behave like a log transform.

The dispersion is one number for all genes, estimated by moments.
Per-gene dispersions did not improve module or edge recovery in the
calibration runs, and a single value has nothing to overfit.

On the counts with the four modules, the log transform splits the truth
into many depth-driven groups:

``` r

set.seed(3)
fm_log <- fit_functional_modules(log_cpm(counts), chains = 4, sweeps = 200,
                                 keep_posterior = FALSE)
n_modules(fm_log)
#> [1] 24
```

Deviance residuals recover the four modules, and also return extra
groups:

``` r

prep_all <- prepare_expression(counts, normalize = "deviance", size_factors = sf,
                               min_samples = 1L, max_noise_padj = NULL)
set.seed(3)
fm_dev <- fit_functional_modules(prep_all$expr, chains = 4, sweeps = 200,
                                 keep_posterior = FALSE)
table(found = fm_dev$genes$module, simulated = true_module, useNA = "ifany")
#>       simulated
#> found   1  2  3  4 <NA>
#>   1    40  0  0  1   30
#>   2     0 40  0  0   20
#>   3     0  0 40  0   14
#>   4     0  0  0 39   12
#>   5     0  0  0  0    6
#>   8     0  0  0  0    9
#>   9     0  0  0  0    6
#>   15    0  0  0  0    8
#>   <NA>  0  0  0  0   35
```

The four simulated modules are there, and no group follows depth (the
largest R² with the log size factor is 0.01). But 75% of the genes with
no biology (the `NA` column) were placed in a group as well. Some were
attached to the real modules, and the others form groups of their own.
Neither is right: these genes have nothing in common with anything. The
next section removes them before the fit.

## 6. Which genes are mostly counting noise

[`gene_reliability()`](https://diogro.github.io/gensbm/reference/gene_reliability.md)
estimates, for each gene, how much of its variation is biology.

``` r

rel <- gene_reliability(counts, size_factors = sf)
head(rel)
#>      gene       mean    bio_cv2 reliability          z        pvalue
#> 1 gene001  14.068544 0.08435453   0.5298639  20.945307  1.035309e-97
#> 2 gene002  64.919335 0.13670592   0.8808136 156.635620  0.000000e+00
#> 3 gene003  57.350601 0.23382834   0.9183948 236.681481  0.000000e+00
#> 4 gene004   5.985976 0.29772597   0.6503970  31.454360 1.829632e-217
#> 5 gene005   0.521335 0.03404207   0.0220502   0.313229  3.770533e-01
#> 6 gene006 169.786432 0.12512073   0.9442525 374.939688  0.000000e+00
#>            padj
#> 1  3.654032e-97
#> 2  0.000000e+00
#> 3  0.000000e+00
#> 4 8.712533e-217
#> 5  5.483428e-01
#> 6  0.000000e+00
```

- `bio_cv2` is the squared biological coefficient of variation,
  estimated by moments from the variance in excess of the Poisson part.
- `reliability` is the biological share of the gene’s variance on the
  scale of the deviance residuals, between 0 and 1. Correlations of a
  gene with the others are shrunk towards zero by the square root of its
  reliability.
- `pvalue` and `padj` test whether the gene has any biological variation
  (`bio_cv2 > 0`), with the score test for overdispersion of Dean and
  Lawless (1989).

Reliability rises with the count of a gene, at the same biological
variation:

![](count-data_files/figure-html/reliability-plot-1.png)

### The noise filter

With `normalize = "deviance"`,
[`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
keeps only the genes detected at a false discovery rate of 0.05
(`max_noise_padj`), and says what it dropped:

``` r

prep <- prepare_expression(counts, normalize = "deviance", size_factors = sf,
                           min_samples = 1L)
#> 141 of 300 genes dropped: their variation between samples is no more than counting noise explains (FDR 0.05), so they carry no recoverable co-expression. Dropped genes have a median of 6.5 counts per sample, kept genes 10. Set max_noise_padj = NULL to keep them.
prep
#> <gensbm_prepared: 159 / 300 genes kept (141 removed), 200 samples, normalize = 'deviance'>
#>   noise filter: 141 genes dropped as counting noise; median reliability of kept genes 0.56
table(kept = prep$reliability$kept, simulated_module = in_mod)
#>        simulated_module
#> kept    FALSE TRUE
#>   FALSE   135    6
#>   TRUE      5  154
```

The report is a message. It becomes a warning when more than half of the
genes are dropped. Both have class `gensbm_noise_filter`, so they can be
silenced on purpose with
`suppressMessages(..., classes = "gensbm_noise_filter")`.

`prep$reliability` lists every gene that passed the expression filter,
with a `kept` column. Use all of its genes as the background of an
enrichment test: a dropped gene was measured, it was just not measurable
well enough.

``` r

set.seed(3)
fm <- fit_functional_modules(prep$expr, chains = 4, sweeps = 200, keep_posterior = FALSE)
g <- match(fm$genes$gene, rownames(counts))
table(found = fm$genes$module, simulated = true_module[g], useNA = "ifany")
#>      simulated
#> found  1  2  3  4 <NA>
#>     1 38  0  0  1    1
#>     2  0 38  0  0    2
#>     3  0  0 40  0    1
#>     4  0  0  0 37    1
```

The fit on the kept genes returns the four modules and no other group.
The few genes with no biology that passed the test at FDR 0.05 are
attached to them. The fit is also faster, because the model no longer
has to describe the noise genes.

### Why a test and not a reliability threshold

The filter could have been “reliability above 0.25”. The test is used
because it adapts to the number of samples. A gene with reliability 0.1
is useless in 50 samples and recoverable in 1000, and the test tells the
two cases apart. In the calibration runs
(`tools/calibration/calib-count-reliability.R`), detection at FDR 0.05
was at or near the best choice in every setting, while each fixed
threshold was too strict in one setting or too lax in another.

`min_reliability` is available for a fixed threshold, alone or on top of
the test.

### What the test cannot tell you

- **The gene set depends on the number of samples.** More samples detect
  more low-count genes. A gene absent from a network was not measurable
  in that dataset. Its absence says nothing about its co-expression.
- **The test takes the size factors as exact.** An error of 1% in the
  size factors is itself variation beyond Poisson, visible in genes with
  thousands of counts. A high-count gene can pass with no biological
  variation. The test is for dropping genes that are mostly counting
  noise, not for showing that a gene varies.
- **The test ignores the design.** A gene whose only variation is a
  batch effect passes, and has little left after the design is projected
  out.

All three err towards keeping a gene.

## 7. Real data

### Single-cell pseudobulk

The checks use the OneK1K dataset (Yazar et al. 2022): blood cells of
about 980 donors, with counts summed by donor within each cell type. Six
cell types were analysed, from 254 to 981 donors and from 42 thousand to
957 thousand reads per profile. Each analysis used 1500 genes spread
evenly over expression level.

There is no known truth in real data, so each transform was also run on
a **matched null**: independent counts with the real depths, gene levels
and dispersion. A module found in the matched null is false.

| Cell type          | Donors | log2(1 + CPM) | DESeq2 vst | Deviance |
|:-------------------|-------:|:--------------|:-----------|:---------|
| CD4 central memory |    981 | 88 (0.20)     | 96 (0.26)  | 0        |
| NK                 |    979 | 61 (0.71)     | 99 (0.34)  | 0        |
| Naive B            |    940 | 32 (0.93)     | 98 (0.41)  | 0        |
| CD14 monocyte      |    660 | 50 (0.77)     | 121 (0.33) | 0        |
| Gamma-delta T      |    632 | 80 (0.62)     | 113 (0.28) | 0        |
| NK CD56-bright     |    254 | 119 (0.25)    | 0          | 0        |

Modules found in the matched null. In parentheses, the largest R² of a
module eigengene with log depth. {.table}

Both log-type transforms find as many modules in the matched null as in
the real data, and those modules follow depth. Deviance residuals find
none, in any cell type.

On the real counts, the strongest tie of a module to depth falls from
0.28 to 0.79 under `log2(1 + CPM)` to 0.12 to 0.21 under deviance
residuals.

**Agreement between halves of the donors is not a safe measure here.**
The modules of two random halves of the donors agree better under the
log transforms (NMI 0.33 to 0.47) than under deviance residuals (0.25 to
0.38). But two halves of the matched null agree just as well under the
log transforms (0.32 to 0.45): the false modules group genes by
expression level, which is a property of the gene, so they reproduce in
any set of donors. Regressing log depth out of the data does not remove
them in the four larger cell types. Under deviance residuals no half of
the matched null gives any module, so all of its agreement comes from
the data.

### The noise filter on the same data

| Cell type | Donors | Genes kept of 1500 | Dropped genes placed in a module when left in | Their agreement between halves | Kept genes, no filter | Kept genes, filter |
|:---|---:|:---|:---|:---|:---|:---|
| CD4 central memory | 981 | 1330 (89%) | 98% | 0.03 | 0.16 | 0.16 |
| NK | 979 | 1267 (84%) | 91% | 0.03 | 0.12 | 0.12 |
| Naive B | 940 | 1197 (80%) | 96% | 0.00 | 0.09 | 0.15 |
| CD14 monocyte | 660 | 1012 (67%) | 59% | 0.02 | 0.07 | 0.11 |
| Gamma-delta T | 632 | 801 (53%) | 43% | 0.06 | 0.10 | 0.05 |
| NK CD56-bright | 254 | 323 (22%) | 0% | \- | 0.13 | 0.11 |

The noise filter on OneK1K pseudobulk. Agreement is the adjusted Rand
index between the modules of two random halves of the donors. {.table
style="width:100%;"}

- **The share of genes kept follows the depth and size of the data**,
  from 89% in the largest and deepest cell type to 22% in the smallest.
- **Left in, the dropped genes are placed in modules, and the placement
  does not reproduce.** In the three largest cell types more than 90% of
  them were given a module, with an agreement between halves of 0.03 or
  less. When their counts were replaced by pure counting noise, they
  were placed nearly as often in the two largest cell types (89% and
  87%), with an agreement of 0.00. So a module model given these genes
  assigns them, and the assignment is not information.
- **The matched null stays empty** after filtering, in all six cell
  types.
- **The kept genes are not consistently better placed without them.**
  Among the five larger cell types, agreement between halves on the kept
  genes rose in two, was unchanged in two, and fell in one. This is
  weaker than in simulations, where removing the noise genes clearly
  improved the modules of the others.
- **In the smallest cell type the filter changes what can be seen.**
  Without it, the halves of CD56-bright NK placed 6% of the kept genes
  in a module. With it, they placed 48%, in 23 and 13 modules.

These are single fits per cell type, and agreement between halves of a
few hundred donors is low everywhere (0.05 to 0.16), so differences of a
few hundredths are within the variation between runs.

A note on the measure. The normalized mutual information (NMI) used
earlier in this section is not corrected for chance. It is inflated when
there are many small groups, and it reached 0.24 to 0.47 among the
dropped genes here. The adjusted Rand index of the same partitions is
0.00 to 0.06. The NMI comparisons between transforms above are each made
against the matched null at the same number of genes and modules, so
they stand, but their absolute values overstate the agreement.

### Bulk RNA-seq

Three bulk datasets were analysed the same way: two SRA studies of 464
and 1241 samples and GTEx liver (212 samples), with 2 to 28 million
reads per sample. Deviance residuals, `log2(1 + CPM)` and the DESeq2
transform gave equivalent modules (90 to 120 modules of 1500 genes,
largest R² with depth 0.06 to 0.14, agreement between halves 0.56 to
0.68). At these depths counting noise is small for every gene that
passes a usual expression filter, and the noise filter dropped no gene
in any of the three.

So in deep bulk data the choice of transform matters little. Deviance
residuals are the default recommendation because they are also right
when the data are shallow, and nothing has to be decided case by case.

## 8. In practice

- Give
  [`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
  the full matrix of read counts and use `normalize = "deviance"`. Size
  factors, dispersion and the noise filter follow.
- Read the report of the noise filter. If most genes are dropped, the
  data are too shallow or too few for co-expression of most genes, and
  the modules of the kept genes are what the data support.
- For single-cell data, sum counts by donor and cell type with
  `aggregate_pseudobulk(normalize = "deviance")`. The noise filter runs
  within each cell type, so each cell type keeps the genes it can
  detect.
- `log1p_cpm`, `log2p1` and `vst` stay available. In deep bulk data they
  give the same modules.

### Comparing conditions

Each condition detects its own genes. With pseudobulk data,
[`aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.md)
filters within each cell type, and with separate matrices you can run
[`prepare_expression()`](https://diogro.github.io/gensbm/reference/prepare_expression.md)
on each. The layered functions then report how many genes are not in
every condition. A gene absent from a condition could not be told from
counting noise there, which is not evidence that it lost its
co-expression. `gene_reliability(group = )` shows what each condition
detects before you fit anything.

Depth matters more than the filter here. A shallower condition has more
counting noise, so its correlations are weaker and its modularity is
lower with no change in biology. In simulated counts with the same
co-expression in two conditions,
[`differential_modularity()`](https://diogro.github.io/gensbm/reference/differential_modularity.md)
rejected at 0.05 in 3% of datasets at equal depth, and in 85% when one
condition had a quarter of the depth (37% at half the depth, 7% at 0.8).
[`differential_edges()`](https://diogro.github.io/gensbm/reference/differential_edges.md)
kept its level throughout.

[`match_depth()`](https://diogro.github.io/gensbm/reference/match_depth.md)
removes reads at random from the deeper conditions until all have the
same distribution of depths, and the rejection rate was then 1%. Use it
on the counts before normalizing each condition, or
`aggregate_pseudobulk(match_depth = TRUE)` for cell types, whenever
co-expression will be compared between conditions. It discards reads, so
fewer genes pass the noise filter afterwards (in the simulation, 47
genes shared by the two conditions against 64). For a network or modules
of one condition, keep all the reads.

[`vignette("single-cell")`](https://diogro.github.io/gensbm/articles/single-cell.md)
goes through these steps on a single-cell dataset.

## References

Anders S, Huber W (2010). Differential expression analysis for sequence
count data. *Genome Biology* 11:R106.

Dean C, Lawless JF (1989). Tests for detecting overdispersion in Poisson
regression models. *Journal of the American Statistical Association*
84:467-472.

Yazar S, et al. (2022). Single-cell eQTL mapping identifies cell
type-specific genetic control of autoimmune disease. *Science*
376:eabf3041.
