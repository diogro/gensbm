# Functional modules from correlations

A gene network can answer two different questions:

- **Regulatory:** which genes are directly linked, once every other gene
  is accounted for? This is a question about partial correlations, and
  [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
  answers it.
- **Functional:** which genes co-vary, whatever the cause: a shared
  regulator, a pathway responding as a unit, or changes in cell-type
  composition? This is a question about correlations, and
  [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
  answers it.

Co-expression modules in the usual sense, the kind WGCNA looks for, are
functional modules. This article explains why partial correlations
largely miss them, how
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
finds them without a network or a threshold, and how to read its
results.

## 1. Why partial correlations miss co-expression modules

A typical co-expression module exists because many genes respond to one
shared driver. Partial correlation asks whether two genes are linked
once all the *other* genes are accounted for. Inside a module, the other
genes already carry the driver’s signal, so conditioning on them removes
exactly what holds the module together.

Here is one module of 15 genes, each a noisy copy of one driver:

``` r

library(gensbm)
set.seed(1)
M <- 300
driver <- rnorm(M)
module <- t(replicate(15, 0.85 * driver + sqrt(1 - 0.85^2) * rnorm(M)))

r <- cor(t(module))
pc <- -cov2cor(solve(cov(t(module))))
c(correlation = mean(r[upper.tri(r)]),
  partial_correlation = mean(pc[upper.tri(pc)]))
#>         correlation partial_correlation 
#>          0.69754684          0.06931245
```

The genes correlate strongly, but their pairwise partial correlations
are close to zero. For a module of `p` genes with correlation `rho`, the
partial correlation is `rho / (1 + (p - 2) rho)`, and it shrinks as the
module grows. A network built on partial correlations has almost no
edges inside this module.

## 2. The model: a tree of hidden drivers

[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
models the correlations directly. It builds no network, so there is no
edge threshold, density or soft power to choose.

- Every gene in a **module** is a noisy copy of the module’s hidden
  driver. Each gene has its own **loading**, between -1 and 1, which
  says how closely it follows the driver.
- Module drivers can themselves be correlated. Each module driver is a
  noisy copy of a **program** driver, with its own loading. Programs can
  sit under higher-level groups in the same way.
- Two genes correlate by the product of the loadings along the path
  between them in the tree. Two genes in one module correlate by
  `loading_i * loading_j`.

Loadings are averaged over rather than fitted, and the number of modules
and programs is sampled from the posterior, so nothing is chosen by a
penalty or a cut-off. A negative loading lets anti-correlated genes
share a module, and anti-correlated modules share a program.

A gene that shares no driver with any other gene is left **unassigned**.
On pure noise every gene is unassigned. That answer, “these genes do not
co-vary”, is different from “one big module”, which would mean one
general driver.

The sampler runs several independent chains. Chains of this model rarely
move between posterior modes, so the function compares the chains with
each other and reports which modules all of them find.

## 3. A simulated example with known truth

We simulate 3 programs, each of 3 modules of 20 genes. In each program,
one module follows the program driver with a negative loading, so it is
anti-correlated with its two sibling modules.

``` r

set.seed(2)
M <- 150
n_prog <- 3; per_prog <- 3; n_genes <- 20
programs <- matrix(rnorm(n_prog * M), n_prog, M)
a <- runif(n_prog * per_prog, 0.6, 0.85) * rep(c(1, 1, -1), n_prog)
drivers <- a * programs[rep(seq_len(n_prog), each = per_prog), ] +
  sqrt(1 - a^2) * matrix(rnorm(n_prog * per_prog * M), n_prog * per_prog, M)
true_module <- rep(seq_len(n_prog * per_prog), each = n_genes)
true_program <- rep(seq_len(n_prog), each = per_prog * n_genes)
loading <- runif(length(true_module), 0.55, 0.85)
expr <- loading * drivers[true_module, ] +
  sqrt(1 - loading^2) * matrix(rnorm(length(true_module) * M), length(true_module), M)
dimnames(expr) <- list(sprintf("gene%03d", seq_along(true_module)), sprintf("s%03d", 1:M))
```

The defaults are 8 chains of 1000 sweeps. Here 4 chains of 300 sweeps
are enough and keep the article fast to build. `cores` runs the chains
in parallel.

``` r

set.seed(3)
fm <- fit_functional_modules(expr, chains = 4, sweeps = 300)
fm
#> Functional modules (nested block-factor model): 180 genes, 149 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 9 modules holding 100% of genes; 9 robust across chains, holding 100%
#>   level 2: 3 programs holding 100% of genes; 3 robust across chains (too few for a stable share)
#>   level 3: no groups
#>   -> report the robust modules; chain agreement does not prove modules are discrete
```

The printout gives one line per level:

- **Level 1, modules:** how many modules of at least `min_module_size`
  genes (default 5) were found, and how many are **robust**: on average
  over the other chains, the best-matching group of each chain’s
  consensus partition overlaps the module by a Jaccard index of at least
  0.8.
- **Level 2, programs:** groups of at least two reported modules, scored
  the same way.
- **Level 3:** the next level up. With fewer than five groups a level’s
  share of robust genes is not reported, because one group changing
  would move it by tens of points.

Compare the found modules and programs with the simulated ones:

``` r

table(found = fm$genes$module, simulated = true_module)
#>      simulated
#> found  1  2  3  4  5  6  7  8  9
#>     1 20  0  0  0  0  0  0  0  0
#>     2  0 20  0  0  0  0  0  0  0
#>     3  0  0 20  0  0  0  0  0  0
#>     4  0  0  0 20  0  0  0  0  0
#>     5  0  0  0  0 20  0  0  0  0
#>     6  0  0  0  0  0 20  0  0  0
#>     7  0  0  0  0  0  0 20  0  0
#>     8  0  0  0  0  0  0  0 20  0
#>     9  0  0  0  0  0  0  0  0 20
table(found = fm$genes$level2, simulated = true_program)
#>      simulated
#> found  1  2  3
#>     1 60  0  0
#>     2  0 60  0
#>     3  0  0 60
```

The found modules match the simulated ones for 100% of genes, and every
found program holds the modules of one simulated program, including the
module that follows its program with a negative loading.

### The regulatory network on the same data

[`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)
on the same genes:

``` r

set.seed(3)
net <- fit_expression_network(expr, method = "pcor_shrink", nested = FALSE)
c(blocks = length(unique(net$blocks)),
  overlap_with_simulated = rgraphtool::partition_overlap(net$blocks, true_module))
#>                 blocks overlap_with_simulated 
#>              1.0000000              0.1111111
```

It finds 1 block, overlapping the simulated modules for 11% of genes.
Conditioning on the other genes removes the drivers that define the
modules. These data contain no direct regulation, only shared drivers,
so the network has no direct links to find.

## 4. Reading the results

`fm$genes` has one row per gene:

``` r

head(fm$genes)
#>      gene module module_robust level2 level3   loading       kme
#> 1 gene001      1          TRUE      1     NA 0.6193333 0.6490411
#> 2 gene002      1          TRUE      1     NA 0.6236667 0.6606624
#> 3 gene003      1          TRUE      1     NA 0.4436667 0.4771071
#> 4 gene004      1          TRUE      1     NA 0.8493333 0.8598432
#> 5 gene005      1          TRUE      1     NA 0.8260000 0.8435616
#> 6 gene006      1          TRUE      1     NA 0.7383333 0.7634422
```

- `module` is the gene’s module, or `NA` when the gene shares no driver
  or its module is smaller than `min_module_size`.
- `module_robust` says whether that module is robust.
- `level2`, `level3`, … give the gene’s group at each higher level, or
  `NA` when its module stands alone there.
- `loading` is the gene’s loading on the hidden driver of its module, as
  the model estimates it: the average over the sampled states, counting
  a state in which the gene is outside the module as zero. Its sign
  tells you on which side of the driver the gene lies, relative to the
  other genes of the module.
- `kme` is the gene’s correlation with the module eigengene, the
  quantity WGCNA calls module membership. The two usually agree;
  `loading` is the model’s own number, and `kme` needs no model.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
loadings by module:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(fm, type = "loadings")
}
```

![](functional-modules_files/figure-html/loadings-plot-1.png)

`fm$levels` has one table per level, one row per group:

``` r

fm$levels$level2
#>   group size children robustness robust
#> 1     1   60        3          1   TRUE
#> 2     2   60        3          1   TRUE
#> 3     3   60        3          1   TRUE
```

`children` is the number of groups of the level below. `fm$summary`
holds the per-level counts behind the printout.
`as_data_frame(fm, "genes")` and `as_data_frame(fm, "modules")` return
the same tables, as for a network fit. `fm$modules` is a named label
vector for every gene, singletons included, that other functions accept
as `blocks`. `fm$eigengenes` holds
[`module_eigengenes()`](https://diogro.github.io/gensbm/reference/module_eigengenes.md)
for the reported modules.

### Using the modules in other analyses

Several functions take the fit in place of a network, with its reported
modules as the blocks (`level = 1` for programs):

- [`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md),
  shown below on real data.
- [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md),
  [`differential_expression()`](https://diogro.github.io/gensbm/reference/differential_expression.md)
  and
  [`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md),
  for differential expression of whole modules. See the [network
  differential
  expression](https://diogro.github.io/gensbm/articles/network-differential-expression.md)
  article.
- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md),
  for changes in correlation within and between modules. See the
  [CILP](https://diogro.github.io/gensbm/articles/cilp-shifted-coexpression.md)
  article.

For other functions with a `blocks` argument, such as
[`module_rewiring()`](https://diogro.github.io/gensbm/reference/module_rewiring.md),
pass `fm$modules`.

### What robustness does and does not tell you

A robust module is one that independent chains agree on. That is
evidence against an arbitrary partition, but not proof that the module
is discrete: if expression varies along a continuous gradient, every
chain may cut the gradient at the same places. A continuum and discrete
modules can only be told apart with other evidence, such as the biology
of the genes.

## 5. What no structure looks like

On pure noise every gene stays unassigned:

``` r

set.seed(4)
noise <- matrix(rnorm(200 * 15), 200, 15, dimnames = list(sprintf("g%03d", 1:200), NULL))
fm_noise <- fit_functional_modules(noise, chains = 4, sweeps = 100)
fm_noise
#> Functional modules (nested block-factor model): 200 genes, 14 residual df, 4 chains
#>   genes sharing a driver: 22.2% (matched noise: 17.0%)
#>   level 1: no modules
#>   level 2: no programs
#>   level 3: no groups
#>   -> no shared structure: genes do not co-vary beyond noise
```

This matrix has 200 genes on 14 residual degrees of freedom. With that
many genes per residual df, some noise genes correlate strongly by
chance and form pairs. So when genes outnumber residual df by more than
10 to 1, the function also runs short chains on matched noise (same
genes, same df) and prints the share of genes that noise groups. Treat
any modules from data that group about as many genes as matched noise as
uninterpretable. `null_check = TRUE` or `FALSE` forces the check on or
off.

## 6. Signs: anti-correlated genes

With the default free-sign loadings, genes that move in opposite
directions can share one module. With `positive = TRUE`, every gene
loads positively on its module’s driver: anti-correlated genes then fall
in separate modules, and the two modules are joined by a program with
loadings of opposite sign.

``` r

set.seed(5)
f <- rnorm(100)
pair <- rbind(t(replicate(20, 0.8 * f + 0.6 * rnorm(100))),
              t(replicate(20, -0.8 * f + 0.6 * rnorm(100))))
rownames(pair) <- sprintf("g%02d", 1:40)
side <- rep(c("up", "down"), each = 20)

free <- fit_functional_modules(pair, chains = 3, sweeps = 100)
pos <- fit_functional_modules(pair, positive = TRUE, chains = 3, sweeps = 100)
table(free = free$genes$module, side)
#>     side
#> free down up
#>    1   20 20
table(positive = pos$genes$module, side)
#>         side
#> positive down up
#>        1    0 20
#>        2   20  0
table(program = pos$genes$level2, side)
#>        side
#> program down up
#>       1   20 20
```

Neither choice is right in general. On three 1000-gene cohorts, positive
loadings gave about the same share of robust modules in two and a lower
share in the third, so free signs are the default.

## 7. A real dataset: TCGA breast cancer

`tcga_brca_example` holds 150 genes measured in 100 tumour and 100
normal breast samples, with six hallmark gene sets. We project out the
tumour versus normal difference, so the modules describe co-variation
within sample types rather than the difference between them.

``` r

data(tcga_brca_example)
brca <- tcga_brca_example
set.seed(6)
fm_brca <- fit_functional_modules(brca$expr, col_data = brca$col_data,
                                  design = ~ sample_type, chains = 4, sweeps = 300)
fm_brca
#> Functional modules (nested block-factor model): 150 genes, 198 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 12 modules holding 89% of genes; 11 robust across chains, holding 85%
#>   level 2: 5 programs holding 89% of genes; 2 robust across chains, holding 27%
#>   level 3: 2 groups holding 89% of genes; 0 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete
```

[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
takes the fit directly. It tests only genes in a reported module,
against every fitted gene as the background, and keeps the module ids:

``` r

en <- enrich_modules(fm_brca, gene_sets = brca$gene_sets)
sig <- en$table[en$table$padj <= 0.05, ]
sig[, c("module", "term", "overlap", "module_size", "padj")]
#>    module                     term overlap module_size         padj
#> 1      M1 Cell_Cycle_Proliferation      25          25 3.680108e-27
#> 2      M5    Adipose_Normal_Stroma      18          22 5.913765e-16
#> 3      M2     Luminal_ER_Signaling      16          20 3.664241e-13
#> 4      M9           ECM_Remodeling       9           9 2.915863e-08
#> 5     M11        Immune_Interferon       9           9 2.915863e-08
#> 6     M12        Immune_Interferon       7           7 3.162901e-06
#> 7     M13      Basal_Myoepithelial       9          13 1.110084e-05
#> 8      M8           ECM_Remodeling       6           6 2.439952e-05
#> 9     M15      Basal_Myoepithelial       5           6 1.149489e-03
#> 10     M7           ECM_Remodeling       4           5 7.140188e-03
#> 11    M10        Immune_Interferon       4           5 7.140188e-03
```

11 of the 12 modules are enriched in a hallmark set.

### Gene Ontology terms

The hallmark sets came with the data.
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
has no terms of its own and is not tied to a species: it tests whatever
sets it is given.
[`go_gene_sets()`](https://diogro.github.io/gensbm/reference/go_gene_sets.md)
builds Gene Ontology sets from a Bioconductor annotation package, here
`org.Hs.eg.db` for human. For another species, pass its package, such as
`"org.Mm.eg.db"` or `"org.Dm.eg.db"`.

``` r

go <- go_gene_sets(fm_brca, "org.Hs.eg.db", ontology = "BP")
#> go_gene_sets: using keytype "SYMBOL" (99% of genes match)
length(go)
#> [1] 3697

en_go <- enrich_modules(fm_brca, go, min_set_size = 5L, max_set_size = 50L)
sig_go <- en_go$table[en_go$table$padj <= 0.05, ]
top_go <- sig_go[!duplicated(sig_go$module), c("module", "term", "overlap", "module_size", "padj")]
rownames(top_go) <- NULL
top_go
#>    module                                         term overlap module_size
#> 1      M1        GO:1903047 mitotic cell cycle process      24          25
#> 2     M12     GO:0034340 response to type I interferon       6           7
#> 3      M5           GO:0006629 lipid metabolic process      14          22
#> 4     M11             GO:0046649 lymphocyte activation       8           9
#> 5      M7      GO:0030199 collagen fibril organization       4           5
#> 6     M13             GO:0008544 epidermis development       6          13
#> 7     M15         GO:0048863 stem cell differentiation       4           6
#> 8      M8 GO:0030198 extracellular matrix organization       5           6
#> 9      M9        GO:0043542 endothelial cell migration       4           9
#> 10     M2           GO:0010586 miRNA metabolic process       5          20
#>            padj
#> 1  1.846588e-19
#> 2  2.338952e-07
#> 3  6.048083e-07
#> 4  6.959011e-05
#> 5  9.365704e-04
#> 6  9.541922e-04
#> 7  2.350089e-03
#> 8  3.446632e-03
#> 9  6.256575e-03
#> 10 8.789383e-03
```

The function reports which kind of gene identifier it found. Only the
fitted genes enter the sets, so a set’s size is its number of fitted
genes, and we keep sets of 5 to 50 of them: with 150 genes, a term
holding most of them says little. 10 of the 12 modules are enriched in
at least one term; the table shows the most significant term of each.

### Programs

The programs group modules whose drivers co-vary. Here are the hallmark
sets of the modules in each program (each module named by its most
enriched set):

``` r

best <- tapply(as.character(sig$term), sub("^M", "", sig$module), function(v) v[1])
best[setdiff(as.character(fm_brca$levels$level1$group), names(best))] <- "unannotated"
hallmark <- best[as.character(fm_brca$genes$module)]
table(hallmark, program = fm_brca$genes$level2, useNA = "ifany")
#>                           program
#> hallmark                    1  2  3  4  5 <NA>
#>   Adipose_Normal_Stroma    22  0  0  0  0    0
#>   Basal_Myoepithelial       0  0  0  0 19    0
#>   Cell_Cycle_Proliferation 25  0  0  0  0    0
#>   ECM_Remodeling            0  0 20  0  0    0
#>   Immune_Interferon         0  0  0 21  0    0
#>   Luminal_ER_Signaling      0 20  0  0  0    0
#>   unannotated               0  7  0  0  0    0
#>   <NA>                      0  0  0  0  0   16
```

Modules of one program can be anti-correlated: the program holds them
because their drivers co-vary, in either direction. The correlation of
the module eigengenes gives the sign for each pair of modules in a
program:

``` r

me <- fm_brca$eigengenes$eigengenes
prog_of <- tapply(fm_brca$genes$level2, fm_brca$genes$module, function(v) v[1])
pairs <- do.call(rbind, lapply(split(names(prog_of), prog_of), function(ms) {
  if (length(ms) < 2L) return(NULL)
  ab <- utils::combn(ms, 2L)
  data.frame(program = prog_of[ab[1, ]],
             module_a = paste0("M", ab[1, ], " ", best[ab[1, ]]),
             module_b = paste0("M", ab[2, ], " ", best[ab[2, ]]),
             eigengene_cor = round(diag(cor(me[, paste0("ME", ab[1, ]), drop = FALSE],
                                            me[, paste0("ME", ab[2, ]), drop = FALSE])), 2),
             row.names = NULL)
}))
rownames(pairs) <- NULL
pairs
#>   program                    module_a                 module_b eigengene_cor
#> 1       1 M1 Cell_Cycle_Proliferation M5 Adipose_Normal_Stroma         -0.39
#> 2       2     M2 Luminal_ER_Signaling          M16 unannotated          0.51
#> 3       3           M7 ECM_Remodeling        M8 ECM_Remodeling          0.68
#> 4       3           M7 ECM_Remodeling        M9 ECM_Remodeling          0.87
#> 5       3           M8 ECM_Remodeling        M9 ECM_Remodeling          0.73
#> 6       4       M10 Immune_Interferon    M11 Immune_Interferon          0.81
#> 7       4       M10 Immune_Interferon    M12 Immune_Interferon          0.51
#> 8       4       M11 Immune_Interferon    M12 Immune_Interferon          0.44
#> 9       5     M13 Basal_Myoepithelial  M15 Basal_Myoepithelial          0.79
```

In program 1, M1 Cell_Cycle_Proliferation and M5 Adipose_Normal_Stroma
are anti-correlated (eigengene correlation -0.39): one program, opposite
responses.

`level = 1` tests the programs instead:

``` r

en_prog <- enrich_modules(fm_brca, gene_sets = brca$gene_sets, level = 1)
en_prog$table[en_prog$table$padj <= 0.05, c("module", "term", "overlap", "module_size", "padj")]
#>   module                     term overlap module_size         padj
#> 1     M4        Immune_Interferon      20          21 1.734862e-22
#> 2     M3           ECM_Remodeling      19          20 1.074375e-20
#> 3     M1 Cell_Cycle_Proliferation      25          47 7.581993e-15
#> 4     M5      Basal_Myoepithelial      14          19 1.524942e-10
#> 5     M2     Luminal_ER_Signaling      16          27 1.998473e-10
#> 6     M1    Adipose_Normal_Stroma      18          47 3.404613e-08
```

`plot(type = "correlation")` draws the correlations of the residuals
with genes ordered by program and then module, which shows the structure
the model found. Blue is positive and red negative correlation. White
lines separate modules and black lines programs. Modules are dense
blocks, and modules of one program are joined by weaker blocks, positive
or negative.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(fm_brca, type = "correlation")
}
```

![](functional-modules_files/figure-html/brca-heatmap-1.png)

Genes whose module stands alone at the program level come last.

## 8. Across conditions

With several conditions, fitting each one separately gives modules that
do not line up, and fitting all samples together mixes the differences
between conditions into the modules.
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
fits one model with the conditions as layers. Each condition is
residualized and scaled by itself. The conditions share the modules and
programs, and every gene has one loading per condition. A gene that
follows a module in one condition only stays in that module, with a
loading near zero in the other.

``` r

set.seed(6)
lfm <- fit_layered_functional_modules(
  brca$expr, condition = "sample_type", col_data = brca$col_data,
  chains = 4, sweeps = 300, independent = FALSE
)
lfm
#> Functional modules across 2 conditions (normal: 99 df, tumor: 99 df)
#> Functional modules (nested block-factor model): 150 genes, 198 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 8 modules holding 93% of genes; 7 robust across chains, holding 79%
#>   level 2: 3 programs holding 93% of genes; 3 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 93% of genes; 1 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: normal 0.166, tumor 0.381
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q):
#>  module size robustness coherence_normal modularity_normal coherence_tumor
#>       1   25       1.00             0.79             0.054            0.78
#>       2   24       0.87             0.56             0.018            0.45
#>       4   24       0.97             0.86             0.040            0.71
#>       3   21       0.79             0.68             0.022            0.37
#>       5   20       0.85             0.43             0.018            0.66
#>       7    9       0.96             0.64             0.005            0.83
#>       8    8       0.92             0.56             0.004            0.66
#>      10    8       0.83             0.57             0.003            0.28
#>  modularity_tumor
#>             0.107
#>             0.045
#>             0.094
#>             0.026
#>             0.074
#>             0.020
#>             0.011
#>             0.003
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
coherence of each module in each condition, and `type = "loadings"` each
gene’s loading in one condition against the other:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm)
}
```

![](functional-modules_files/figure-html/layered-coherence-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm, type = "loadings")
}
```

![](functional-modules_files/figure-html/layered-loadings-1.png)

`type = "correlation"` draws the residual correlations of each condition
with the same gene order:

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot(lfm, type = "correlation")
}
```

![](functional-modules_files/figure-html/layered-heatmap-1.png)

The modules are then a common reference for the conditions, and the
differences are read on them:

- `lfm$condition_modules` has, for each module and condition, its
  coherence and its contribution to the modularity of that condition.
  `lfm$condition_summary` has the modularity of each condition.
- `lfm$genes` has a `loading_<condition>` column per condition: the
  gene’s loading on the module’s driver in that condition.
  `kme_<condition>` is its correlation with the module eigengene there.
- [`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
  tests whether correlation within and between modules differs between
  conditions.
- [`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
  tests whether differential expression follows the modules.

The [differential
co-expression](https://diogro.github.io/gensbm/articles/differential-coexpression.md)
article works through this on the same data.

## 9. Limits and cost

- **Time.** A sweep costs about genes x modules x residual df. On 1000
  genes with several hundred residual df, 8 chains of 1000 sweeps take
  5-7 minutes with the chains in parallel. Data with little shared
  structure are slower, because nearly every gene is its own group: 1000
  noise genes took about an hour. Large unfiltered gene sets are not yet
  practical; filter first, for example with
  [`filter_expression_genes()`](https://diogro.github.io/gensbm/reference/filter_expression_genes.md).
- **Gaussian residuals.** Heavy tails and outliers affect the model as
  they affect any correlation. `transform = "nonparanormal"`
  rank-transforms each gene before projection.
- **Robustness is between chains.** Use at least 4 chains, and 8 or more
  for stable shares of robust genes.
- **Runs differ.** On six TCGA cohorts of 1000 genes, two runs of
  [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
  with 4 chains of 500 sweeps and different seeds agreed with an
  adjusted Rand index of 0.55 to 0.9 over all reported modules, and fits
  to two halves of the donors with 0.2 to 0.6. Report the robust
  modules, and check that the modules you interpret come back with
  another seed.
- **Programs need degrees of freedom.** On a 1000-gene liver cohort with
  193 residual df, modules were robust but programs mostly were not.

## 10. Which function to use

| Question | Function | Structure returned |
|----|----|----|
| Which genes co-vary, whatever the cause? | [`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md) | modules, programs, loadings |
| The same, comparably across conditions? | [`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md) | shared modules, loadings per condition |
| Which genes are directly linked? | [`fit_expression_network()`](https://diogro.github.io/gensbm/reference/fit_expression_network.md) | a sparse graph and its blocks |

The two are complementary. Shared drivers produce correlation without
direct links, and direct regulation can be invisible in a module
dominated by its driver.
