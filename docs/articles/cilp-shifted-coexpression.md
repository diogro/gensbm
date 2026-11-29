# Shifted co-expression with CILP

A treatment, a genotype or a disease can change how strongly genes are
correlated without changing their mean expression. A loss of correlation
is called regulatory decoherence. Lea et al. (2019) proposed CILP
(Correlation by Individual Level Product) to test for such changes. For
a pair of standardized genes \\i\\ and \\j\\, the product \\p\_{ij,k} =
z\_{ik} z\_{jk}\\ in sample \\k\\ is that sample’s contribution to their
correlation. Regressing the products on a predictor tests whether the
correlation changes with it. The predictor can be a condition, a
continuous variable or a genotype, and the regression can include
covariates.

Testing every pair of genes costs too many tests. `gensbm` uses the
fitted blocks and network to choose what to test, through the `scope`
argument:

- `"blocks"`: the mean product within each block, one test per block.
- `"block_pairs"`: the mean product within and between blocks.
- `"edges"` and `"within_blocks"`: single pairs, limited to the
  network’s edges or to pairs within a block, with a two-stage
  correction (blocks first, then pairs within the significant blocks).

The `strata` argument standardizes the genes within each condition.
Without it, a difference in mean or variance between conditions looks
like a change in correlation.

## 1. A simulation with known changes

We simulate three groups of 15 genes in 140 samples, half `control` and
half `treated`:

- **Group 1:** correlated in `control` (\\\rho = 0.72\\), nearly
  uncorrelated in `treated` (\\\rho = 0.10\\). This is decoherence.
- **Group 2:** equally correlated in both (\\\rho = 0.68\\).
- **Group 3:** nearly uncorrelated in `control` (\\\rho = 0.08\\),
  correlated in `treated` (\\\rho = 0.70\\).

The treated samples also get a higher mean and a larger variance, and
there is a batch effect, so the test has to see past all three.

``` r

library(gensbm)
set.seed(303L)

N <- 45L; M <- 140L; M2 <- M / 2L
cond <- factor(rep(c("control", "treated"), each = M2),
               levels = c("control", "treated"))
dose <- c(runif(M2, 0, 0.2), runif(M2, 0.8, 1.0))
batch <- factor(rep(c("B1", "B2"), length.out = M))
cd_sim <- data.frame(condition = cond, dose = dose, batch = batch)

gen_blk <- function(m_sub, p, rho) {
  f <- rnorm(m_sub)
  sqrt(rho) * outer(rep(1, p), f) + sqrt(1 - rho) * matrix(rnorm(p * m_sub), p, m_sub)
}

expr_sim <- matrix(0, nrow = N, ncol = M)
expr_sim[1:15,  1:M2]        <- gen_blk(M2, 15L, 0.72)
expr_sim[1:15,  (M2 + 1L):M] <- gen_blk(M2, 15L, 0.10)
expr_sim[16:30, 1:M2]        <- gen_blk(M2, 15L, 0.68)
expr_sim[16:30, (M2 + 1L):M] <- gen_blk(M2, 15L, 0.68)
expr_sim[31:45, 1:M2]        <- gen_blk(M2, 15L, 0.08)
expr_sim[31:45, (M2 + 1L):M] <- gen_blk(M2, 15L, 0.70)

# Shift the mean (+2.5) and scale (1.4x) of the treated samples, and add batch
expr_sim[, (M2 + 1L):M] <- expr_sim[, (M2 + 1L):M] * 1.4 + 2.5
expr_sim <- expr_sim + outer(rnorm(N, sd = 0.4), as.numeric(batch == "B2"))
rownames(expr_sim) <- paste0("G", seq_len(N))
colnames(expr_sim) <- paste0("S", seq_len(M))
```

CILP needs blocks to test. Each simulated group follows one shared
factor, which is what the functional modules model looks for.
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md)
finds one set of modules for both conditions: the conditions share the
modules, and every gene has one loading per condition. So groups 1 and
3, which hold together in one condition only, are still found whole, and
CILP can then test them. (A partial-correlation network finds no blocks
in data like these: with 15 genes and correlation \\\rho\\, the partial
correlation of two genes given the rest is \\\rho / (1 + 13\rho) \approx
0.07\\ at \\\rho = 0.72\\.)

``` r

set.seed(1L)
fm_sim <- fit_layered_functional_modules(
  expr_sim, condition = "condition", col_data = cd_sim, design = ~ batch,
  chains = 4, sweeps = 300, independent = FALSE
)
fm_sim$condition_modules
#>   module size robustness coherence_control modularity_control coherence_treated
#> 1      1   15          1        0.70231822         0.21677569         0.1044996
#> 2      2   15          1        0.67505244         0.21972829         0.6399840
#> 3      3   15          1        0.08933867         0.01318468         0.7388018
#>   modularity_treated
#> 1         0.01598976
#> 2         0.22430623
#> 3         0.22807901
table(module = fm_sim$genes$module, group = rep(1:3, each = 15L), useNA = "ifany")
#>       group
#> module  1  2  3
#>      1 15  0  0
#>      2  0 15  0
#>      3  0  0 15
```

[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
takes the fit as `blocks`. `pair_source = "all"` averages the products
over every pair of genes in a module.

``` r

cilp_sim <- fit_cilp(
  expr_sim, blocks = fm_sim,
  formula = ~ condition + batch,
  col_data = cd_sim,
  contrast = c("condition", "treated", "control"),
  strata = "condition",
  scope = "blocks", pair_source = "all"
)
cilp_sim
#> <gensbm_cilp (scope = blocks, contrast = condition_treated_vs_control, SE = HC3, strata=condition): 3 tested features>
#>   Shifts (padj <= 0.05): 1 decoherent (-), 1 hypercoherent (+), 1 stable
#>  id size n_pairs mean_product estimate    se   stat     padj     direction
#>  M1   15     105        0.391   -0.627 0.115 -5.448 6.89e-07    decoherent
#>  M3   15     105        0.393    0.654 0.134  4.899 4.01e-06 hypercoherent
#>  M2   15     105        0.658   -0.025 0.147 -0.173 8.63e-01        stable
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_sim, type = "blocks")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-blocks-1.png)

The test labels the module of group 1 decoherent, that of group 2 stable
and that of group 3 hypercoherent.

The predictor can also be continuous. Here the correlation of group 1
falls and that of group 3 rises along `dose`, and
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
tests the slope. The trajectory plot shows each sample’s mean product
against `dose`:

``` r

dose_grad <- seq(0.05, 0.95, length.out = M)
cd_grad <- data.frame(dose = dose_grad, batch = batch)
gen_grad <- function(p, rho_vec) {
  f <- rnorm(length(rho_vec))
  s_f <- sqrt(pmax(rho_vec, 0))
  s_e <- sqrt(pmax(1 - rho_vec, 0))
  sweep(matrix(1, p, 1) %*% t(f), 2L, s_f, "*") +
    sweep(matrix(rnorm(p * length(rho_vec)), p, length(rho_vec)), 2L, s_e, "*")
}
expr_dose <- rbind(
  gen_grad(15L, 0.80 * (1 - dose_grad)),   # M1: progressive decoherence
  gen_grad(15L, rep(0.65, M)),             # M2: stable coordination
  gen_grad(15L, 0.80 * dose_grad)          # M3: progressive hyper-coherence
)
rownames(expr_dose) <- paste0("G", seq_len(N))
colnames(expr_dose) <- paste0("S", seq_len(M))

fit_dose <- fit_cilp(
  expr_dose,
  blocks = rep(1:3, each = 15L),
  formula = ~ dose + batch,
  col_data = cd_grad,
  contrast = "dose",
  scope = "blocks",
  pair_source = "all"
)
fit_dose
#> <gensbm_cilp (scope = blocks, contrast = dose, SE = HC3): 3 tested features>
#>   Shifts (padj <= 0.05): 1 decoherent (-), 1 hypercoherent (+), 1 stable
#>  id size n_pairs mean_product estimate    se   stat    padj     direction
#>  M1   15     105        0.359   -0.729 0.208 -3.506 0.00184    decoherent
#>  M3   15     105        0.405    0.471 0.198  2.381 0.02800 hypercoherent
#>  M2   15     105        0.601   -0.116 0.281 -0.412 0.68100        stable

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(fit_dose, type = "trajectory")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-dose-1.png)

## 2. TCGA breast cancer: tumour against normal, and age

`tcga_brca_example` holds 150 genes in 100 tumour and 100 normal breast
samples from the same donors. We find one set of co-expression modules
for tumour and normal tissue with
[`fit_layered_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_layered_functional_modules.md),
projecting out `age` and `tissue_site` within each, and name each module
by its most enriched gene set. The same fit is used in the [differential
co-expression](https://diogro.github.io/gensbm/articles/differential-coexpression.md)
article.

``` r

data(tcga_brca_example)
brca <- tcga_brca_example
des <- ~ sample_type + age + tissue_site

set.seed(6L)
fm_brca <- fit_layered_functional_modules(
  brca$expr, condition = "sample_type", col_data = brca$col_data,
  design = ~ age + tissue_site,
  chains = 4, sweeps = 300, independent = FALSE
)
fm_brca
#> Functional modules across 2 conditions (normal: 94 df, tumor: 94 df)
#> Functional modules (nested block-factor model): 150 genes, 188 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 8 modules holding 89% of genes; 8 robust across chains, holding 89%
#>   level 2: 2 programs holding 75% of genes; 1 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 75% of genes; 0 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: normal 0.174, tumor 0.362
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q):
#>  module size robustness coherence_normal modularity_normal coherence_tumor
#>       1   25       1.00             0.78             0.057            0.78
#>       2   23       0.92             0.55             0.018            0.48
#>       4   22       0.94             0.87             0.040            0.75
#>       3   20       0.98             0.78             0.024            0.42
#>       6   20       1.00             0.47             0.021            0.72
#>       8    9       1.00             0.67             0.007            0.85
#>       9    8       1.00             0.58             0.005            0.67
#>      11    7       0.82             0.63             0.003            0.27
#>  modularity_tumor
#>             0.102
#>             0.045
#>             0.088
#>             0.024
#>             0.072
#>             0.020
#>             0.011
#>             0.002

enr <- enrich_modules(fm_brca, brca$gene_sets)$table
enr <- enr[enr$padj <= 0.05, ]
set_of <- vapply(split(as.character(enr$term), enr$module), function(v) v[1], "")
set_of
#>                         M1                         M2 
#> "Cell_Cycle_Proliferation"     "Luminal_ER_Signaling" 
#>                         M3                         M4 
#>      "Basal_Myoepithelial"    "Adipose_Normal_Stroma" 
#>                         M6                         M8 
#>           "ECM_Remodeling"        "Immune_Interferon" 
#>                         M9 
#>        "Immune_Interferon"
```

### Within modules

Tumours differ from normal tissue in both mean and variance.
`strata = "sample_type"` rank-transforms each gene to a normal
distribution within each sample type before the products are computed.

``` r

cilp_blk <- fit_cilp(
  brca$expr, blocks = fm_brca,
  formula = des, col_data = brca$col_data,
  contrast = c("sample_type", "tumor", "normal"),
  strata = "sample_type",
  scope = "blocks", pair_source = "all"
)
cilp_blk
#> <gensbm_cilp (scope = blocks, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 8 tested features>
#>   Shifts (padj <= 0.05): 1 decoherent (-), 0 hypercoherent (+), 7 stable
#>   id size n_pairs mean_product estimate    se   stat   padj  direction
#>  M11    7      21        0.476   -0.366 0.118 -3.104 0.0176 decoherent
#>   M6   20     190        0.570    0.255 0.114  2.235 0.1060     stable
#>   M3   20     190        0.504   -0.199 0.110 -1.813 0.1440     stable
#>   M2   23     253        0.362   -0.150 0.083 -1.810 0.1440     stable
#>   M8    9      36        0.745    0.195 0.147  1.322 0.3010     stable
#>   M9    8      28        0.603    0.112 0.121  0.926 0.4620     stable
#>   M4   22     231        0.807   -0.124 0.148 -0.837 0.4620     stable
#>   M1   25     300        0.763    0.015 0.145  0.104 0.9180     stable
```

1 of the 8 modules changes in internal coordination at `padj <= 0.05`.
The genes of a module are about as tightly correlated in tumours as in
normal tissue.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_blk, type = "blocks")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-blocks-1.png)

### Between modules

`scope = "block_pairs"` also tests every pair of modules: does the
correlation between the genes of one module and the genes of another
change?

``` r

cilp_bp <- fit_cilp(
  brca$expr, blocks = fm_brca,
  formula = des, col_data = brca$col_data,
  contrast = c("sample_type", "tumor", "normal"),
  strata = "sample_type",
  scope = "block_pairs", pair_source = "all"
)
cilp_bp
#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 36 tested features>
#>   Shifts (padj <= 0.05): 9 decoherent (-), 3 hypercoherent (+), 24 stable
#>         id n_pairs mean_product estimate    se   stat     padj     direction
#>   M3 -- M4     440       -0.165    0.621 0.107  5.789 1.02e-06    decoherent
#>   M1 -- M3     500        0.049   -0.500 0.111 -4.496 1.84e-04    decoherent
#>   M4 -- M8     198        0.006    0.517 0.118  4.369 1.84e-04 hypercoherent
#>   M2 -- M4     506       -0.204    0.414 0.095  4.367 1.84e-04    decoherent
#>  M1 -- M11     175       -0.049   -0.469 0.110 -4.264 1.84e-04 hypercoherent
#>  M4 -- M11     154       -0.149    0.492 0.116  4.241 1.84e-04    decoherent
#>   M2 -- M3     460        0.165   -0.388 0.092 -4.233 1.84e-04    decoherent
#>   M1 -- M2     575        0.026   -0.402 0.098 -4.119 2.54e-04    decoherent
#>   M1 -- M6     500       -0.074   -0.329 0.089 -3.701 1.12e-03 hypercoherent
#>   M2 -- M8     207        0.004   -0.286 0.091 -3.131 7.00e-03    decoherent
#>        M11      21        0.476   -0.366 0.118 -3.104 7.00e-03    decoherent
#>  M2 -- M11     161        0.302   -0.279 0.090 -3.085 7.00e-03    decoherent

bp <- cilp_bp$results
between <- bp[bp$module_a != bp$module_b & bp$padj <= 0.05, ]
between$set_a <- set_of[between$module_a]
between$set_b <- set_of[between$module_b]
head(between[, c("set_a", "set_b", "mean_product", "estimate", "padj", "direction")], 10L)
#>                       set_a                 set_b mean_product   estimate
#> 1       Basal_Myoepithelial Adipose_Normal_Stroma -0.165017630  0.6210542
#> 2  Cell_Cycle_Proliferation   Basal_Myoepithelial  0.049150977 -0.4995770
#> 3     Adipose_Normal_Stroma     Immune_Interferon  0.006138164  0.5174737
#> 4      Luminal_ER_Signaling Adipose_Normal_Stroma -0.204228426  0.4140619
#> 5  Cell_Cycle_Proliferation                  <NA> -0.048818931 -0.4685303
#> 6     Adipose_Normal_Stroma                  <NA> -0.148717052  0.4915900
#> 7      Luminal_ER_Signaling   Basal_Myoepithelial  0.165187801 -0.3879974
#> 8  Cell_Cycle_Proliferation  Luminal_ER_Signaling  0.026357973 -0.4021924
#> 9  Cell_Cycle_Proliferation        ECM_Remodeling -0.074262856 -0.3292191
#> 10     Luminal_ER_Signaling     Immune_Interferon  0.003591646 -0.2856615
#>            padj     direction
#> 1  1.019295e-06    decoherent
#> 2  1.835258e-04    decoherent
#> 3  1.835258e-04 hypercoherent
#> 4  1.835258e-04    decoherent
#> 5  1.835258e-04 hypercoherent
#> 6  1.835258e-04    decoherent
#> 7  1.835258e-04    decoherent
#> 8  2.536397e-04    decoherent
#> 9  1.121597e-03 hypercoherent
#> 10 6.997234e-03    decoherent
```

11 of the 28 pairs of modules change at `padj <= 0.05`. So the
difference between tumour and normal tissue in these data is less in how
tightly each module holds together than in how the modules relate to
each other. `mean_product` is the average correlation between the two
modules over all samples, and `estimate` is its change in tumours. The
`direction` label compares the two: decoherent when the change is
opposite in sign to the average correlation, hypercoherent when they
agree. When the average is close to zero the label means little, and the
estimate is the thing to read.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_bp, type = "matrix")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-matrix-1.png)

### A continuous predictor: age

``` r

cilp_age <- fit_cilp(
  brca$expr, blocks = fm_brca,
  formula = ~ age + sample_type + tissue_site,
  col_data = brca$col_data,
  contrast = "age",
  strata = "sample_type",
  scope = "blocks", pair_source = "all"
)
cilp_age
#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 8 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 8 stable
#>   id size n_pairs mean_product estimate    se   stat  padj direction
#>   M3   20     190        0.504    0.005 0.003  1.442 0.606    stable
#>   M8    9      36        0.745    0.007 0.005  1.440 0.606    stable
#>   M2   23     253        0.362    0.003 0.003  1.034 0.730    stable
#>   M6   20     190        0.570   -0.003 0.003 -0.908 0.730    stable
#>   M4   22     231        0.807   -0.003 0.006 -0.472 0.853    stable
#>   M9    8      28        0.603    0.002 0.004  0.455 0.853    stable
#>  M11    7      21        0.476    0.001 0.004  0.324 0.853    stable
#>   M1   25     300        0.763    0.000 0.004 -0.027 0.978    stable
```

0 of the 8 modules change in coordination with the donor’s age.

### Single edges of the network

With a fitted network, `scope = "edges"` tests each edge by itself, and
[`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
combines the block test and the edge test in one table. Here the blocks
are the network’s own.

``` r

set.seed(42L)
net_brca <- fit_expression_network(
  brca$expr, col_data = brca$col_data, design = des,
  method = "pcor_shrink", density = 0.03
)

dec_brca <- block_decoherence(
  brca$expr, net_brca,
  formula = des, col_data = brca$col_data,
  contrast = "sample_typetumor",
  strata = "sample_type"
)
dec_brca
#> <gensbm_decoherence: 3 blocks (contrast = sample_typetumor, mean shift = -0.011)>
#>   Status: 0 decoherent, 0 hypercoherent, 2 mixed, 1 stable
#>  module size assort blk_est blk_padj wk_ed st_ed status
#>      M2   42   0.32  -0.104    0.112    17     6  mixed
#>      M1   75   0.64   0.092    0.224     3     5  mixed
#>      M3   33   0.36  -0.021    0.817     0     0 stable
```

`wk_ed` and `st_ed` count the edges of each block that weaken and
strengthen in tumours. A block with no overall shift but with
significant edges in both directions is `"mixed"`.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_brca, type = "edges", top_n = 12L)
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-edges-1.png)

``` r

plot_cilp(dec_brca, type = "hierarchy", label_top = 12L, arc_level = 0L)
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-hier-1.png)

### Reference

Lea, A., Subramaniam, M., Ko, A., Lehtimäki, T., Raitoharju, E.,
Kähönen, M., Seppälä, I., Mononen, N., Raitakari, O. T., Ala-Korpela,
M., Pajukanta, P., & Ayroles, J. F. (2019). Genetic and environmental
perturbations lead to regulatory decoherence. *eLife*, 8:e40538.
<https://doi.org/10.7554/eLife.40538>
