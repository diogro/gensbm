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
factor, which is what
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
looks for, so we use it to find the groups. (A partial-correlation
network finds no blocks in data like these: with 15 genes and
correlation \\\rho\\, the partial correlation of two genes given the
rest is \\\rho / (1 + 13\rho) \approx 0.07\\ at \\\rho = 0.72\\.)

``` r

set.seed(1L)
fm_sim <- fit_functional_modules(
  expr_sim, col_data = cd_sim, design = ~ condition + batch,
  chains = 4, sweeps = 300
)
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
#>  M3   15     105        0.346    0.473 0.140  3.383 0.00162 hypercoherent
#>  M1   15     105        0.355   -0.734 0.220 -3.339 0.00162    decoherent
#>  M2   15     105        0.645   -0.113 0.235 -0.482 0.63100        stable

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(fit_dose, type = "trajectory")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-dose-1.png)

## 2. TCGA breast cancer: tumour against normal, and age

`tcga_brca_example` holds 150 genes in 100 tumour and 100 normal breast
samples from the same donors. We find its co-expression modules after
projecting out `sample_type`, `age` and `tissue_site`, and name each
module by its most enriched gene set.

``` r

data(tcga_brca_example)
brca <- tcga_brca_example
des <- ~ sample_type + age + tissue_site

set.seed(6L)
fm_brca <- fit_functional_modules(brca$expr, col_data = brca$col_data,
                                  design = des, chains = 4, sweeps = 300)
fm_brca
#> Functional modules (nested block-factor model): 150 genes, 193 residual df, 4 chains
#>   genes sharing a driver: 100.0%
#>   level 1: 11 modules holding 85% of genes; 9 robust across chains, holding 73%
#>   level 2: 4 programs holding 75% of genes; 3 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 62% of genes; 0 robust across chains (too few for a stable share)
#>   -> report the robust modules; chain agreement does not prove modules are discrete

enr <- enrich_modules(fm_brca, brca$gene_sets)$table
enr <- enr[enr$padj <= 0.05, ]
set_of <- vapply(split(as.character(enr$term), enr$module), function(v) v[1], "")
set_of
#>                         M1                        M11 
#> "Cell_Cycle_Proliferation"        "Immune_Interferon" 
#>                        M12                        M14 
#>        "Immune_Interferon"      "Basal_Myoepithelial" 
#>                        M16                         M2 
#>      "Basal_Myoepithelial"     "Luminal_ER_Signaling" 
#>                         M5                         M7 
#>    "Adipose_Normal_Stroma"           "ECM_Remodeling" 
#>                         M8                         M9 
#>           "ECM_Remodeling"           "ECM_Remodeling"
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
#> <gensbm_cilp (scope = blocks, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 11 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 1 hypercoherent (+), 10 stable
#>   id size n_pairs mean_product estimate    se   stat    padj     direction
#>   M8    6      15        0.449    0.402 0.111  3.615 0.00421 hypercoherent
#>  M17    7      21        0.473   -0.225 0.118 -1.905 0.32100        stable
#>  M14   13      78        0.535   -0.177 0.116 -1.521 0.47700        stable
#>  M11   10      45        0.713    0.180 0.139  1.290 0.54600        stable
#>   M2   20     190        0.408   -0.088 0.089 -0.985 0.70300        stable
#>   M5   22     231        0.807   -0.124 0.148 -0.837 0.70300        stable
#>   M9    9      36        0.746    0.112 0.147  0.761 0.70300        stable
#>  M12    5      10        0.747    0.088 0.150  0.585 0.76900        stable
#>   M7    5      10        0.723   -0.044 0.151 -0.289 0.91800        stable
#>  M16    6      15        0.644    0.025 0.130  0.191 0.91800        stable
#>   M1   25     300        0.763    0.015 0.145  0.104 0.91800        stable
```

1 of the 11 modules changes in internal coordination at `padj <= 0.05`.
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
#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 66 tested features>
#>   Shifts (padj <= 0.05): 13 decoherent (-), 11 hypercoherent (+), 42 stable
#>         id n_pairs mean_product estimate    se   stat     padj     direction
#>  M5 -- M16     132       -0.165    0.725 0.110  6.570 3.01e-08    decoherent
#>  M5 -- M14     286       -0.143    0.590 0.113  5.244 1.36e-05    decoherent
#>  M1 -- M17     175       -0.048   -0.516 0.110 -4.715 1.02e-04 hypercoherent
#>  M1 -- M14     325        0.014   -0.516 0.116 -4.467 1.90e-04    decoherent
#>  M5 -- M17     154       -0.149    0.519 0.117  4.452 1.90e-04    decoherent
#>  M2 -- M16     120        0.042   -0.442 0.102 -4.349 2.43e-04    decoherent
#>  M5 -- M11     220       -0.007    0.482 0.116  4.156 4.59e-04    decoherent
#>   M2 -- M5     440       -0.191    0.393 0.098  4.011 7.07e-04    decoherent
#>   M1 -- M2     500       -0.001   -0.409 0.103 -3.978 7.07e-04 hypercoherent
#>   M8 -- M9      54        0.455    0.437 0.111  3.951 7.07e-04 hypercoherent
#>   M1 -- M8     150        0.031   -0.378 0.096 -3.931 7.07e-04    decoherent
#>  M1 -- M16     150        0.092   -0.475 0.125 -3.812 1.02e-03    decoherent

bp <- cilp_bp$results
between <- bp[bp$module_a != bp$module_b & bp$padj <= 0.05, ]
between$set_a <- set_of[between$module_a]
between$set_b <- set_of[between$module_b]
head(between[, c("set_a", "set_b", "mean_product", "estimate", "padj", "direction")], 10L)
#>                       set_a                 set_b mean_product   estimate
#> 1     Adipose_Normal_Stroma   Basal_Myoepithelial -0.165340286  0.7245786
#> 2     Adipose_Normal_Stroma   Basal_Myoepithelial -0.143200803  0.5901635
#> 3  Cell_Cycle_Proliferation                  <NA> -0.048160791 -0.5164580
#> 4  Cell_Cycle_Proliferation   Basal_Myoepithelial  0.013893002 -0.5160524
#> 5     Adipose_Normal_Stroma                  <NA> -0.148683653  0.5188594
#> 6      Luminal_ER_Signaling   Basal_Myoepithelial  0.041881738 -0.4416477
#> 7     Adipose_Normal_Stroma     Immune_Interferon -0.006981291  0.4817590
#> 8      Luminal_ER_Signaling Adipose_Normal_Stroma -0.190751221  0.3932225
#> 9  Cell_Cycle_Proliferation  Luminal_ER_Signaling -0.001058592 -0.4090358
#> 10           ECM_Remodeling        ECM_Remodeling  0.455271426  0.4372999
#>            padj     direction
#> 1  3.008747e-08    decoherent
#> 2  1.356974e-05    decoherent
#> 3  1.015680e-04 hypercoherent
#> 4  1.898405e-04    decoherent
#> 5  1.898405e-04    decoherent
#> 6  2.434138e-04    decoherent
#> 7  4.588572e-04    decoherent
#> 8  7.066540e-04    decoherent
#> 9  7.066540e-04 hypercoherent
#> 10 7.066540e-04 hypercoherent
```

23 of the 55 pairs of modules change at `padj <= 0.05`. So the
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
#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 11 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 11 stable
#>   id size n_pairs mean_product estimate    se   stat  padj direction
#>  M11   10      45        0.713    0.008 0.005  1.631 0.607    stable
#>  M14   13      78        0.535    0.005 0.004  1.485 0.607    stable
#>   M9    9      36        0.746   -0.006 0.005 -1.310 0.607    stable
#>   M2   20     190        0.408    0.004 0.003  1.228 0.607    stable
#>  M16    6      15        0.644    0.004 0.004  1.072 0.627    stable
#>   M8    6      15        0.449   -0.002 0.003 -0.511 0.779    stable
#>  M12    5      10        0.747    0.003 0.006  0.482 0.779    stable
#>  M17    7      21        0.473    0.002 0.004  0.479 0.779    stable
#>   M5   22     231        0.807   -0.003 0.006 -0.472 0.779    stable
#>   M7    5      10        0.723   -0.002 0.005 -0.359 0.792    stable
#>   M1   25     300        0.763    0.000 0.004 -0.027 0.978    stable
```

0 of the 11 modules change in coordination with the donor’s age.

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
