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
#> 1      1   15          1        0.70556267         0.21677569         0.1035627
#> 2      2   15          1        0.67393600         0.21972829         0.6365884
#> 3      3   15          1        0.08904178         0.01318468         0.7374044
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
#>  id size n_pairs mean_product estimate    se   stat     padj     direction
#>  M3   15     105        0.372    0.748 0.154  4.858 9.57e-06 hypercoherent
#>  M1   15     105        0.393   -0.946 0.316 -2.990 4.96e-03    decoherent
#>  M2   15     105        0.664    0.485 0.303  1.603 1.11e-01        stable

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
#>   level 1: 10 modules holding 73% of genes; 9 robust across chains, holding 68%
#>   level 2: 4 programs holding 73% of genes; 1 robust across chains (too few for a stable share)
#>   level 3: 1 groups holding 73% of genes; 0 robust across chains (too few for a stable share)
#>   chains: log posterior spread 74 between chains, 44 within; agreement with the reported modules 0.91
#>   -> the chains were still improving over the kept sweeps: more sweeps would change the modules
#>   -> report the robust modules; chain agreement does not prove modules are discrete
#>   modularity of the shared modules: normal 0.111, tumor 0.247
#>   shared modules by condition (coherence: mean squared loading on the module's factor; modularity: contribution to Q):
#>  module size robustness coherence_normal modularity_normal coherence_tumor
#>       1   25       1.00             0.78             0.057            0.78
#>      12   20       0.82             0.39             0.021            0.57
#>       2   12       0.89             0.56             0.005            0.50
#>       9   12       0.89             0.89             0.013            0.80
#>      21    8       0.78             0.65             0.003            0.40
#>      10    7       0.83             0.86             0.003            0.62
#>      16    7       1.00             0.62             0.004            0.71
#>      22    7       0.89             0.62             0.003            0.30
#>      14    6       0.88             0.80             0.004            0.91
#>      19    6       0.92             0.76             0.002            0.43
#>  modularity_tumor
#>             0.102
#>             0.072
#>             0.013
#>             0.029
#>             0.005
#>             0.005
#>             0.009
#>             0.002
#>             0.010
#>             0.002

enr <- enrich_modules(fm_brca, brca$gene_sets)$table
enr <- enr[enr$padj <= 0.05, ]
set_of <- vapply(split(as.character(enr$term), enr$module), function(v) v[1], "")
set_of
#>                         M1                        M10 
#> "Cell_Cycle_Proliferation"    "Adipose_Normal_Stroma" 
#>                        M12                        M14 
#>           "ECM_Remodeling"        "Immune_Interferon" 
#>                        M16                        M19 
#>        "Immune_Interferon"      "Basal_Myoepithelial" 
#>                         M2                        M21 
#>     "Luminal_ER_Signaling"      "Basal_Myoepithelial" 
#>                         M9 
#>    "Adipose_Normal_Stroma"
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
#> <gensbm_cilp (scope = blocks, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 10 tested features>
#>   Shifts (padj <= 0.05): 1 decoherent (-), 0 hypercoherent (+), 9 stable
#>   id size n_pairs mean_product estimate    se   stat  padj  direction
#>  M22    7      21        0.476   -0.366 0.118 -3.104 0.022 decoherent
#>  M12   20     190        0.570    0.255 0.114  2.235 0.133     stable
#>  M10    7      21        0.745   -0.237 0.144 -1.647 0.338     stable
#>  M21    8      28        0.582   -0.177 0.122 -1.446 0.374     stable
#>  M19    6      15        0.539   -0.146 0.121 -1.213 0.453     stable
#>  M16    7      21        0.634    0.132 0.128  1.032 0.505     stable
#>  M14    6      15        0.833    0.144 0.161  0.899 0.528     stable
#>   M9   12      66        0.846   -0.074 0.157 -0.472 0.797     stable
#>   M1   25     300        0.763    0.015 0.145  0.104 0.945     stable
#>   M2   12      66        0.468   -0.007 0.098 -0.069 0.945     stable
```

1 of the 10 modules changes in internal coordination at `padj <= 0.05`.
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
#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 55 tested features>
#>   Shifts (padj <= 0.05): 15 decoherent (-), 5 hypercoherent (+), 35 stable
#>          id n_pairs mean_product estimate    se   stat     padj     direction
#>  M10 -- M21      56       -0.186    0.759 0.106  7.129 1.08e-09    decoherent
#>   M9 -- M21      96       -0.183    0.727 0.114  6.398 3.21e-08    decoherent
#>  M10 -- M19      42       -0.135    0.588 0.110  5.337 4.84e-06    decoherent
#>   M9 -- M19      72       -0.130    0.594 0.116  5.117 1.03e-05    decoherent
#>   M1 -- M21     200        0.077   -0.575 0.117 -4.905 2.18e-05    decoherent
#>   M1 -- M19     150       -0.038   -0.571 0.121 -4.724 3.58e-05 hypercoherent
#>  M10 -- M14      42       -0.016    0.601 0.127  4.718 3.58e-05    decoherent
#>  M10 -- M22      49       -0.144    0.503 0.112  4.490 8.40e-05    decoherent
#>   M1 -- M22     175       -0.049   -0.469 0.110 -4.264 1.92e-04 hypercoherent
#>   M9 -- M14      72       -0.006    0.526 0.129  4.085 3.55e-04    decoherent
#>   M9 -- M22      84       -0.153    0.478 0.121  3.961 5.26e-04    decoherent
#>    M1 -- M2     300       -0.014   -0.408 0.108 -3.793 9.12e-04 hypercoherent

bp <- cilp_bp$results
between <- bp[bp$module_a != bp$module_b & bp$padj <= 0.05, ]
between$set_a <- set_of[between$module_a]
between$set_b <- set_of[between$module_b]
head(between[, c("set_a", "set_b", "mean_product", "estimate", "padj", "direction")], 10L)
#>                       set_a               set_b mean_product   estimate
#> 1     Adipose_Normal_Stroma Basal_Myoepithelial -0.185552100  0.7586015
#> 2     Adipose_Normal_Stroma Basal_Myoepithelial -0.183462645  0.7265400
#> 3     Adipose_Normal_Stroma Basal_Myoepithelial -0.134775007  0.5884130
#> 4     Adipose_Normal_Stroma Basal_Myoepithelial -0.129573452  0.5938518
#> 5  Cell_Cycle_Proliferation Basal_Myoepithelial  0.077254540 -0.5751756
#> 6  Cell_Cycle_Proliferation Basal_Myoepithelial -0.038292467 -0.5712427
#> 7     Adipose_Normal_Stroma   Immune_Interferon -0.016403106  0.6009235
#> 8     Adipose_Normal_Stroma                <NA> -0.144498611  0.5025287
#> 9  Cell_Cycle_Proliferation                <NA> -0.048818931 -0.4685303
#> 10    Adipose_Normal_Stroma   Immune_Interferon -0.006162697  0.5264004
#>            padj     direction
#> 1  1.082292e-09    decoherent
#> 2  3.206289e-08    decoherent
#> 3  4.835985e-06    decoherent
#> 4  1.025924e-05    decoherent
#> 5  2.180269e-05    decoherent
#> 6  3.582777e-05 hypercoherent
#> 7  3.582777e-05    decoherent
#> 8  8.399084e-05    decoherent
#> 9  1.918524e-04 hypercoherent
#> 10 3.552376e-04    decoherent
```

19 of the 45 pairs of modules change at `padj <= 0.05`. So the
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
#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 10 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 10 stable
#>   id size n_pairs mean_product estimate    se   stat  padj direction
#>   M2   12      66        0.468    0.006 0.003  1.957 0.518    stable
#>  M14    6      15        0.833    0.007 0.006  1.292 0.730    stable
#>  M21    8      28        0.582    0.004 0.004  1.057 0.730    stable
#>  M19    6      15        0.539    0.004 0.004  0.974 0.730    stable
#>  M12   20     190        0.570   -0.003 0.003 -0.908 0.730    stable
#>   M9   12      66        0.846   -0.003 0.006 -0.472 0.911    stable
#>  M22    7      21        0.476    0.001 0.004  0.324 0.911    stable
#>  M10    7      21        0.745   -0.001 0.005 -0.230 0.911    stable
#>  M16    7      21        0.634    0.001 0.005  0.228 0.911    stable
#>   M1   25     300        0.763    0.000 0.004 -0.027 0.978    stable
```

0 of the 10 modules change in coordination with the donor’s age.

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
