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

net_sim <- fit_expression_network(
  expr_sim, col_data = cd_sim, design = ~ condition + batch,
  method = "pcor_shrink", density = 0.08
)
net_sim
#> <gensbm_network (pcor_shrink, null): 45 genes, 79 edges, B0 = 1, df_resid = 137, DL = 132.39 [null: no modular structure]>
#>   blocks gain 0.0 nats over one block
```

The network fit finds 1 block, not three. Each simulated group follows
one shared factor, so its genes are strongly correlated but only weakly
partially correlated: with 15 genes and correlation \\\rho\\, the
partial correlation of two genes given the rest is \\\rho / (1 + 13\rho)
\approx 0.07\\ at \\\rho = 0.72\\. Groups like these are what
[`fit_functional_modules()`](https://diogro.github.io/gensbm/reference/fit_functional_modules.md)
is for (see the [functional
modules](https://diogro.github.io/gensbm/articles/functional-modules.md)
article). CILP tests the blocks it is given, so we pass the simulated
groups as `blocks`.

``` r

dec_sim <- block_decoherence(
  expr_sim, net_sim, blocks = rep(1:3, each = 15L),
  formula = ~ condition + batch,
  col_data = cd_sim,
  contrast = c("condition", "treated", "control"),
  strata = "condition"
)
dec_sim
#> <gensbm_decoherence: 3 blocks (contrast = condition_treated_vs_control, mean shift = +0.016)>
#>   Status: 1 decoherent, 1 hypercoherent, 0 mixed, 1 stable
#>  module size assort blk_est blk_padj wk_ed st_ed        status
#>      M1   15   0.29  -0.524 6.21e-05    17     0    decoherent
#>      M3   15   0.50   0.577 6.21e-05     0    13 hypercoherent
#>      M2   15   0.38  -0.007 9.65e-01     0     0        stable
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_sim, type = "blocks")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-blocks-1.png)

The test labels group 1 decoherent, group 2 stable and group 3
hypercoherent.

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
#>  M1   15     105        0.395   -0.849 0.172 -4.943 6.64e-06    decoherent
#>  M3   15     105        0.364    0.803 0.205  3.918 2.11e-04 hypercoherent
#>  M2   15     105        0.627    0.342 0.254  1.342 1.82e-01        stable

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(fit_dose, type = "trajectory")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-dose-1.png)

## 2. TCGA breast cancer: tumour against normal, and age

`tcga_brca_example` holds 150 genes in 100 tumour and 100 normal breast
samples from the same donors. We fit one network to all samples after
projecting out `sample_type`, `age` and `tissue_site`:

``` r

data(tcga_brca_example)
set.seed(42L)

net_brca <- fit_expression_network(
  tcga_brca_example$expr,
  col_data = tcga_brca_example$col_data,
  design = ~ sample_type + age + tissue_site,
  method = "pcor_shrink",
  density = 0.03
)
net_brca
#> <gensbm_network (pcor_shrink, sbm_nested): 150 genes, 335 edges, B0 = 3, B1 = 1, df_resid = 193, DL = 1035.61>
#>   blocks gain 35.1 nats over one block
```

### Within and between blocks

Tumours differ from normal tissue in both mean and variance.
`strata = "sample_type"` rank-transforms each gene to a normal
distribution within each sample type before the products are computed:

``` r

cilp_bp <- fit_cilp(
  tcga_brca_example$expr, net_brca,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = c("sample_type", "tumor", "normal"),
  strata = "sample_type",
  scope = "block_pairs"
)
cilp_bp
#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 6 tested features>
#>   Shifts (padj <= 0.05): 1 decoherent (-), 0 hypercoherent (+), 5 stable
#>        id n_pairs mean_product estimate    se   stat   padj  direction
#>  M1 -- M2      56        0.113   -0.126 0.042 -3.037 0.0163 decoherent
#>        M2      98        0.265   -0.104 0.049 -2.098 0.1120     stable
#>  M2 -- M3      58        0.408   -0.112 0.071 -1.593 0.2240     stable
#>        M1      98        0.713    0.092 0.063  1.448 0.2240     stable
#>  M1 -- M3    2475        0.024    0.018 0.027  0.654 0.6160     stable
#>        M3      25        0.825   -0.021 0.089 -0.232 0.8170     stable
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_bp, type = "matrix")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-matrix-1.png)

1 of the 6 tests is significant at `padj <= 0.05` (M1 – M2: decoherent
in tumours). The estimates are small next to the simulated ones.

### Blocks, their edges, and age

[`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
runs the block test and the edge test together and adds each block’s
assortativity. A block with no overall shift but with significant edges
in both directions is `"mixed"`. The second call tests whether
coordination within blocks changes with the donor’s age.

``` r

dec_brca <- block_decoherence(
  tcga_brca_example$expr, net_brca,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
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

cilp_age <- fit_cilp(
  tcga_brca_example$expr, net_brca,
  formula = ~ age + sample_type + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "age",
  strata = "sample_type",
  scope = "blocks"
)
cilp_age
#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 3 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 3 stable
#>  id size n_pairs mean_product estimate    se  stat  padj direction
#>  M3   33      25        0.825    0.004 0.003 1.507 0.216    stable
#>  M2   42      98        0.265    0.002 0.002 1.467 0.216    stable
#>  M1   75      98        0.713    0.000 0.002 0.083 0.934    stable
```

For tumour against normal, the blocks are labelled 2 mixed, 1 stable.
For age, 0 of the 3 blocks change at `padj <= 0.05`.

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_brca, type = "blocks")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-blocks-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_brca, type = "edges", top_n = 12L)
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-edges-1.png)

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_brca$cilp_blocks, type = "trajectory")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-traj-1.png)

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
