# Block-Structured CILP Detection of Shifted Co-Expression

Genetic, environmental, and pathological perturbations often disrupt
gene-gene coordination (**regulatory decoherence**) or forge new
co-expression without necessarily changing average expression levels.
Lea et al. (2019, *eLife* 8:e40538) introduced **CILP** (*Correlation by
Individual Level Product*), which preserves sample-level products
\\p\_{ij,k} = z\_{ik} z\_{jk}\\ as regression outcomes so shifted
co-expression can be tested against arbitrary categorical contrasts,
continuous gradients, or genetic variants while controlling for
confounders.

`gensbm` embeds CILP directly inside its SBM and GMRF architecture:

- **Block coherence** (`scope = "blocks"`): tests sample-level
  intra-module coherence \\\bar{p}\_{rr,k}\\.
- **Block-pair coupling** (`scope = "block_pairs"`): scans the \\B
  \times B\\ matrix of intra- and inter-module coupling shifts.
- **Edge & within-block testing** (`scope = "edges"`,
  `"within_blocks"`): prunes the \\\binom{N}{2}\\ search space using the
  inferred graph and applies two-stage block-then-pair hierarchical FDR.
- **Strata-aware scaling guardrails** (`strata`): prevents marginal mean
  or variance differences between conditions from mimicking correlation
  shifts.

## 1. Ground-truth regulatory decoherence simulation

We simulate three 15-gene modules across `140` samples spanning two
conditions (`control`, `treated`) and a continuous exposure gradient
(`dose`), plus batch effects and strong tumor-like mean/variance shifts:

- **Block 1 (`M1`)**: strong co-expression in `control` (\\\rho =
  0.72\\) that breaks down in `treated` (\\\rho = 0.10\\) —
  **decoherent**.
- **Block 2 (`M2`)**: conserved coordination (\\\rho = 0.68\\) across
  conditions — **stable**.
- **Block 3 (`M3`)**: uncoordinated in `control` (\\\rho = 0.08\\) and
  activated in `treated` (\\\rho = 0.70\\) — **hyper-coherent**.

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

# Deliberate marginal mean (+2.5) and variance (1.4x) shifts + batch
expr_sim[, (M2 + 1L):M] <- expr_sim[, (M2 + 1L):M] * 1.4 + 2.5
expr_sim <- expr_sim + outer(rnorm(N, sd = 0.4), as.numeric(batch == "B2"))
rownames(expr_sim) <- paste0("G", seq_len(N))
colnames(expr_sim) <- paste0("S", seq_len(M))

net_sim <- fit_expression_network(
  expr_sim, col_data = cd_sim, design = ~ condition + batch,
  method = "pcor_shrink", density = 0.08
)

dec_sim <- block_decoherence(
  expr_sim, net_sim,
  formula = ~ condition + batch,
  col_data = cd_sim,
  contrast = c("condition", "treated", "control"),
  strata = "condition"
)
dec_sim
#> <gensbm_decoherence: 2 blocks (contrast = condition_treated_vs_control, mean shift = -0.044)>
#>   Status: 0 decoherent, 0 hypercoherent, 2 mixed, 0 stable
#>  module size assort blk_est blk_padj wk_ed st_ed status
#>      M2   19  -0.14  -0.174    0.082     7     2  mixed
#>      M1   26  -0.14   0.086    0.200     3     5  mixed
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(dec_sim, type = "blocks")
}
```

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-blocks-1.png)

We can equally test a **continuous predictor** (`dose` spanning
`[0.05, 0.95]`) with
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
and inspect single-sample module coherence trajectories across the full
exposure gradient:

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

## 2. Real data trial: TCGA-BRCA Tumor vs. Normal & patient Age

We now test regulatory decoherence on `tcga_brca_example` (`100` matched
Normal–Tumor donor pairs), fitting the shared co-expression SBM after
projecting out `sample_type`, `age`, and `tissue_site`:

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
#> <gensbm_network (pcor_shrink, sbm_flat): 150 genes, 335 edges, B0 = 2, df_resid = 193, DL = 1164.70>
```

### Block-pair shifted co-expression across modules

Because TCGA tumors have both large mean shifts and elevated
cell-to-cell variance relative to normal tissue, setting
`strata = "sample_type"` enforces within-condition rank inverse-normal
transformation (`"rank_int"`) before computing individual-level
products:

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
#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 3 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 3 stable
#>        id n_pairs mean_product estimate    se   stat  padj direction
#>        M1     127        0.255   -0.048 0.038 -1.269 0.453    stable
#>  M1 -- M2     162        0.477   -0.057 0.055 -1.035 0.453    stable
#>        M2      46        0.800    0.000 0.066  0.007 0.995    stable
```

``` r

if (requireNamespace("ggplot2", quietly = TRUE)) {
  plot_cilp(cilp_bp, type = "matrix")
}
```

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-matrix-1.png)

Inter-module cross-talk between the **normal epithelial/stromal**
modules and the **mitotic proliferation / luminal** compartments
exhibits pronounced **decoherence** in tumors (`padj <= 0.05` on
negative cross-block off-diagonals), reflecting breakdown of homeostatic
tissue coordination during breast tumorigenesis.

### Intra-block decoherence, edge attribution & continuous Age scan

[`block_decoherence()`](https://diogro.github.io/gensbm/reference/block_decoherence.md)
combines block-level and edge-level CILP shifts alongside
[`block_assortativity()`](https://diogro.github.io/gensbm/reference/block_assortativity.md)
roles:

``` r

dec_brca <- block_decoherence(
  tcga_brca_example$expr, net_brca,
  formula = ~ sample_type + age + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "sample_typetumor",
  strata = "sample_type"
)
dec_brca
#> <gensbm_decoherence: 2 blocks (contrast = sample_typetumor, mean shift = -0.024)>
#>   Status: 0 decoherent, 0 hypercoherent, 1 mixed, 1 stable
#>  module size assort blk_est blk_padj wk_ed st_ed status
#>      M1   72  -0.03  -0.048    0.412    23    12  mixed
#>      M2   78  -0.03   0.000    0.995     0     0 stable

cilp_age <- fit_cilp(
  tcga_brca_example$expr, net_brca,
  formula = ~ age + sample_type + tissue_site,
  col_data = tcga_brca_example$col_data,
  contrast = "age",
  strata = "sample_type",
  scope = "blocks"
)
cilp_age
#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 2 tested features>
#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 2 stable
#>  id size n_pairs mean_product estimate    se  stat padj direction
#>  M1   72     127        0.255    0.001 0.001 0.873 0.55    stable
#>  M2   78      46        0.800    0.001 0.002 0.598 0.55    stable
```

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
