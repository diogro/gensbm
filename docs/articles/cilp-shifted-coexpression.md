# Block-Structured CILP Detection of Shifted Co-Expression

Genetic, environmental, and pathological perturbations often disrupt
gene-gene coordination (**regulatory decoherence**) or forge new
co-expression without necessarily changing average expression levels.
Lea et al. (2019, *eLife* 8:e40538) introduced **CILP** (*Correlation by
Individual Level Product*), which preserves sample-level products
\\(p\_{ij,k} = z\_{ik} z\_{jk}\\) as regression outcomes so shifted
co-expression can be tested against arbitrary categorical contrasts,
continuous gradients, or genetic variants while controlling for
confounders.

`gensbm` embeds CILP directly inside its SBM and GMRF architecture:

- **Block coherence** (`scope = "blocks"`): tests sample-level
  intra-module coherence \\(\bar{p}\_{rr,k}\\).
- **Block-pair coupling** (`scope = "block_pairs"`): scans the \\(B
  \times B\\) matrix of intra- and inter-module coupling shifts.
- **Edge & within-block testing** (`scope = "edges"`,
  `"within_blocks"`): prunes the \\(\binom{N}{2}\\) search space using
  the inferred graph and applies two-stage block-then-pair hierarchical
  FDR.
- **Strata-aware scaling guardrails** (`strata`): prevents marginal mean
  or variance differences between conditions from mimicking correlation
  shifts.

## 1. Ground-truth regulatory decoherence simulation

We simulate three 15-gene modules across `140` samples spanning two
conditions (`control`, `treated`) and a continuous exposure gradient
(`dose`), plus batch effects and strong tumor-like mean/variance shifts:

- **Block 1 (`M1`)**: strong co-expression in `control` (\\(\rho =
  0.72\\)) that breaks down in `treated` (\\(\rho = 0.10\\)) —
  **decoherent**.
- **Block 2 (`M2`)**: conserved coordination (\\(\rho = 0.68\\)) across
  conditions — **stable**.
- **Block 3 (`M3`)**: uncoordinated in `control` (\\(\rho = 0.08\\)) and
  activated in `treated` (\\(\rho = 0.70\\)) — **hyper-coherent**.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``303L``)`\
\
`N`` ``<-`` ``45L``; ``M`` ``<-`` ``140L``; ``M2`` ``<-`` ``M`` ``/`` ``2L`\
`cond`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"control"``, ``"treated"``)``, each ``=`` ``M2``)``,`\
`               levels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"control"``, ``"treated"``)``)`\
`dose`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``M2``, ``0``, ``0.2``)``, `[`runif`](https://rdrr.io/r/stats/Uniform.html)`(``M2``, ``0.8``, ``1.0``)``)`\
`batch`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"B1"``, ``"B2"``)``, length.out ``=`` ``M``)``)`\
`cd_sim`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``condition ``=`` ``cond``, dose ``=`` ``dose``, batch ``=`` ``batch``)`\
\
`gen_blk`` ``<-`` ``function``(``m_sub``, ``p``, ``rho``)`` ``{`\
`  ``f`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``m_sub``)`\
`  `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``rho``)`` ``*`` `[`outer`](https://rdrr.io/r/base/outer.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``1``, ``p``)``, ``f``)`` ``+`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``1`` ``-`` ``rho``)`` ``*`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``p`` ``*`` ``m_sub``)``, ``p``, ``m_sub``)`\
`}`\
\
`expr_sim`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``0``, nrow ``=`` ``N``, ncol ``=`` ``M``)`\
`expr_sim``[``1``:``15``,  ``1``:``M2``]``        ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.72``)`\
`expr_sim``[``1``:``15``,  ``(``M2`` ``+`` ``1L``)``:``M``]`` ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.10``)`\
`expr_sim``[``16``:``30``, ``1``:``M2``]``        ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.68``)`\
`expr_sim``[``16``:``30``, ``(``M2`` ``+`` ``1L``)``:``M``]`` ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.68``)`\
`expr_sim``[``31``:``45``, ``1``:``M2``]``        ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.08``)`\
`expr_sim``[``31``:``45``, ``(``M2`` ``+`` ``1L``)``:``M``]`` ``<-`` ``gen_blk``(``M2``, ``15L``, ``0.70``)`\
\
`# Deliberate marginal mean (+2.5) and variance (1.4x) shifts + batch`\
`expr_sim``[``, ``(``M2`` ``+`` ``1L``)``:``M``]`` ``<-`` ``expr_sim``[``, ``(``M2`` ``+`` ``1L``)``:``M``]`` ``*`` ``1.4`` ``+`` ``2.5`\
`expr_sim`` ``<-`` ``expr_sim`` ``+`` `[`outer`](https://rdrr.io/r/base/outer.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``N``, sd ``=`` ``0.4``)``, `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``batch`` ``==`` ``"B2"``)``)`\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``expr_sim``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"G"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``N``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``expr_sim``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"S"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``M``)``)`\
\
`net_sim`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr_sim``, col_data ``=`` ``cd_sim``, design ``=`` ``~`` ``condition`` ``+`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``, density ``=`` ``0.08`\
`)`\
\
`dec_sim`` ``<-`` `[`block_decoherence`](https://diogro.github.io/gensbm/reference/block_decoherence.md)`(`\
`  ``expr_sim``, ``net_sim``,`\
`  formula ``=`` ``~`` ``condition`` ``+`` ``batch``,`\
`  col_data ``=`` ``cd_sim``,`\
`  contrast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"condition"``, ``"treated"``, ``"control"``)``,`\
`  strata ``=`` ``"condition"`\
`)`\
`dec_sim`\
`#> <gensbm_decoherence: 4 blocks (contrast = condition_treated_vs_control, mean shift = -0.065)>`\
`#>   Status: 1 decoherent, 0 hypercoherent, 1 mixed, 2 stable`\
`#>  module size assort blk_est blk_padj wk_ed st_ed     status`\
`#>      M2   12   0.00  -0.283    0.029     2     0 decoherent`\
`#>      M1   10  -0.07   0.165    0.150     1     2      mixed`\
`#>      M3   11  -0.12  -0.143    0.368     0     0     stable`\
`#>      M4   12   0.01   0.000    0.997     0     0     stable`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``dec_sim``, type ``=`` ``"blocks"``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-blocks-1.png)

We can equally test a **continuous predictor** (`dose` spanning
`[0.05, 0.95]`) with
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
and inspect single-sample module coherence trajectories across the full
exposure gradient:

\
`dose_grad`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0.05``, ``0.95``, length.out ``=`` ``M``)`\
`cd_grad`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``dose ``=`` ``dose_grad``, batch ``=`` ``batch``)`\
`gen_grad`` ``<-`` ``function``(``p``, ``rho_vec``)`` ``{`\
`  ``f`` ``<-`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``rho_vec``)``)`\
`  ``s_f`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``rho_vec``, ``0``)``)`\
`  ``s_e`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``1`` ``-`` ``rho_vec``, ``0``)``)`\
`  `[`sweep`](https://rdrr.io/r/base/sweep.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``1``, ``p``, ``1``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`t`](https://rdrr.io/r/base/t.html)`(``f``)``, ``2L``, ``s_f``, ``"*"``)`` ``+`\
`    `[`sweep`](https://rdrr.io/r/base/sweep.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``p`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``rho_vec``)``)``, ``p``, `[`length`](https://rdrr.io/r/base/length.html)`(``rho_vec``)``)``, ``2L``, ``s_e``, ``"*"``)`\
`}`\
`expr_dose`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`\
`  ``gen_grad``(``15L``, ``0.80`` ``*`` ``(``1`` ``-`` ``dose_grad``)``)``,   ``# M1: progressive decoherence`\
`  ``gen_grad``(``15L``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``0.65``, ``M``)``)``,             ``# M2: stable coordination`\
`  ``gen_grad``(``15L``, ``0.80`` ``*`` ``dose_grad``)``          ``# M3: progressive hyper-coherence`\
`)`\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``expr_dose``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"G"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``N``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``expr_dose``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"S"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``M``)``)`\
\
`fit_dose`` ``<-`` `[`fit_cilp`](https://diogro.github.io/gensbm/reference/fit_cilp.md)`(`\
`  ``expr_dose``,`\
`  blocks ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:``3``, each ``=`` ``15L``)``,`\
`  formula ``=`` ``~`` ``dose`` ``+`` ``batch``,`\
`  col_data ``=`` ``cd_grad``,`\
`  contrast ``=`` ``"dose"``,`\
`  scope ``=`` ``"blocks"``,`\
`  pair_source ``=`` ``"all"`\
`)`\
`fit_dose`\
`#> <gensbm_cilp (scope = blocks, contrast = dose, SE = HC3): 3 tested features>`\
`#>   Shifts (padj <= 0.05): 1 decoherent (-), 1 hypercoherent (+), 1 stable`\
`#>  id size n_pairs mean_product estimate    se   stat     padj     direction`\
`#>  M1   15     105        0.446   -1.074 0.207 -5.178 2.35e-06    decoherent`\
`#>  M3   15     105        0.427    1.127 0.307  3.672 5.15e-04 hypercoherent`\
`#>  M2   15     105        0.664    0.750 0.383  1.960 5.20e-02        stable`\
\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``fit_dose``, type ``=`` ``"trajectory"``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/sim-cilp-dose-1.png)

## 2. Real data trial: TCGA-BRCA Tumor vs. Normal & patient Age

We now test regulatory decoherence on `tcga_brca_example` (`100` matched
Normal–Tumor donor pairs), fitting the shared co-expression SBM after
projecting out `sample_type`, `age`, and `tissue_site`:

\
[`data`](https://rdrr.io/r/utils/data.html)`(``tcga_brca_example``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42L``)`\
\
`net_brca`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``tcga_brca_example``$``expr``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  design ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` ``0.03`\
`)`\
`net_brca`\
`#> <gensbm_network (pcor_shrink, pp): 150 genes, 335 edges, B0 = 4, df_resid = 193, DL = 1192.49>`

### Block-pair shifted co-expression across modules

Because TCGA tumors have both large mean shifts and elevated
cell-to-cell variance relative to normal tissue, setting
`strata = "sample_type"` enforces within-condition rank inverse-normal
transformation (`"rank_int"`) before computing individual-level
products:

\
`cilp_bp`` ``<-`` `[`fit_cilp`](https://diogro.github.io/gensbm/reference/fit_cilp.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  formula ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"sample_type"``, ``"tumor"``, ``"normal"``)``,`\
`  strata ``=`` ``"sample_type"``,`\
`  scope ``=`` ``"block_pairs"`\
`)`\
`cilp_bp`\
`#> <gensbm_cilp (scope = block_pairs, contrast = sample_type_tumor_vs_normal, SE = HC3, strata=sample_type): 10 tested features>`\
`#>   Shifts (padj <= 0.05): 1 decoherent (-), 0 hypercoherent (+), 9 stable`\
`#>        id n_pairs mean_product estimate    se   stat    padj  direction`\
`#>  M2 -- M4      28        0.170   -0.179 0.052 -3.426 0.00747 decoherent`\
`#>  M1 -- M4      33        0.260   -0.126 0.061 -2.065 0.17300     stable`\
`#>        M1      41        0.400   -0.117 0.063 -1.857 0.17300     stable`\
`#>  M1 -- M2      33        0.368   -0.104 0.057 -1.813 0.17300     stable`\
`#>  M1 -- M3      17        0.337   -0.090 0.053 -1.722 0.17300     stable`\
`#>        M3      52        0.657    0.104 0.069  1.501 0.22500     stable`\
`#>        M4      56        0.532   -0.088 0.074 -1.189 0.33700     stable`\
`#>  M2 -- M3      34        0.441    0.050 0.053  0.949 0.42900     stable`\
`#>        M2      23        0.561    0.020 0.101  0.198 0.93400     stable`\
`#>  M3 -- M4      18        0.492    0.006 0.068  0.083 0.93400     stable`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``cilp_bp``, type ``=`` ``"matrix"``)`\
`}`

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

\
`dec_brca`` ``<-`` `[`block_decoherence`](https://diogro.github.io/gensbm/reference/block_decoherence.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  formula ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` ``"sample_typetumor"``,`\
`  strata ``=`` ``"sample_type"`\
`)`\
`dec_brca`\
`#> <gensbm_decoherence: 4 blocks (contrast = sample_typetumor, mean shift = -0.020)>`\
`#>   Status: 1 decoherent, 0 hypercoherent, 3 mixed, 0 stable`\
`#>  module size assort blk_est blk_padj wk_ed st_ed     status`\
`#>      M1   33   0.33  -0.117    0.259     4     2      mixed`\
`#>      M3   43   0.46   0.104    0.270     1     6      mixed`\
`#>      M4   33   0.42  -0.088    0.314     2     0 decoherent`\
`#>      M2   41   0.15   0.020    0.843     1     2      mixed`\
\
`cilp_age`` ``<-`` `[`fit_cilp`](https://diogro.github.io/gensbm/reference/fit_cilp.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  formula ``=`` ``~`` ``age`` ``+`` ``sample_type`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` ``"age"``,`\
`  strata ``=`` ``"sample_type"``,`\
`  scope ``=`` ``"blocks"`\
`)`\
`cilp_age`\
`#> <gensbm_cilp (scope = blocks, contrast = age, SE = HC3, strata=sample_type): 4 tested features>`\
`#>   Shifts (padj <= 0.05): 0 decoherent (-), 0 hypercoherent (+), 4 stable`\
`#>  id size n_pairs mean_product estimate    se   stat  padj direction`\
`#>  M4   33      56        0.532    0.004 0.002  1.612 0.435    stable`\
`#>  M1   33      41        0.400    0.000 0.002  0.082 0.954    stable`\
`#>  M3   43      52        0.657    0.000 0.002 -0.077 0.954    stable`\
`#>  M2   41      23        0.561    0.000 0.003 -0.058 0.954    stable`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``dec_brca``, type ``=`` ``"blocks"``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-blocks-1.png)

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``dec_brca``, type ``=`` ``"edges"``, top_n ``=`` ``12L``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-edges-1.png)

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``dec_brca``$``cilp_blocks``, type ``=`` ``"trajectory"``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-traj-1.png)

\
[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``dec_brca``, type ``=`` ``"hierarchy"``, label_top ``=`` ``12L``)`

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-hier-1.png)

### Reference

Lea, A., Subramaniam, M., Ko, A., Lehtimäki, T., Raitoharju, E.,
Kähönen, M., Seppälä, I., Mononen, N., Raitakari, O. T., Ala-Korpela,
M., Pajukanta, P., & Ayroles, J. F. (2019). Genetic and environmental
perturbations lead to regulatory decoherence. *eLife*, 8:e40538.
<https://doi.org/10.7554/eLife.40538>
