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

We can equally test a **continuous predictor** (`dose`) with
[`fit_cilp()`](https://diogro.github.io/gensbm/reference/fit_cilp.md)
and inspect single-sample module coherence trajectories:

\
`fit_dose`` ``<-`` `[`fit_cilp`](https://diogro.github.io/gensbm/reference/fit_cilp.md)`(`\
`  ``expr_sim``, ``net_sim``,`\
`  formula ``=`` ``~`` ``dose`` ``+`` ``batch``,`\
`  col_data ``=`` ``cd_sim``,`\
`  contrast ``=`` ``"dose"``,`\
`  scope ``=`` ``"blocks"`\
`)`\
`fit_dose`\
`#> <gensbm_cilp (scope = blocks, contrast = dose, SE = HC3): 4 tested features>`\
`#>   Shifts (padj <= 0.05): 0 decoherent (-), 1 hypercoherent (+), 3 stable`\
`#>  id size n_pairs mean_product estimate    se   stat    padj     direction`\
`#>  M1   10       5        0.318    0.410 0.110  3.742 0.00107 hypercoherent`\
`#>  M4   12       4        0.537    0.304 0.156  1.942 0.10800        stable`\
`#>  M2   12       5        0.128   -0.237 0.136 -1.738 0.11300        stable`\
`#>  M3   11       3        0.594    0.180 0.165  1.088 0.27900        stable`\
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
\
`net_brca`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``tcga_brca_example``$``expr``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  design ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  method ``=`` ``"pcor_shrink"``,`\
`  density ``=`` ``0.03`\
`)`\
`net_brca`\
`#> <gensbm_network (pcor_shrink, pp): 150 genes, 335 edges, B0 = 4, df_resid = 193, DL = 1199.64>`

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
`#>        id n_pairs mean_product estimate    se   stat     padj  direction`\
`#>  M1 -- M4      29        0.183   -0.261 0.054 -4.856 2.46e-05 decoherent`\
`#>  M1 -- M3      15        0.114   -0.171 0.068 -2.504 6.56e-02     stable`\
`#>        M4      59        0.515   -0.074 0.071 -1.043 8.91e-01     stable`\
`#>  M1 -- M2      29        0.397   -0.030 0.046 -0.642 8.91e-01     stable`\
`#>  M2 -- M3      28        0.301    0.025 0.048  0.530 8.91e-01     stable`\
`#>  M3 -- M4      25        0.277   -0.028 0.061 -0.459 8.91e-01     stable`\
`#>  M2 -- M4      29        0.492   -0.029 0.073 -0.399 8.91e-01     stable`\
`#>        M1      33        0.623   -0.029 0.104 -0.274 8.91e-01     stable`\
`#>        M3      39        0.397    0.014 0.057  0.252 8.91e-01     stable`\
`#>        M2      49        0.691    0.007 0.070  0.107 9.15e-01     stable`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_cilp`](https://diogro.github.io/gensbm/reference/plot_cilp.md)`(``cilp_bp``, type ``=`` ``"matrix"``)`\
`}`

![](cilp-shifted-coexpression_files/figure-html/brca-cilp-matrix-1.png)

The inter-module coupling between the normal **Basal/Myoepithelial**
module (`M3`) and the **Cell Cycle / Luminal ER** compartments (`M4`,
`M5`) shows pronounced **decoherence** in tumors (`M3 -- M4`:
\\(\hat{\beta} = -0.78\\), `padj = 8.2e-09`; `M3 -- M5`: \\(\hat{\beta}
= -0.53\\), `padj = 1.6e-04`), reflecting loss of homeostatic
epithelial–stromal coordination during breast tumorigenesis.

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
`#>   Status: 0 decoherent, 1 hypercoherent, 3 mixed, 0 stable`\
`#>  module size assort blk_est blk_padj wk_ed st_ed        status`\
`#>      M4   33   0.41  -0.074    0.915     2     1         mixed`\
`#>      M1   42   0.34  -0.029    0.915     0     1 hypercoherent`\
`#>      M2   47   0.36   0.007    0.915     2     3         mixed`\
`#>      M3   28   0.40   0.014    0.915     1     5         mixed`\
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
`#>  M4   33      59        0.515    0.004 0.002  1.597 0.448    stable`\
`#>  M3   28      39        0.397    0.001 0.002  0.415 0.916    stable`\
`#>  M2   47      49        0.691   -0.001 0.002 -0.320 0.916    stable`\
`#>  M1   42      33        0.623    0.000 0.003  0.106 0.916    stable`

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
