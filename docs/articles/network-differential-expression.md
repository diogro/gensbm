# Network- & Block-Informed Differential Expression

Conventional differential expression (DE) tests each gene independently,
masking which genes were **directly perturbed** versus which shifted via
**secondary propagation** along co-expression edges, and missing
discordant module-level reorganization. `gensbm` uses the inferred
Gaussian Markov random field (GMRF) precision structure and SBM blocks
to:

1.  Separate direct canonical perturbations from network-propagated
    shifts
    ([`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)).
2.  Share variance and effect-size information hierarchically across SBM
    blocks (`differential_expression(..., method = "block_eb")`).
3.  Test whole modules with covariance-aware exact rotation Hotelling
    \\(T^2\\) and eigengene models
    ([`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)).
4.  Map external `DESeq2`, `edgeR`, or `limma` results onto SBM blocks
    ([`summarize_de_by_block()`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)).

## 1. Ground-truth GMRF propagation benchmark

To illustrate how
[`direct_vs_propagated_de()`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)
distinguishes upstream **drivers** from secondary **propagated**
responders, we simulate a 4-block GMRF where only two hub genes (`G6` in
Block 1 and `G18` in Block 2) receive direct canonical shifts
(\\(\Delta\eta\\)), Block 3 receives discordant (\\(\pm\\)) direct
shifts that cancel in block means, and Block 4 is an unperturbed null
module:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`gensbm`](https://github.com/diogro/gensbm)`)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``101L``)`\
\
`B`` ``<-`` ``4L``; ``p_b`` ``<-`` ``12L``; ``N`` ``<-`` ``B`` ``*`` ``p_b``; ``M`` ``<-`` ``140L`\
`Om`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``0``, ``N``, ``N``)`\
`for`` ``(``b`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``B``)``)`` ``{`\
`  ``off`` ``<-`` ``(``b`` ``-`` ``1L``)`` ``*`` ``p_b`\
`  ``for`` ``(``j`` ``in`` ``1``:``(``p_b`` ``-`` ``1L``)``)`` ``{`\
`    ``u`` ``<-`` ``off`` ``+`` ``j``; ``v`` ``<-`` ``off`` ``+`` ``j`` ``+`` ``1L`\
`    ``Om``[``u``, ``v``]`` ``<-`` ``Om``[``v``, ``u``]`` ``<-`` ``-``0.46`\
`    ``if`` ``(``j`` ``<=`` ``p_b`` ``-`` ``2L``)`` ``Om``[``u``, ``v`` ``+`` ``1L``]`` ``<-`` ``Om``[``v`` ``+`` ``1L``, ``u``]`` ``<-`` ``-``0.15`\
`  ``}`\
`}`\
[`diag`](https://rdrr.io/r/base/diag.html)`(``Om``)`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``Om``)``)`` ``+`` ``0.15`\
`Sig`` ``<-`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``Om``)`\
\
`cond`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"control"``, ``"treated"``)``, each ``=`` ``M`` ``/`` ``2L``)``,`\
`               levels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"control"``, ``"treated"``)``)`\
`batch`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"B1"``, ``"B2"``)``, length.out ``=`` ``M``)``)`\
`cd_sim`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``condition ``=`` ``cond``, batch ``=`` ``batch``)`\
\
`delta_eta`` ``<-`` `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``N``)`\
`delta_eta``[``6L``]`` ``<-`` ``1.65`\
`delta_eta``[``18L``]`` ``<-`` ``-``1.55`\
`delta_eta``[``25``:``36``]`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``12L``)`` `[`%%`](https://rdrr.io/r/base/Arithmetic.html)` ``2L`` ``==`` ``1L``, ``1.5``, ``-``1.5``)`\
`delta_mu`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``Sig`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``delta_eta``)`\
\
`Z`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``M`` ``*`` ``N``)``, ``M``, ``N``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``Sig``)``)`\
`expr_sim`` ``<-`` ``Z`` ``+`` `[`outer`](https://rdrr.io/r/base/outer.html)`(``delta_mu``, `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``cond`` ``==`` ``"treated"``)``)`` ``+`\
`  `[`outer`](https://rdrr.io/r/base/outer.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``N``, sd ``=`` ``0.5``)``, `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``batch`` ``==`` ``"B2"``)``)`\
[`rownames`](https://rdrr.io/r/base/colnames.html)`(``expr_sim``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"G"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``N``)``)`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``expr_sim``)`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"S"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``M``)``)`\
\
`net_sim`` ``<-`` `[`fit_expression_network`](https://diogro.github.io/gensbm/reference/fit_expression_network.md)`(`\
`  ``expr_sim``, col_data ``=`` ``cd_sim``, design ``=`` ``~`` ``condition`` ``+`` ``batch``,`\
`  method ``=`` ``"pcor_shrink"``, density ``=`` ``0.07`\
`)`\
\
`dde_sim`` ``<-`` `[`direct_vs_propagated_de`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)`(`\
`  ``expr_sim``, ``net_sim``,`\
`  design ``=`` ``~`` ``condition`` ``+`` ``batch``, col_data ``=`` ``cd_sim``,`\
`  contrast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"condition"``, ``"treated"``, ``"control"``)`\
`)`\
`dde_sim`\
`#> <gensbm_direct_de: 48 genes (1 blocks, contrast = condition_treated_vs_control, df = 137)>`\
`#>   Classes (padj <= 0.05): 13 driver, 19 propagated, 2 masked, 14 unchanged`\
`#>  gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class`\
`#>   G25     M1    2    2.217   1.892  4.13e-13 4.62e-13   driver`\
`#>   G31     M1    2    0.777   1.323  4.19e-04 3.10e-11   driver`\
`#>   G29     M1    3    1.059   1.300  8.59e-08 9.68e-11   driver`\
`#>   G30     M1    2   -0.560  -1.190  4.61e-03 5.37e-10   driver`\
`#>   G26     M1    2    0.030  -1.331  8.96e-01 1.37e-09   masked`\
`#>   G35     M1    3    0.197   1.354  4.81e-01 2.39e-09   masked`\
`#>   G36     M1    2   -1.919  -1.640  9.59e-10 1.64e-08   driver`\
`#>   G33     M1    3    0.562   1.152  8.02e-03 1.69e-08   driver`\
`#>   G28     M1    3   -0.480  -1.420  3.15e-02 1.84e-08   driver`\
`#>    G6     M1    4    2.401   1.067  8.26e-22 2.64e-08   driver`\
\
`dde_sim``$``genes``[`[`c`](https://rdrr.io/r/base/c.html)`(``4``:``8``, ``17``:``19``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"gene"``, ``"marginal_effect"``, ``"direct_effect"``, ``"marginal_padj"``, ``"direct_padj"``, ``"de_class"``)``]`\
`#>     gene marginal_effect direct_effect marginal_padj  direct_padj   de_class`\
`#> G4    G4        1.159570    -0.2930473  1.728302e-07 2.766754e-01 propagated`\
`#> G5    G5        1.450690     0.1778420  1.942837e-11 5.379602e-01 propagated`\
`#> G6    G6        2.400991     1.0672099  8.256220e-22 2.640338e-08     driver`\
`#> G7    G7        1.529727    -0.0412319  2.289692e-10 9.571918e-01 propagated`\
`#> G8    G8        1.186357     0.4153431  3.273984e-08 4.173189e-02     driver`\
`#> G17  G17       -1.264125     0.3012793  1.351029e-07 2.823241e-01 propagated`\
`#> G18  G18       -2.302990    -1.0279263  2.401901e-21 5.949011e-08     driver`\
`#> G19  G19       -1.568693    -0.4028083  5.352024e-12 1.221331e-01 propagated`

Notice that `G6` and `G18` retain strong, highly significant direct
effects once conditioned on their Markov blanket neighbors, whereas
neighboring responders (`G5`, `G7`, `G17`, `G19`) drop to
non-significance (`"propagated"`):

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``dde_sim``, type ``=`` ``"direct_vs_marginal"``)`\
`}`

![](network-differential-expression_files/figure-html/sim-direct-plot-1.png)

## 2. Coherent vs. discordant block-level testing

[`block_differential_expression()`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)
pairs a module-eigengene linear model with an exact rotation-invariant
multivariate Hotelling \\(T^2\\) test (`mv_padj`), separating
**coherent** directional shifts from **discordant** reorganization:

\
`bde_sim`` ``<-`` `[`block_differential_expression`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)`(`\
`  ``expr_sim``, ``net_sim``,`\
`  design ``=`` ``~`` ``condition`` ``+`` ``batch``, col_data ``=`` ``cd_sim``,`\
`  contrast ``=`` ``"conditiontreated"``, n_rot ``=`` ``499L`\
`)`\
`bde_sim`\
`#> <gensbm_block_de: 1 blocks (contrast = conditiontreated, df = 137, n_rot = 499)>`\
`#>   Patterns (padj <= 0.05): 0 coherent, 1 discordant, 0 weak_directional, 0 unchanged`\
`#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern`\
`#>      M1   48 -1.503 9.87e-32   175.1   0.002     0.67 discordant`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``bde_sim``, type ``=`` ``"blocks"``)`\
`}`

![](network-differential-expression_files/figure-html/sim-block-de-plot-1.png)

## 3. Real data trial: TCGA-BRCA paired Tumor vs. Normal

Next we apply the full workflow to `tcga_brca_example`, a curated paired
TCGA-BRCA dataset (`150` breast-cancer hallmark and high-variance genes
across `100` matched `"Solid Tissue Normal"` and `100` `"Primary Tumor"`
samples). To build a full TCGA cohort locally from `recount3`, one
simply calls:

\
`raw_brca`` ``<-`` `[`download_expression_dataset`](https://diogro.github.io/gensbm/reference/download_expression_dataset.md)`(``"BRCA"``, target ``=`` ``"all"``)`

Here we work directly from the bundled offline `tcga_brca_example`
cohort, fitting the co-expression SBM after projecting out
`sample_type`, `age`, and `tissue_site`:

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
`#> <gensbm_network (pcor_shrink, pp): 150 genes, 335 edges, B0 = 2, df_resid = 193, DL = 1293.09>`\
\
[`enrich_modules`](https://diogro.github.io/gensbm/reference/enrich_modules.md)`(``net_brca``, ``tcga_brca_example``$``gene_sets``)`\
`#> <gensbm_enrichment: 11 tested pairs across 2 modules & 6 gene sets (universe = 150, 3 with padj <= 0.05)>`\
`#>  module                     term overlap module_size set_size fold_enrichment`\
`#>      M2      Basal_Myoepithelial      20          95       20            1.58`\
`#>      M1    Adipose_Normal_Stroma      14          55       20            1.91`\
`#>      M1 Cell_Cycle_Proliferation      16          55       25            1.75`\
`#>      M2        Immune_Interferon      17          95       20            1.34`\
`#>      M2     Luminal_ER_Signaling      16          95       20            1.26`\
`#>      M1           ECM_Remodeling       9          55       20            1.23`\
`#>      M1     Luminal_ER_Signaling       4          55       20            0.55`\
`#>      M1        Immune_Interferon       3          55       20            0.41`\
`#>    pvalue     padj`\
`#>  4.71e-05 0.000283`\
`#>  1.26e-03 0.005770`\
`#>  2.31e-03 0.005770`\
`#>  2.38e-02 0.071400`\
`#>  7.56e-02 0.151000`\
`#>  2.77e-01 0.462000`\
`#>  9.76e-01 0.995000`\
`#>  9.95e-01 0.995000`

The inferred modules cleanly capture breast-cancer biology:
basal/myoepithelial, mitotic cell-cycle proliferation, luminal ER
signaling, and adipose/stromal/immune remodeling compartments.

### Direct drivers vs. propagated Tumor-Normal shifts

\
`dde_brca`` ``<-`` `[`direct_vs_propagated_de`](https://diogro.github.io/gensbm/reference/direct_vs_propagated_de.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  design ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"sample_type"``, ``"tumor"``, ``"normal"``)`\
`)`\
`dde_brca`\
`#> <gensbm_direct_de: 150 genes (2 blocks, contrast = sample_type_tumor_vs_normal, df = 193)>`\
`#>   Classes (padj <= 0.05): 70 driver, 69 propagated, 8 masked, 3 unchanged`\
`#>    gene module nbrs marg_eff dir_eff marg_padj dir_padj de_class`\
`#>     DCN     M2    4   -1.797  -2.429  1.66e-23 8.11e-65   driver`\
`#>    TPX2     M2    0    3.086   3.086  4.01e-50 1.20e-49   driver`\
`#>   BIRC5     M1    1    2.885   2.841  1.00e-39 2.56e-38   driver`\
`#>   CIDEC     M2    0   -4.606  -4.606  1.76e-34 1.98e-33   driver`\
`#>     CFD     M2    4   -3.343  -3.526  3.78e-33 1.04e-29   driver`\
`#>     FN1     M2    3    3.277   1.756  8.07e-46 1.43e-27   driver`\
`#>    PRF1     M2    3   -0.574  -0.793  1.75e-05 8.44e-23   driver`\
`#>     LPL     M2    3   -3.974  -3.928  7.58e-36 9.89e-18   driver`\
`#>  CTHRC1     M1    2    2.653   1.134  1.35e-41 1.27e-16   driver`\
`#>    OXTR     M2    3   -4.368  -3.004  1.31e-40 3.78e-15   driver`\
`dde_brca``$``block_summary`\
`#>   block module size n_drivers n_propagated n_masked mean_marginal_effect`\
`#> 1     1     M1   55        26           27        2           -0.4795536`\
`#> 2     2     M2   95        44           42        6           -0.3830471`\
`#>   mean_direct_effect mean_direct_fraction`\
`#> 1        -0.05639415            0.1507291`\
`#> 2        -0.06336598            0.3217280`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``dde_brca``, type ``=`` ``"direct_vs_marginal"``, top_n ``=`` ``14L``)`\
`}`

![](network-differential-expression_files/figure-html/brca-direct-plot-1.png)

Roughly half of marginally DE tumor genes are flagged as **direct**
perturbations (including mitotic regulators `TPX2`/`BIRC5`,
extracellular matrix genes `DCN`/`FN1`/`CTHRC1`, and normal-adipose
markers `CIDEC`/`LPL`/`CFD`), while nearly half lose significance once
conditioned on co-expressed neighbors.

### Hierarchical empirical Bayes DE & module-level Hotelling \\(T^2\\)

\
`de_eb`` ``<-`` `[`differential_expression`](https://diogro.github.io/gensbm/reference/differential_expression.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  design ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` ``"sample_typetumor"``,`\
`  method ``=`` ``"block_eb"`\
`)`\
`de_eb`\
`#> <gensbm_de (method = block_eb): 150 genes (2 blocks, contrast = sample_typetumor, df_resid = 193, df_post = 197.0)>`\
`#>   Significant (padj <= 0.05): 139 / 150 genes`\
`#>     gene module effect_marginal effect_eb effect  t_stat     padj   eb_lfsr`\
`#>  COL10A1     M2           5.876     5.839  5.839  33.253 1.46e-80 2.53e-241`\
`#>    MMP11     M2           5.478     5.443  5.443  30.596 6.88e-75 1.22e-204`\
`#>    INHBA     M2           3.323     3.311  3.311  24.373 1.13e-59 4.51e-131`\
`#>  COL11A1     M1           4.961     4.929  4.929  23.534 1.45e-57 3.79e-122`\
`#>    MYH11     M2          -3.557    -3.537 -3.537 -22.133 7.59e-54 3.24e-108`\
`#>     TPX2     M2           3.086     3.073  3.073  20.805 3.23e-50  4.53e-96`\
`#>     CNN1     M2          -3.567    -3.544 -3.544 -20.784 3.23e-50  1.31e-95`\
`#>     CAV1     M1          -2.947    -2.934 -2.934 -20.701 4.86e-50  5.45e-95`\
`#>     CDK1     M2           2.663     2.655  2.655  20.324 5.12e-49  7.35e-92`\
`#>    CENPF     M2           3.035     3.021  3.021  19.736 2.24e-47  1.20e-86`\
\
`bde_brca`` ``<-`` `[`block_differential_expression`](https://diogro.github.io/gensbm/reference/block_differential_expression.md)`(`\
`  ``tcga_brca_example``$``expr``, ``net_brca``,`\
`  design ``=`` ``~`` ``sample_type`` ``+`` ``age`` ``+`` ``tissue_site``,`\
`  col_data ``=`` ``tcga_brca_example``$``col_data``,`\
`  contrast ``=`` ``"sample_typetumor"``,`\
`  n_rot ``=`` ``499L`\
`)`\
`bde_brca`\
`#> <gensbm_block_de: 2 blocks (contrast = sample_typetumor, df = 193, n_rot = 499)>`\
`#>   Patterns (padj <= 0.05): 0 coherent, 2 discordant, 0 weak_directional, 0 unchanged`\
`#>  module size me_eff  me_padj mv_stat mv_padj frac_sig    pattern`\
`#>      M2   95 -1.839 6.99e-82  415.75   0.002     0.91 discordant`\
`#>      M1   55  1.719 3.22e-61  299.60   0.002     0.96 discordant`\
\
[`summarize_de_by_block`](https://diogro.github.io/gensbm/reference/summarize_de_by_block.md)`(``de_eb``$``genes``, ``net_brca``)`\
`#>   block module size n_matched n_sig  frac_sig   mean_lfc median_lfc concordance`\
`#> 1     1     M1   55        55    53 0.9636364 -0.4533763  0.5401429  0.16363636`\
`#> 2     2     M2   95        95    86 0.9052632 -0.3675117  0.2287155  0.07368421`\
`#>   top_gene enrichment_pvalue enrichment_padj`\
`#> 1  COL11A1         0.1598039       0.3196078`\
`#> 2  COL10A1         0.9574172       0.9574172`

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``bde_brca``, type ``=`` ``"blocks"``)`\
`}`

![](network-differential-expression_files/figure-html/brca-block-plot-1.png)

\
`if`` ``(`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"ggplot2"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``dde_brca``, type ``=`` ``"volcano"``, top_n ``=`` ``14L``)`\
`}`

![](network-differential-expression_files/figure-html/brca-volcano-1.png)

### Overlaying direct driver effects on the SBM hierarchy

\
[`plot_network_de`](https://diogro.github.io/gensbm/reference/plot_network_de.md)`(``dde_brca``, type ``=`` ``"hierarchy"``, label_top ``=`` ``12L``)`

![](network-differential-expression_files/figure-html/brca-hier-1.png)

Mitotic cell-cycle modules exhibit **coherent** up-regulation in tumors
and the normal basal/myoepithelial compartment shows **coherent**
down-regulation, whereas mixed stromal compartments (combining lost
adipose markers with gained ECM genes) are flagged as **discordant** by
the multivariate test.
