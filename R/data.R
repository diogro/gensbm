#' Synthetic multi-condition RNA-seq benchmark dataset with batch effects
#'
#' A biologically structured synthetic co-expression dataset containing 120 named
#' genes measured across 240 samples (`S001`–`S240`, 120 `control` and 120
#' `treated`) spanning three technical batches (`Batch1`, `Batch2`, `Batch3`),
#' together with five physiological/clinical traits, eight pathway gene sets,
#' planted co-expression module assignments, and six pleiotropic bridge TFs.
#'
#' The 120 genes span five pathways and six bridge transcription factors:
#' - **Module 1 (24 genes)** — *Ribosome & Translation* (`RPL1`–`RPL12`,
#'   `RPS1`–`RPS12`; conserved across conditions; linked to `growth_rate`).
#' - **Module 2 (24 genes)** — *Oxidative Phosphorylation* (`NDUF1`–`NDUF8`,
#'   `COX1`–`COX8`, `ATP5A1`–`ATP5A8`; conserved and weakly coupled to Module 1;
#'   linked to `metabolic_score`).
#' - **Module 3 (24 genes)** — *Cell Cycle & DNA Repair* (`CDK1`–`CDK8`,
#'   `MCM1`–`MCM8`, `RAD51A`–`RAD51H`; conserved; linked to
#'   `proliferation_index`).
#' - **Module 4 (22 genes)** — *Innate Immune Signaling* (`IFIT1`–`IFIT8`,
#'   `ISG1`–`ISG7`, `STAT1A`–`STAT1G`; quiescent in `control`, strongly
#'   activated and hub-rewired in `treated`; linked to `inflammation_score`).
#' - **Module 5 (20 genes)** — *Heat-Shock & Lipid Stress* (`HSP70A`–`HSP70G`,
#'   `HSF1A`–`HSF1G`, `SREBF1`–`SREBF6`; cohesive in `control`, sign-flipped and
#'   coupled to Module 4 in `treated`; linked to `stress_index`).
#' - **Bridge TFs (6 genes)** — `MYC`, `MTOR`, `TP53`, `NFKB1`, `SIRT1`,
#'   `HIF1A`, each bridged across two functional modules.
#'
#' @format A list with 5 elements:
#' \describe{
#'   \item{expr}{Numeric `120 x 240` log-expression matrix (`genes x samples`).}
#'   \item{col_data}{`data.frame` of sample metadata (`sample`, `condition`,
#'     `batch`, `growth_rate`, `metabolic_score`, `proliferation_index`,
#'     `inflammation_score`, `stress_index`).}
#'   \item{gene_sets}{Named list of 8 pathway gene sets
#'     (`Ribosome_Biogenesis`, `Oxidative_Phosphorylation`,
#'     `Cell_Cycle_Checkpoints`, `Interferon_Signaling`, `Heat_Shock_Response`,
#'     `Master_Regulators`, `Housekeeping_Control`, `Random_Background`).}
#'   \item{true_blocks}{Integer vector of length 120 giving primary planted
#'     module assignments (`1`–`5`).}
#'   \item{bridge_genes}{Character vector of the 6 pleiotropic bridge TFs.}
#' }
#' @usage data(example_expression)
#' @source Simulated from sparse degree-normalized Gaussian Markov random field
#'   precision matrices paired with latent module factors matching `gensbm`
#'   vignette workflows.
"example_expression"
