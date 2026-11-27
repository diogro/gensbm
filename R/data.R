#' Synthetic multi-condition RNA-seq expression dataset with batch effects
#'
#' A lightweight synthetic benchmark dataset containing 60 genes (`G01`–`G60`)
#' measured across 60 samples (`S01`–`S60`) spanning two experimental conditions
#' (`control`, `treated`) and two nuisance technical batches (`B1`, `B2`),
#' together with ground-truth co-expression module assignments and gene sets.
#'
#' Module 1 (`G01`–`G20`, linked to `trait`) and Module 2 (`G21`–`G40`) are
#' conserved across conditions, whereas Module 3 (`G41`–`G60`) undergoes
#' condition-specific co-expression rewiring in `"treated"` samples alongside a
#' technical batch shift across all genes.
#'
#' @format A list with 4 elements:
#' \describe{
#'   \item{expr}{Numeric `60 x 60` expression matrix (`genes x samples`).}
#'   \item{col_data}{`data.frame` of sample metadata (`sample`, `condition`,
#'     `batch`, `trait`).}
#'   \item{gene_sets}{Named list of 6 pathway gene sets (`Pathway_M1`,
#'     `Pathway_M2`, `Pathway_M3`, `Pathway_Core`, `Pathway_Noise1`,
#'     `Pathway_Noise2`).}
#'   \item{true_blocks}{Integer vector of length 60 giving the planted module IDs
#'     (`1`, `2`, `3`).}
#' }
#' @usage data(example_expression)
#' @source Simulated from Gaussian Markov random field precision matrices
#'   matching `gensbm` vignette workflows.
"example_expression"
