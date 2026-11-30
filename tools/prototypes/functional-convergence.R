# Convergence of the functional modules on paired TCGA cohorts (ROADMAP,
# "Current state"). Fits the layered model to the paired tumour and normal
# samples of one cohort (1000 most variable genes, tissue source site
# projected out) and saves, per chain, the labels of every kept sweep at
# every level, the trace and the log-probability trace. Summarize several
# outputs with functional-convergence-summary.R.
#
# Needs the raw recount3 cache: <EXPCOVAR_CACHE_DIR>/raw/<cohort>.rds, a list
# with `counts` and `metadata`.
# Usage: Rscript functional-convergence.R <cohort> <sweeps> <chains> <levels> <out.rds>
# 16 chains of 2000 sweeps on 1000 genes take about 10 minutes on 16 cores.
args <- commandArgs(TRUE)
id <- args[1]; n_sweeps <- as.integer(args[2]); nch <- as.integer(args[3]); n_levels <- as.integer(args[4]); out <- args[5]
res <- tryCatch({
  suppressMessages(library(gensbm))
  raw <- readRDS(file.path(Sys.getenv("EXPCOVAR_CACHE_DIR"), "raw", paste0(id, ".rds")))
  counts <- raw$counts; md <- raw$metadata
  if (!identical(rownames(md), colnames(counts))) {
    if (!is.null(md$external_id) && identical(as.character(md$external_id), colnames(counts))) rownames(md) <- md$external_id
    else stop("metadata rows do not match count columns")
  }
  type <- md$tcga.gdc_cases.samples.sample_type
  donor <- md$tcga.gdc_cases.submitter_id
  tum <- which(type == "Primary Tumor"); nor <- which(type == "Solid Tissue Normal")
  tum <- tum[!duplicated(donor[tum])]; nor <- nor[!duplicated(donor[nor])]
  both <- sort(intersect(donor[tum], donor[nor]))
  tum <- tum[match(both, donor[tum])]; nor <- nor[match(both, donor[nor])]
  # gene choice uses every pair, so it is the same for full fits and halves
  cnt <- counts[, c(nor, tum)]
  cpm <- t(t(cnt) / colSums(cnt)) * 1e6
  keep <- rowMeans(cpm > 1) >= 0.5
  lc <- log2(cpm[keep, ] + 1)
  cond_all <- rep(c("normal", "tumor"), each = length(both))
  v <- (apply(lc[, cond_all == "normal"], 1, var) + apply(lc[, cond_all == "tumor"], 1, var)) / 2
  G <- as.integer(Sys.getenv("N_GENES", "1000"))
  lc <- lc[order(-v)[seq_len(min(G, nrow(lc)))], ]
  site_all <- as.character(md$tcga.gdc_cases.tissue_source_site.code[nor])
  use <- seq_along(both)
  site <- site_all[use]
  tb <- table(site); small <- names(tb)[tb < 4]
  site[site %in% small] <- "other"
  if (sum(site == "other") > 0 && sum(site == "other") < 3) site[site == "other"] <- names(which.max(table(site[site != "other"])))
  idx <- c(use, length(both) + use)
  expr <- lc[, idx]
  colnames(expr) <- paste0(rep(c("N_", "T_"), each = length(use)), both[use])
  cd <- data.frame(condition = factor(cond_all[idx]), site = factor(c(site, site)), row.names = colnames(expr))
  design <- if (nlevels(cd$site) > 1) ~ site else NULL
  set.seed(1L)
  tm <- system.time(fit <- fit_layered_functional_modules(
    expr, condition = "condition", col_data = cd, design = design, levels = n_levels,
    chains = nch, sweeps = n_sweeps, burnin = 0, thin = 20, cores = nch,
    independent = FALSE, keep_posterior = TRUE, keep_residuals = FALSE))
  post <- fit$posterior
  list(id = id, n_pairs = length(use), elapsed = unname(tm["elapsed"]),
       labels_all = lapply(post$chains, function(ch) vapply(ch$samples, function(m) m, matrix(0L, nrow(expr), n_levels))),
       trace = lapply(post$chains, `[[`, "trace"), log_prob = lapply(post$chains, `[[`, "log_prob"),
       chain_diagnostics = fit$chain_diagnostics, summary = fit$summary, genes = fit$genes,
       versions = c(as.character(packageVersion("gensbm")), as.character(packageVersion("rgraphtool"))))
}, error = function(e) list(id = id, error = conditionMessage(e)))
saveRDS(res, out)
