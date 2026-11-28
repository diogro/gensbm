# Calibration harness for network estimators (ROADMAP milestone 10, phase A).
#
# Fits every estimator to every simulated scenario (tools/calibration/
# lib-networks.R) and writes one row per fit plus an acceptance table per
# scenario x estimator. Later phases (the block-factor prototype, mdl_cov
# changes) are judged on these same tables.
#
# Usage:
#   Rscript tools/calibration/calib-network-harness.R [--reps=2] [--N=200]
#       [--estimators=pcor_shrink,mdl_cov,shrink_cov] [--scenarios=all|a,b]
#       [--posterior] [--cores=1] [--out=FILE.csv]
#
# Acceptance reading:
#   noise_*          is_modular must be FALSE (false structure)
#   ggm_*, combined  edge precision / recall against the true precision
#   block_factor_*,  nmi against the planted blocks; with --posterior,
#   combined         robust modules across posterior modes
#   gradient         no true blocks: any modular call is a tiling of a
#                    continuum (report, do not count as recovery)
suppressMessages(pkgload::load_all(quiet = TRUE))
.here <- local({
  fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1L]))) else "tools/calibration"
})
source(file.path(.here, "lib-networks.R"))
options(width = 220)

argv <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "(=|$)"), argv, value = TRUE)
  if (!length(hit)) return(default)
  if (!grepl("=", hit[1L])) return(TRUE)
  sub(paste0("^--", name, "="), "", hit[1L])
}
reps <- as.integer(opt("reps", 2L))
N <- as.integer(opt("N", 200L))
estimators <- strsplit(opt("estimators", "pcor_shrink,mdl_cov,shrink_cov"), ",")[[1L]]
want <- opt("scenarios", "all")
use_post <- isTRUE(opt("posterior", FALSE))
cores <- as.integer(opt("cores", 1L))
out_file <- opt("out", NA_character_)

scenarios <- list(
  ggm_sbm_M100 = function() sim_ggm_sbm(N, M = 100L),
  ggm_sbm_M400 = function() sim_ggm_sbm(N, M = 400L),
  ggm_sbm_M400_t4 = function() sim_ggm_sbm(N, M = 400L, nu = 4),
  bf_assortative = function() sim_block_factor(N, M = 200L, theta = "assortative"),
  bf_disassortative = function() sim_block_factor(N, M = 200L, theta = "disassortative"),
  bf_core_periphery = function() sim_block_factor(N, M = 200L, theta = "core_periphery"),
  bf_global = function() sim_block_factor(N, M = 200L, global = 0.6),
  bf_overlap = function() sim_block_factor(N, M = 200L, overlap = 0.3),
  bf_assortative_t4 = function() sim_block_factor(N, M = 200L, nu = 4),
  combined_M400 = function() sim_combined(N, M = 400L),
  gradient = function() sim_gradient(N, M = 200L),
  noise_df10 = function() sim_noise(N, df = 10L),
  noise_df50 = function() sim_noise(N, df = 50L),
  noise_df200 = function() sim_noise(N, df = 200L)
)
if (!identical(want, "all")) scenarios <- scenarios[strsplit(want, ",")[[1L]]]

fit_one <- function(X, est) {
  args <- list(X, method = est, blocks = "general", nested = TRUE, nruns = 3L, cores = cores)
  if (est == "pcor_shrink") args$density <- 5 / (nrow(X) - 1)
  t0 <- proc.time()[["elapsed"]]
  net <- suppressMessages(suppressWarnings(do.call(fit_expression_network, args)))
  net$.secs <- proc.time()[["elapsed"]] - t0
  net
}

rows <- list()
for (sc in names(scenarios)) for (rp in seq_len(reps)) {
  set.seed(1000L * rp + match(sc, names(scenarios)))
  sim <- scenarios[[sc]]()
  for (est in estimators) {
    net <- tryCatch(fit_one(sim$X, est), error = function(e) {
      message(sprintf("%s / %s failed: %s", sc, est, conditionMessage(e))); NULL })
    if (is.null(net)) next
    er <- edge_recovery(net$edges$from, net$edges$to, sim$truth$edges)
    post <- if (use_post && nrow(net$edges) > 0L && length(unique(net$blocks)) > 1L) {
      tryCatch(suppressMessages(sample_module_posterior(net, nsamples = 40L, thin = 3L, burnin = 30L,
                                                         chains = 4L, cores = cores)),
               error = function(e) NULL)
    } else NULL
    pr <- posterior_robustness(post)
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = sc, rep = rp, estimator = est, N = nrow(sim$X), M = ncol(sim$X),
      df = net$df_resid, edges = nrow(net$edges), B0 = length(unique(net$blocks)),
      is_modular = isTRUE(net$is_modular),
      gain = if (is.null(net$dl_gap_vs_null)) NA_real_ else round(net$dl_gap_vs_null, 1),
      nmi_truth = round(partition_nmi(net$blocks, sim$truth$blocks), 3),
      edge_precision = round(er[["precision"]], 3), edge_recall = round(er[["recall"]], 3),
      post_modes = pr[["post_modes"]], robust_modules = pr[["robust_modules"]],
      robustness_wmean = round(pr[["robustness_wmean"]], 3),
      secs = round(net$.secs, 1), stringsAsFactors = FALSE)
    cat(sprintf("%-20s rep %d %-12s B0=%2d modular=%-5s nmi=%5s edgeP=%5s edgeR=%5s (%.1fs)\n",
                sc, rp, est, rows[[length(rows)]]$B0, rows[[length(rows)]]$is_modular,
                format(rows[[length(rows)]]$nmi_truth), format(rows[[length(rows)]]$edge_precision),
                format(rows[[length(rows)]]$edge_recall), net$.secs))
    flush.console()
  }
}
res <- do.call(rbind, rows)
if (!is.na(out_file)) {
  utils::write.csv(res, out_file, row.names = FALSE)
  cat("Saved:", out_file, "\n")
}

mean_na <- function(x) if (all(is.na(x))) NA_real_ else round(mean(x, na.rm = TRUE), 3)
acc <- stats::aggregate(
  cbind(modular_rate = as.numeric(is_modular), B0 = B0, nmi_truth = nmi_truth,
        edge_precision = edge_precision, edge_recall = edge_recall,
        robust_modules = robust_modules, secs = secs) ~ scenario + estimator,
  res, mean_na, na.action = stats::na.pass)
cat("\n=== Acceptance table (means over replicates) ===\n")
print(acc[order(acc$scenario, acc$estimator), ], row.names = FALSE)
