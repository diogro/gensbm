# Checks of the nested block-factor sampler (tools/prototypes/
# nested-block-factor.R) on the calibration simulators: recovery per level,
# false structure on noise, and agreement between independent chains.
# Usage: Rscript tools/prototypes/nested-block-factor-check.R [scenarios] [chains] [sweeps] [cores] [out.csv]
args <- commandArgs(trailingOnly = TRUE)
want <- if (length(args) >= 1L) strsplit(args[1L], ",")[[1L]] else "all"
chains <- if (length(args) >= 2L) as.integer(args[2L]) else 2L
sweeps <- if (length(args) >= 3L) as.integer(args[3L]) else 60L
cores <- if (length(args) >= 4L) as.integer(args[4L]) else 1L
out <- if (length(args) >= 5L) args[5L] else NA_character_
.here <- local({ fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1L]))) else "tools/prototypes" })
source(file.path(.here, "..", "calibration", "lib-networks.R"))
source(file.path(.here, "nested-block-factor.R"))
options(width = 200)
std <- function(X) {                       # intercept projected out, rows to ||z||^2 = df
  Q <- qr.Q(qr(cbind(1, diag(ncol(X)))))[, -1L, drop = FALSE]
  Z <- X %*% Q
  Z / sqrt(rowSums(Z^2) / ncol(Z))
}
sc <- list(
  nested = function() sim_nested_factor(400L, M = 200L),
  nested_flip = function() sim_nested_factor(400L, M = 200L, flip = TRUE),
  nested_weak = function() sim_nested_factor(400L, M = 200L, a_range = c(0.3, 0.5)),
  bf_assortative = function() sim_block_factor(200L, M = 200L),
  bf_disassortative = function() sim_block_factor(200L, M = 200L, theta = "disassortative"),
  bf_core_periphery = function() sim_block_factor(200L, M = 200L, theta = "core_periphery"),
  bf_global = function() sim_block_factor(200L, M = 200L, global = 0.6),
  bf_overlap = function() sim_block_factor(200L, M = 200L, overlap = 0.3),
  bf_t4 = function() sim_block_factor(200L, M = 200L, nu = 4),
  gradient = function() sim_gradient(200L, M = 200L),
  dense5 = function() sim_dense_factor(400L, M = 200L, K = 5L),
  noise_df10 = function() sim_noise(200L, df = 10L),
  noise_df50 = function() sim_noise(200L, df = 50L),
  noise_df200 = function() sim_noise(200L, df = 200L))
if (!identical(want, "all")) sc <- sc[want]
run <- function(nm) {
  set.seed(match(nm, names(sc)) + 10L)
  sim <- sc[[nm]]()
  Z <- std(sim$X)
  t0 <- proc.time()[[3]]
  chs <- lapply(seq_len(chains), function(k) {
    set.seed(1000L * k + 7L)
    nbf_chain(Z, blocks = NULL, L = 3L, sweeps = sweeps, burnin = sweeps, thin = 5L)
  })
  secs <- proc.time()[[3]] - t0
  fin <- lapply(chs, function(ch) ch$samples[[length(ch$samples)]])
  tr <- do.call(rbind, lapply(chs, function(ch) colMeans(ch$trace[ch$trace[, "sweep"] > sweeps, , drop = FALSE])))
  nmi_t <- function(h, truth) if (is.null(truth)) NA else mean(vapply(fin, function(f) partition_nmi(f[[h]], truth), 0))
  btw <- function(h) if (chains < 2L) NA else partition_nmi(fin[[1L]][[h]], fin[[2L]][[h]])
  within <- mean(vapply(chs, function(ch) { s <- ch$samples; mean(vapply(s, function(x) {
    v <- partition_nmi(x[[1L]], s[[length(s)]][[1L]]); if (is.na(v)) 1 else v }, 0)) }, 0))
  data.frame(scenario = nm, N = nrow(Z), df = ncol(Z),
             B1 = round(mean(tr[, "B1"]), 1), groups2 = round(mean(tr[, "groups2"]), 1),
             genes_grouped = round(mean(tr[, "genes_grouped"]) / nrow(Z), 3),
             B2 = round(mean(tr[, "B2"]), 1), R1 = round(mean(tr[, "R1"]), 1),
             nmi1_truth = round(nmi_t(1L, sim$truth$blocks), 3),
             nmi2_truth = round(nmi_t(2L, sim$truth$groups), 3),
             nmi1_chains = round(btw(1L), 3), nmi2_chains = round(btw(2L), 3),
             within_nmi1 = round(within, 3), secs = round(secs, 1))
}
res <- do.call(rbind, parallel::mclapply(names(sc), function(nm) tryCatch(run(nm), error = function(e) {
  message(nm, ": ", conditionMessage(e)); NULL }), mc.cores = cores))
print(res, row.names = FALSE)
if (!is.na(out)) write.csv(res, out, row.names = FALSE)
