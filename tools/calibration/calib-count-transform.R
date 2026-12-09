# Calibration of count transforms for network / module estimation.
#
# Counts are simulated as Poisson(depth * exp(eta)) on top of the latent
# Gaussian simulators (lib-networks.R, lib-counts.R), or taken from a real
# count matrix and binomially thinned. Each candidate transform is scored on
# how well the latent correlations, edges and modules are recovered, and on
# how much expression level and sequencing depth leak into the result
# (lib-count-metrics.R).
#
# Usage:
#   Rscript tools/calibration/calib-count-transform.R [--mode=sim|thin]
#       [--reps=3] [--N=300] [--profiles=bulk,pseudobulk]
#       [--scenarios=all|a,b] [--transforms=all|a,b] [--level=cor,net]
#       [--methods=pcor_shrink] [--cores=1] [--background=3000]
#       [--bio_sd=0.3 | lo,hi] [--out=FILE.csv]
#     thin mode only:
#       --counts=FILE.rds (integer genes x samples matrix, or a list with
#       $counts) [--props=0.3,0.1,0.03,0.01] [--top=2000] [--min_mean=10]
#
# Reading the tables:
#   cor level   slope = 1 is no attenuation; slope_lo vs slope_hi shows the
#               dependence on expression level; rmse_null is pure noise.
#   net level   nmi / precision / recall against the planted truth;
#               degree_vs_mean, edge_mean_bias and nmi_mean_bins should sit at
#               their baselines; noise_* scenarios must not be modular.
#   thin mode   agreement of each thinned fit with the full-depth fit of the
#               same transform: a transform is depth-robust when agreement
#               decays slowly and equally in the low and high expression
#               halves.
suppressMessages(pkgload::load_all(quiet = TRUE))
.here <- local({
  fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) dirname(normalizePath(sub("^--file=", "", fa[1L]))) else "tools/calibration"
})
for (f in c("lib-networks.R", "lib-counts.R", "lib-count-metrics.R")) source(file.path(.here, f))
options(width = 250)

argv <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "(=|$)"), argv, value = TRUE)
  if (!length(hit)) return(default)
  if (!grepl("=", hit[1L])) return(TRUE)
  sub(paste0("^--", name, "="), "", hit[1L])
}
csv <- function(x) strsplit(x, ",")[[1L]]
mode <- opt("mode", "sim")
reps <- as.integer(opt("reps", 3L))
N <- as.integer(opt("N", 300L))
profiles <- csv(opt("profiles", "bulk,pseudobulk"))
want_sc <- opt("scenarios", "all")
want_tf <- opt("transforms", "all")
levels_on <- csv(opt("level", "cor,net"))
methods <- csv(opt("methods", "pcor_shrink"))
cores <- as.integer(opt("cores", 1L))
out_file <- opt("out", NA_character_)
n_bg <- as.integer(opt("background", 3000L))
# latent log-scale SD of each gene: one value, or "lo,hi" for a uniform draw
# per gene (real genes differ a lot in biological variability)
bio_sd_rng <- as.numeric(csv(opt("bio_sd", "0.3")))
draw_bio_sd <- function(n) {
  if (length(bio_sd_rng) == 1L) bio_sd_rng else stats::runif(n, bio_sd_rng[1L], bio_sd_rng[2L])
}

# Candidates. `expr` gives a genes x samples matrix (network level and plain
# correlation); `cor` names a count_cor() method (correlation level only,
# for estimators that never produce an expression matrix). Size factors and
# library sizes come from every gene in `counts`; only the rows `idx` are
# transformed and scored. Estimating depth from the scored genes alone lets
# their shared signal into the size factors.
tf <- function(name, ...) {
  args <- list(...)
  function(counts, idx, sf) {
    do.call(count_transforms[[name]], c(list(counts[idx, , drop = FALSE], sf = sf), args))
  }
}
# A transform followed by regression of every gene on log depth: with
# unequal depths the pseudocount makes low counts track depth, which the
# estimators then read as a shared factor.
tf_depth <- function(name, ...) {
  base <- tf(name, ...)
  function(counts, idx, sf) {
    tr <- base(counts, idx, sf)
    X <- cbind(1, log(sf))
    tr$expr <- tr$expr - tr$expr %*% X %*% solve(crossprod(X), t(X)) + rowMeans(tr$expr)
    tr
  }
}
candidates <- list(
  log1p_cpm = list(expr = function(counts, idx, sf) {
    tr <- count_transforms$log1p_cpm(counts)
    tr$expr <- tr$expr[idx, , drop = FALSE]
    tr
  }),
  shifted_log_c0.5 = list(expr = tf("shifted_log", c = 0.5)),
  shifted_log_c1 = list(expr = tf("shifted_log", c = 1)),
  shifted_log_c4 = list(expr = tf("shifted_log", c = 4)),
  shifted_log_c1_depth = list(expr = tf_depth("shifted_log", c = 1)),
  shifted_log_c4_depth = list(expr = tf_depth("shifted_log", c = 4)),
  acosh = list(expr = tf("acosh")),
  pearson = list(expr = tf("pearson")),
  vst = list(expr = tf("vst")),
  pearson_gene = list(expr = tf("pearson", alpha = "gene")),
  deviance = list(expr = tf("deviance")),
  deviance_gene = list(expr = tf("deviance", alpha = "gene")),
  rqr = list(expr = tf("rqr")),
  rqr_gene = list(expr = tf("rqr", alpha = "gene")),
  midq = list(expr = tf("midq")),
  midq_gene = list(expr = tf("midq", alpha = "gene")),
  shifted_log_c1_deatt = list(cor = "shifted_log_deatt", args = list(c = 1)),
  shifted_log_c4_deatt = list(cor = "shifted_log_deatt", args = list(c = 4)),
  acosh_deatt = list(cor = "acosh_deatt", args = list(noise = "exact")),
  pln_moment = list(cor = "pln_moment")
)
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  message("DESeq2 not installed: skipping the vst reference")
  candidates$vst <- NULL
}
if (!identical(want_tf, "all")) candidates <- candidates[csv(want_tf)]

run_transform <- function(cand, counts, idx, sf) {
  if (is.null(cand$expr)) return(NULL)
  tryCatch(cand$expr(counts, idx, sf), error = function(e) {
    message("transform failed: ", conditionMessage(e)); NULL })
}
cor_of <- function(cand, counts, idx, sf, tr) {
  if (!is.null(cand$cor)) {
    return(do.call(count_cor, c(list(counts[idx, , drop = FALSE], cand$cor, sf = sf), cand$args)))
  }
  if (is.null(tr)) return(NULL)
  stats::cor(t(tr$expr))
}
as_row <- function(x) as.data.frame(as.list(x), check.names = FALSE)
bind <- function(rows) {
  cols <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(r) { r[setdiff(cols, names(r))] <- NA; r[cols] }))
}
agg <- function(res, by) {
  num <- setdiff(names(res)[vapply(res, is.numeric, logical(1))], c("rep", by))
  out <- stats::aggregate(res[num], res[by], function(v) mean(v, na.rm = TRUE))
  out[do.call(order, unname(as.list(out[by]))), ]
}
show <- function(title, tab) {
  cat("\n== ", title, " ==\n", sep = "")
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(v) signif(v, 3))
  print(tab, row.names = FALSE)
}

# --- simulation --------------------------------------------------------------
if (mode == "sim") {
  scenarios <- list(
    ggm_sbm = function() sim_ggm_sbm(N, M = 200L),
    bf_assortative = function() sim_block_factor(N, M = 200L, theta = "assortative"),
    bf_small_M = function() sim_block_factor(N, M = 40L, theta = "assortative"),
    bf_global = function() sim_block_factor(N, M = 200L, global = 0.6),
    combined = function() sim_combined(N, M = 200L),
    noise_df10 = function() sim_noise(N, df = 10L),
    noise_df50 = function() sim_noise(N, df = 50L),
    noise_df200 = function() sim_noise(N, df = 200L)
  )
  # gene means tied to the blocks: the realistic hard case, where expression
  # strata and modules coincide in part
  variants <- list(indep = 0, by_block = 0.5)
  sc_id <- stats::setNames(seq_along(scenarios), names(scenarios))  # seeds do not depend on --scenarios
  if (!identical(want_sc, "all")) scenarios <- scenarios[csv(want_sc)]

  cor_rows <- list(); net_rows <- list()
  for (sc in names(scenarios)) for (pf in profiles) for (vr in names(variants)) {
    if (vr != "indep" && grepl("^noise", sc)) next
    for (rp in seq_len(reps)) {
      set.seed(1000L * rp + 10L * sc_id[[sc]] + match(pf, c("bulk", "pseudobulk")))
      sim <- sim_counts(scenarios[[sc]](), profile = pf, mean_by_block = variants[[vr]],
                        bio_sd = draw_bio_sd(N))
      # unstructured background genes at the same depths: realistic library
      # sizes, and size factors that are not estimated from the modules
      bg <- sim_counts(sim_noise(n_bg, df = ncol(sim$counts) - 1L), profile = pf,
                       depth = sim$truth$depth, bio_sd = draw_bio_sd(n_bg))$counts
      rownames(bg) <- paste0("BG", seq_len(n_bg))
      colnames(bg) <- colnames(sim$counts)
      counts <- rbind(sim$counts, bg)
      idx <- seq_len(nrow(sim$counts))
      sf <- size_factors(counts)
      id <- data.frame(scenario = sc, profile = pf, means = vr, rep = rp)
      lm <- sim$truth$log_mean
      for (cn in names(candidates)) {
        cand <- candidates[[cn]]
        tr <- run_transform(cand, counts, idx, sf)
        if ("cor" %in% levels_on) {
          C <- tryCatch(cor_of(cand, counts, idx, sf, tr), error = function(e) NULL)
          if (!is.null(C)) {
            cor_rows[[length(cor_rows) + 1L]] <- cbind(
              id, transform = cn, as_row(cor_metrics(C, sim$truth$latent_cor, lm)))
          }
        }
        if ("net" %in% levels_on && !is.null(tr)) for (m in methods) {
          net <- fit_transformed(tr$expr, method = m, cores = cores)
          if (is.null(net)) next
          net_rows[[length(net_rows) + 1L]] <- cbind(
            id, transform = cn, method = m,
            as_row(network_metrics(net, sim$truth, lm, depth = sim$truth$depth, expr = tr$expr)),
            secs = net$.secs)
        }
      }
      message(sprintf("%s / %s / %s rep %d done", sc, pf, vr, rp))
    }
  }
  if (length(cor_rows)) {
    cor_res <- bind(cor_rows)
    show("correlation level (mean over reps)",
         agg(cor_res, c("profile", "means", "scenario", "transform")))
    if (!is.na(out_file)) utils::write.csv(cor_res, sub("\\.csv$", "_cor.csv", out_file),
                                           row.names = FALSE)
  }
  if (length(net_rows)) {
    net_res <- bind(net_rows)
    show("network level (mean over reps)",
         agg(net_res, c("profile", "means", "scenario", "method", "transform")))
    if (!is.na(out_file)) utils::write.csv(net_res, sub("\\.csv$", "_net.csv", out_file),
                                           row.names = FALSE)
  }
}

# --- thinning of real counts -------------------------------------------------
if (mode == "thin") {
  obj <- readRDS(opt("counts", stop("--counts=FILE.rds is required in thin mode")))
  counts <- if (is.list(obj) && !is.null(obj$counts)) obj$counts else obj
  counts <- as.matrix(counts)
  storage.mode(counts) <- "integer"
  props <- as.numeric(csv(opt("props", "0.3,0.1,0.03,0.01")))
  top <- as.integer(opt("top", 2000L))
  min_mean <- as.numeric(opt("min_mean", 10))
  max_samples <- as.integer(opt("max_samples", 300L))

  # Genes are chosen once, at full depth, by a rule that does not use any
  # candidate transform: expressed genes, spread evenly over expression
  # level, so the low and high halves are both populated.
  set.seed(1L)
  if (ncol(counts) > max_samples) counts <- counts[, sort(sample.int(ncol(counts), max_samples))]
  gm <- rowMeans(counts)
  ok <- which(gm >= min_mean)
  if (length(ok) > top) ok <- ok[order(gm[ok])][round(seq(1, length(ok), length.out = top))]
  message(sprintf("thinning %d genes x %d samples (median library %.3g)",
                  length(ok), ncol(counts), stats::median(colSums(counts))))
  lm <- log(gm[ok])
  fit_all <- function(cnt) {
    sf <- size_factors(cnt)
    lapply(candidates, function(cand) {
      tr <- run_transform(cand, cnt, ok, sf)
      C <- tryCatch(cor_of(cand, cnt, ok, sf, tr), error = function(e) NULL)
      nets <- if (!is.null(tr) && "net" %in% levels_on) {
        stats::setNames(lapply(methods, function(m)
          fit_transformed(tr$expr, method = m, cores = cores)), methods)
      }
      list(C = C, nets = nets)
    })
  }
  full <- fit_all(counts)
  cor_rows <- list(); net_rows <- list()
  for (p in props) for (rp in seq_len(reps)) {
    set.seed(1000L * rp + round(1e4 * p))
    th <- fit_all(thin_counts(counts, p))
    for (cn in names(candidates)) {
      id <- data.frame(prop = p, rep = rp, transform = cn)
      if (!is.null(full[[cn]]$C) && !is.null(th[[cn]]$C)) {
        cor_rows[[length(cor_rows) + 1L]] <- cbind(
          id, as_row(cor_agreement(full[[cn]]$C, th[[cn]]$C, lm)))
      }
      for (m in names(th[[cn]]$nets)) {
        a <- full[[cn]]$nets[[m]]; b <- th[[cn]]$nets[[m]]
        if (is.null(a) || is.null(b)) next
        net_rows[[length(net_rows) + 1L]] <- cbind(id, method = m, as_row(fit_agreement(a, b, lm)))
      }
    }
    message(sprintf("prop %g rep %d done", p, rp))
  }
  if (length(cor_rows)) {
    cor_res <- bind(cor_rows)
    show("correlation agreement with full depth", agg(cor_res, c("prop", "transform")))
    if (!is.na(out_file)) utils::write.csv(cor_res, sub("\\.csv$", "_cor.csv", out_file),
                                           row.names = FALSE)
  }
  if (length(net_rows)) {
    net_res <- bind(net_rows)
    show("network agreement with full depth", agg(net_res, c("prop", "method", "transform")))
    if (!is.na(out_file)) utils::write.csv(net_res, sub("\\.csv$", "_net.csv", out_file),
                                           row.names = FALSE)
  }
}
