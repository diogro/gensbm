# Calibration of gene_reliability() and of filtering genes on it before
# fitting modules (deviance residuals).
#
# Each replicate has three kinds of genes, with means drawn from the profile:
#   module : block-factor modules, latent log SD bio_sd
#   solo   : independent biological variation, same SD (reliable, no module)
#   flat   : no biological variation, counting noise only
# Size factors come from all genes. Reported per replicate:
#   - the test on flat genes (level at 0.05 and 0.001, share with padj < 0.05)
#   - estimated against true reliability on the module and solo genes
#   - module fits on all genes and on filtered sets: NMI with the truth over
#     all module genes (a dropped gene counts as unassigned), NMI over the
#     module genes kept by every filter, and the share of flat and of solo
#     genes placed in a module.
#
# Rscript tools/calibration/calib-count-reliability.R --reps=3 --profiles=bulk,pseudobulk \
#   --M=50,200 --bio_sd=0.3 --cores=2 --seed=1 --out=reliability.csv
suppressMessages(pkgload::load_all(quiet = TRUE))
for (f in c("lib-networks.R", "lib-counts.R", "lib-count-metrics.R")) source(file.path("tools/calibration", f))
arg <- function(name, default) {
  a <- sub(paste0("^--", name, "="), "", grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE))
  if (length(a)) a[[1L]] else default
}
reps <- as.integer(arg("reps", "3")); cores <- as.integer(arg("cores", "2")); seed <- as.integer(arg("seed", "1"))
profiles <- strsplit(arg("profiles", "bulk,pseudobulk"), ",")[[1L]]
Ms <- as.integer(strsplit(arg("M", "50,200"), ",")[[1L]])
bio_sd <- as.numeric(arg("bio_sd", "0.3")); out_file <- arg("out", "reliability.csv")
n_mod <- as.integer(arg("n_module", "600")); n_solo <- as.integer(arg("n_solo", "300")); n_flat <- as.integer(arg("n_flat", "600"))
filters <- list(all = function(r) rep(TRUE, nrow(r)), padj05 = function(r) r$padj < 0.05,
                rel10 = function(r) r$reliability >= 0.1, rel25 = function(r) r$reliability >= 0.25,
                rel50 = function(r) r$reliability >= 0.5)

one <- function(profile, M, rep) {
  pr <- count_profiles[[profile]]
  sim <- sim_counts(sim_block_factor(N = n_mod, B = 6L, M = M), profile, bio_sd = bio_sd)
  depth <- sim$truth$depth
  extra <- function(n, sd, tag) {
    lm <- log(pr$median) + pr$log_sd * stats::rnorm(n)
    eta <- lm + sd * matrix(stats::rnorm(n * M), n, M)
    y <- matrix(stats::rpois(n * M, sweep(exp(eta), 2L, depth, "*")), n, M)
    rownames(y) <- sprintf("%s%04d", tag, seq_len(n)); y
  }
  y <- rbind(sim$counts, extra(n_solo, bio_sd, "solo"), extra(n_flat, 0, "flat"))
  colnames(y) <- colnames(sim$counts)
  kind <- rep(c("module", "solo", "flat"), c(n_mod, n_solo, n_flat))
  truth <- c(sim$truth$blocks, rep(NA, n_solo + n_flat))
  counted <- rowSums(y) > 0 & rowSums((y - rowMeans(y))^2) > 0
  y <- y[counted, ]; kind <- kind[counted]; truth <- truth[counted]
  sf <- estimate_size_factors(y)
  alpha <- gensbm:::.nb_global_dispersion(y, sf)
  rel <- gensbm::gene_reliability(y, sf, alpha)  # lib-counts.R has its own gene_reliability()
  # true reliability from the true latent squared CV and the fitted means
  phi <- ifelse(kind == "flat", 0, exp(bio_sd^2) - 1)
  mu <- outer(rowSums(y), sf / sum(sf))
  sg <- phi * rowSums(mu / (1 + alpha * mu)); true_rel <- sg / (sg + rowSums(1 / (1 + alpha * mu)))
  fl <- kind == "flat"; bio <- !fl
  base <- data.frame(profile = profile, M = M, rep = rep, bio_sd = bio_sd, dispersion = alpha,
    flat_p05 = mean(rel$pvalue[fl] < 0.05), flat_p001 = mean(rel$pvalue[fl] < 0.001),
    flat_padj05 = mean(rel$padj[fl] < 0.05), bio_padj05 = mean(rel$padj[bio] < 0.05),
    rel_cor = stats::cor(rel$reliability[bio], true_rel[bio]),
    rel_bias = mean(rel$reliability[bio] - true_rel[bio]), flat_rel = mean(rel$reliability[fl]))
  expr <- gensbm:::.deviance_transform(y, sf, alpha)$expr
  keeps <- lapply(filters, function(f) { k <- f(rel); k[is.na(k)] <- FALSE; k })
  common <- Reduce(`&`, keeps) & kind == "module"
  rows <- lapply(names(keeps), function(nm) {
    k <- keeps[[nm]]
    f <- if (sum(k) >= 20L) fit_transformed(expr[k, ], method = "functional", cores = cores) else NULL
    bl <- rep(NA, nrow(y)); if (!is.null(f)) bl[k] <- f$blocks
    md <- kind == "module"
    data.frame(base, filter = nm, kept = sum(k), kept_module = mean(k[md]), kept_solo = mean(k[kind == "solo"]),
      kept_flat = mean(k[fl]), n_modules = sum(table(bl) >= 5),
      nmi_all = .nmi(bl[md], truth[md]), nmi_common = if (sum(common) > 1L) .nmi(bl[common], truth[common]) else NA,
      n_common = sum(common), flat_in_module = mean(!is.na(bl[fl])), solo_in_module = mean(!is.na(bl[kind == "solo"])),
      secs = if (is.null(f)) NA else f$.secs)
  })
  do.call(rbind, rows)
}

set.seed(seed)
res <- NULL
for (profile in profiles) for (M in Ms) for (r in seq_len(reps)) {
  res <- rbind(res, one(profile, M, r))
  utils::write.csv(res, out_file, row.names = FALSE)
  cat(sprintf("done %s M=%d rep %d\n", profile, M, r))
}
print(res)
