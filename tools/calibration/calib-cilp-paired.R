# Null calibration of fit_cilp() standard errors with paired samples.
#
# Usage: Rscript tools/calibration/calib-cilp-paired.R [reps]
# Donors with several samples each (10 x 4 and 20 x 2). Each donor has its own correlation for every gene
# pair (shared by both of its samples), so products are correlated within
# donors. The predictor (age) is a donor-level covariate unrelated to the
# correlations, so every test is null. Reports the fraction of pairs with
# p < 0.05 for HC3 (samples treated as independent) and CR2 (clustered by
# donor); both should be ~0.05.
suppressMessages(pkgload::load_all(quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 30L
n_pairs <- 40L
for (sc in list(c(donors = 10L, per = 4L), c(donors = 20L, per = 2L))) {
n_donor <- sc[["donors"]]
per <- sc[["per"]]
out <- matrix(NA_real_, reps, 2, dimnames = list(NULL, c("HC3", "CR2")))
for (r in seq_len(reps)) {
  set.seed(500L + r)
  donor <- rep(seq_len(n_donor), each = per)
  rho <- stats::runif(n_donor, -0.9, 0.9)[donor]
  expr <- do.call(rbind, lapply(seq_len(n_pairs), function(k) {
    a <- stats::rnorm(per * n_donor)
    b <- rho * a + sqrt(1 - rho^2) * stats::rnorm(per * n_donor)
    rbind(a, b)
  }))
  rownames(expr) <- paste0("G", seq_len(nrow(expr)))
  colnames(expr) <- paste0("S", seq_len(ncol(expr)))
  cd <- data.frame(age = stats::rnorm(n_donor)[donor], donor = factor(donor),
                   row.names = colnames(expr))
  li <- .resolve_contrast_vector(~ age, cd, ncol(expr), "age")
  Z <- .standardize_for_cilp(expr, transform = "zscore", nuisance_X = li$X)
  prod <- .pair_products(Z, seq(1L, 2L * n_pairs, by = 2L), seq(2L, 2L * n_pairs, by = 2L))
  hc3 <- .ols_hc3_contrast(prod, li)
  li$cr2 <- .cilp_cr2_weights(li, cd$donor)
  cr2 <- .ols_hc3_contrast(prod, li)
  out[r, ] <- c(mean(hc3$pvalue < 0.05), mean(cr2$pvalue < 0.05))
}
cat(sprintf("%d donors x %d samples: fraction p < 0.05  HC3 %.3f  CR2 %.3f\n",
            n_donor, per, mean(out[, 1]), mean(out[, 2])))
}
