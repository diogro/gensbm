test_that("module_preservation distinguishes replicated vs permuted cohorts", {
  set.seed(101L)
  N <- 24L
  M <- 64L
  Om <- matrix(0, N, N)
  for (i in 1:11) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  for (i in 13:23) Om[i, i + 1L] <- Om[i + 1L, i] <- -0.45
  diag(Om) <- rowSums(abs(Om)) + 0.15

  e_ref <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  e_rep <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
  rownames(e_ref) <- rownames(e_rep) <- sprintf("G%02d", seq_len(N))

  net_ref <- fit_expression_network(e_ref, method = "pcor_shrink", density = 0.08)
  pres_rep <- module_preservation(net_ref, e_rep, density = 0.08)
  expect_s3_class(pres_rep, "gensbm_preservation")
  expect_equal(pres_rep$n_common, N)
  expect_gt(pres_rep$global$mean_r2_test, 0.1)
  expect_true(all(c("block", "preservation_score", "tier", "pred_r2_test") %in% names(pres_rep$modules)))

  # Gene-shuffled null cohort has degraded predictive R^2 & edge Jaccard
  e_shuf <- e_rep
  rownames(e_shuf) <- sample(rownames(e_rep))
  pres_shuf <- module_preservation(net_ref, e_shuf, density = 0.08)
  expect_gt(pres_rep$global$edge_jaccard, pres_shuf$global$edge_jaccard)

})

test_that("module_preservation Z summaries separate replicated from shuffled modules", {
  set.seed(202L)
  n_per <- 15L
  N <- 3L * n_per
  M <- 250L
  Om <- matrix(0, N, N)
  for (b in 0:2) {
    g <- b * n_per + seq_len(n_per)
    for (k in seq_along(g)) for (sh in 1:2) {
      i <- g[k]; j <- g[((k - 1L + sh) %% n_per) + 1L]
      Om[i, j] <- Om[j, i] <- -0.4
    }
  }
  diag(Om) <- rowSums(abs(Om)) + 0.2
  sim <- function() {
    x <- t(matrix(rnorm(M * N), M, N) %*% chol(solve(Om)))
    rownames(x) <- sprintf("G%02d", seq_len(N))
    x
  }
  net_ref <- fit_expression_network(sim(), method = "pcor_shrink", density = 0.08,
                                    weight_model = "signed")
  skip_if(length(unique(net_ref$blocks)) < 2L, "reference fit found no modules")
  e_rep <- sim()
  pres_rep <- module_preservation(net_ref, e_rep, density = 0.08, weight_model = "signed",
                                  n_perm = 60L, seed = 1L)
  e_shuf <- e_rep
  rownames(e_shuf) <- sample(rownames(e_rep))
  pres_shuf <- module_preservation(net_ref, e_shuf, density = 0.08, weight_model = "signed",
                                   n_perm = 60L, seed = 1L)
  big <- pres_rep$modules$size_common >= 5L
  expect_gt(stats::median(pres_rep$modules$z_summary[big], na.rm = TRUE), 2)
  expect_lt(stats::median(pres_shuf$modules$z_summary[big], na.rm = TRUE), 2)
  expect_true(all(pres_rep$modules$hypergeom_pvalue <= 1))
})
