test_that("example_expression dataset loads with expected schema", {
  data("example_expression", package = "gensbm", envir = environment())
  expect_true(is.list(example_expression))
  expect_equal(dim(example_expression$expr), c(120L, 240L))
  expect_equal(nrow(example_expression$col_data), 240L)
  expect_equal(length(example_expression$gene_sets), 8L)
  expect_equal(length(example_expression$true_blocks), 120L)
})
