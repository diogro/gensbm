test_that("as_data_frame and export_cytoscape export valid TSV and GraphML files", {
  data("example_expression", package = "gensbm", envir = environment())
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )

  g_df <- as_data_frame(net, "genes")
  e_df <- as_data_frame(net, "edges")
  m_df <- as_data_frame(net, "modules")
  expect_equal(nrow(g_df), 120L)
  expect_equal(nrow(e_df), nrow(net$edges))
  expect_true("same_block" %in% names(e_df))
  expect_equal(sum(m_df$size), 120L)

  pref <- tempfile("cyto_")
  out_tsv <- export_cytoscape(net, pref, format = "tsv")
  expect_true(all(file.exists(out_tsv)))
  on.exit(unlink(out_tsv), add = TRUE)

  out_gml <- export_cytoscape(net, pref, format = "graphml")
  expect_true(file.exists(out_gml))
  on.exit(unlink(out_gml), add = TRUE)
  gml_txt <- paste(readLines(out_gml, warn = FALSE), collapse = "\n")
  expect_true(grepl("<graphml", gml_txt, fixed = TRUE))
  expect_true(grepl("<node id=\"RPL1\"", gml_txt, fixed = TRUE))
  expect_true(grepl("<edge id=\"e1\"", gml_txt, fixed = TRUE))
})
