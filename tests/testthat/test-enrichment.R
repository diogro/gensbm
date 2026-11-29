test_that("enrich_modules recovers true modules on list and TERM2GENE inputs and plots", {
  data("example_expression", package = "gensbm", envir = environment())
  genes <- rownames(example_expression$expr)
  net <- fit_expression_network(
    example_expression$expr,
    col_data = example_expression$col_data,
    design = ~ batch + condition,
    method = "pcor_shrink",
    density = 0.025
  )

  # Exact enrichment against true blocks & fitted network
  enr_true <- enrich_modules(
    genes, example_expression$gene_sets,
    blocks = example_expression$true_blocks,
    min_set_size = 3L
  )
  expect_s3_class(enr_true, "gensbm_enrichment")
  expect_equal(enr_true$universe_size, 120L)
  top_m1 <- enr_true$table[enr_true$table$block == 1L & enr_true$table$term == "Ribosome_Biogenesis", ]
  expect_lt(top_m1$padj, 1e-6)

  # TERM2GENE data.frame equivalence
  t2g <- do.call(rbind, lapply(names(example_expression$gene_sets), function(nm) {
    data.frame(term = nm, gene = example_expression$gene_sets[[nm]], stringsAsFactors = FALSE)
  }))
  enr_df <- enrich_modules(net, t2g)
  enr_lst <- enrich_modules(net, example_expression$gene_sets)
  expect_equal(nrow(enr_df$table), nrow(enr_lst$table))
  expect_lt(min(enr_lst$table$padj), 0.05)

  skip_if_not_installed("ggplot2")
  p <- plot(enr_true)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("enrich_modules adjusts over the full test family and flags ID mismatches", {
  genes <- paste0("g", 1:60)
  blk <- stats::setNames(rep(1:3, each = 20L), genes)
  gs <- list(A = genes[1:12], B = genes[21:25], C = genes[c(5, 45, 50)], D = genes[41:44])
  enr <- enrich_modules(blk, gs, min_set_size = 3L)
  # brute force: every (module, set) pair, including zero overlaps
  ref <- expand.grid(m = 1:3, s = names(gs), stringsAsFactors = FALSE)
  ref$q <- mapply(function(m, s) length(intersect(genes[blk == m], gs[[s]])), ref$m, ref$s)
  ref$p <- stats::phyper(ref$q - 1L, m = lengths(gs)[ref$s], n = 60L - lengths(gs)[ref$s],
                         k = 20L, lower.tail = FALSE)
  ref$padj <- stats::p.adjust(ref$p, "BH")
  expect_equal(enr$n_tests, nrow(ref))
  m <- match(paste(enr$table$block, enr$table$term), paste(ref$m, ref$s))
  expect_equal(enr$table$pvalue, ref$p[m])
  expect_equal(enr$table$padj, ref$padj[m])
  expect_true(all(enr$table$overlap >= 1L))
  expect_equal(enr$table$genes[enr$table$block == 1L & enr$table$term == "C"], "g5")

  ens <- list(X = paste0("ENSG", 1:10), Y = paste0("ENSG", 11:20))
  expect_warning(enrich_modules(blk, ens), "same identifiers")
})

test_that("GO tables become term -> gene sets", {
  gene <- c("a", "a", "b", "b", "c", NA, "a")
  go <- c("GO:1", "GO:2", "GO:1", "GO:1", "GO:3", "GO:1", NA)
  ont <- c("BP", "MF", "BP", "BP", "BP", "BP", NA)
  sets <- .go_table_to_sets(gene, go, ont, "BP")
  expect_equal(sets, list(`GO:1` = c("a", "b"), `GO:3` = "c"))
  both <- .go_table_to_sets(gene, go, ont, c("BP", "MF"), term_names = c(`GO:1` = "one", `GO:2` = "two"))
  expect_equal(names(both), c("GO:1 one", "GO:2 two", "GO:3"))
})

test_that("go_gene_sets validates its inputs and never falls back silently", {
  expect_error(go_gene_sets(character(0), "org.Hs.eg.db"), "empty")
  skip_if_not_installed("AnnotationDbi")
  expect_error(go_gene_sets("TP53", "org.Nope.eg.db"), "not installed")
  expect_error(go_gene_sets("TP53", 1), "OrgDb")
})

test_that("go_gene_sets builds sets from an annotation package", {
  skip_if_not_installed("AnnotationDbi")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("GO.db")
  genes <- c("TP53", "BRCA1", "CDK1", "MKI67", "TOP2A", "ESR1", "notagene")
  expect_message(sets <- go_gene_sets(genes, "org.Hs.eg.db"), "SYMBOL")
  expect_true(all(unlist(sets) %in% genes))
  expect_false("notagene" %in% unlist(sets))
  expect_true(all(grepl("^GO:[0-9]{7} ", names(sets))))
  direct <- go_gene_sets(genes, "org.Hs.eg.db", keytype = "SYMBOL", ancestors = FALSE,
                         term_names = FALSE)
  expect_true(length(direct) < length(sets))
  expect_error(go_gene_sets(genes, "org.Hs.eg.db", keytype = "NOPE"), "available")
  expect_error(go_gene_sets(paste0("x", 1:20), "org.Hs.eg.db"), "5%")
})
