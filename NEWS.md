# gensbm 0.1.0

Initial release splitting transcriptomics-specific co-expression workflows out
of `rgraphtool` into a dedicated companion package.

* Transferred `project_fixed_effects()`, `filter_expression_genes()`, and
  `module_eigengenes()` from `rgraphtool`.
* Added transparent Bioconductor container extraction (`SummarizedExperiment` /
  `DESeqTransform` and `DGEList`) across preprocessing, network fitting, and
  eigengene helpers without hard Bioconductor dependencies.
* Added regime-aware `fit_expression_network()` and `select_network_method()`
  dispatching between `"pcor_shrink"` (`df_resid < 80`), `"shrink_gram"`
  (`80 <= df_resid < 120`), and `"mdl_gram"` (`df_resid >= 120`).
* Added `hub_genes()` and `correlate_eigengenes()` downstream module diagnostics.
