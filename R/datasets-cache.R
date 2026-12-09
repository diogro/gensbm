# Public expression dataset catalog, downloaders, QC/residualization, and caching.

.MT_GENE_IDS <- c(
  "ENSG00000210049", "ENSG00000211459", "ENSG00000210077", "ENSG00000210082",
  "ENSG00000209082", "ENSG00000198888", "ENSG00000210100", "ENSG00000210107",
  "ENSG00000210112", "ENSG00000198763", "ENSG00000210117", "ENSG00000210127",
  "ENSG00000210135", "ENSG00000210140", "ENSG00000210144", "ENSG00000198804",
  "ENSG00000210151", "ENSG00000210154", "ENSG00000198712", "ENSG00000210156",
  "ENSG00000228253", "ENSG00000198899", "ENSG00000198938", "ENSG00000210164",
  "ENSG00000198840", "ENSG00000210174", "ENSG00000212907", "ENSG00000198886",
  "ENSG00000210176", "ENSG00000210184", "ENSG00000210191", "ENSG00000198786",
  "ENSG00000198695", "ENSG00000210194", "ENSG00000198727", "ENSG00000210195",
  "ENSG00000210196"
)

.CRAP_METADATA_COLS <- c(
  "alias", "Alias", "Broker.name", "broker.name", "Description", "Title",
  "ENA.checklist", "ENA.FIRST.PUBLIC", "ENA.LAST.UPDATE", "isolate",
  "INSDC.center.alias", "sample_id", "INSDC.center.name", "INSDC.first.public",
  "INSDC.last.update", "INSDC.status", "Sample.Name", "SRA.accession", "title",
  "gtex.smrin", "rownames", "tcga.xml_month_of_form_completion",
  "tcga.xml_year_of_form_completion",
  "tcga.xml_year_of_initial_pathologic_diagnosis",
  "tcga.xml_initial_pathologic_diagnosis_method",
  "tcga.cgc_case_year_of_diagnosis",
  "tcga.gdc_metadata_files.file_size.analysis",
  "tcga.xml_breast_carcinoma_surgical_procedure_name",
  "tcga.xml_day_of_form_completion", "tcga.cgc_sample_shortest_dimension",
  "tcga.xml_stage_event_system_version",
  "tcga.gdc_cases.samples.portions.analytes.concentration",
  "tcga.cgc_case_histological_diagnosis",
  "tcga.gdc_cases.samples.portions.analytes.aliquots.concentration"
)

.TCGA_DROP_PATTERNS <- c(
  "^tcga\\..*_percent",
  "^tcga\\..*analytes",
  "^tcga\\..*xml_has_",
  "^tcga\\..*_dimension$",
  "^tcga\\..*tumor",
  "^tcga\\..*cancer",
  "^tcga\\..*pathologic",
  "^tcga\\..*_collection_indicator$"
)

.CONTROL_FEATURE_FILTERS <- list(
  disease = c("normal", "control", "non inflammatory bowel disease control"),
  treatment = c("normal", "control", "CTL"),
  tcga.cgc_sample_sample_type = c("Solid Tissue Normal"),
  diagnosis = c("Control", "control"),
  Healthy = c("Healthy"),
  source_name = c("normal_skin", "healthy children without bacterial colonization"),
  condition = c("Control"),
  PTSD = c("No"),
  ptsd = c("Never"),
  infections.agent = c("n/a"),
  disease.state = c("healthy"),
  cancer.type = c("HC"),
  group = c("Control"),
  time = c("Convalescent")
)

.REPLICATE_CANDIDATE_COLS <- c("technical_replicate_group", "wells.replicate")

# Columns identifying the individual a sample came from. Several samples per
# individual are biological repeats (timepoints, tissues, treatments), not
# technical replicates, so they are never summed.
.INDIVIDUAL_COLS <- c("individual", "donor", "donor_id", "subject", "subject_id",
                      "patient", "patient_id", "participant", "gtex.subjid")

.GTEX_CATEGORICAL_COVS <- c(
  "gtex.sex", "gtex.age", "gtex.dthhrdy", "gtex.smcenter",
  "gtex.smnabtcht", "gtex.smatsscr", "gtex.smtsd"
)

.GTEX_CONTINUOUS_COVS <- c(
  "gtex.smrin", "gtex.smtsisch", "gtex.smtspax"
)

.TCGA_CATEGORICAL_COVS <- c(
  "tcga.gdc_cases.tissue_source_site.code",
  "tcga.gdc_cases.demographic.gender",
  "tcga.gdc_cases.demographic.race",
  "tcga.gdc_cases.samples.oct_embedded",
  "tcga.cgc_case_batch_number"
)

.TCGA_CONTINUOUS_COVS <- c(
  "tcga.xml_age_at_initial_pathologic_diagnosis"
)

.strip_ensembl_version <- function(x) {
  sub("\\.\\d+$", "", as.character(x))
}

.default_cache_dir <- function() {
  tools::R_user_dir("gensbm", "cache")
}

.parse_ignored_columns <- function(val) {
  if (is.null(val) || length(val) == 0L || is.na(val) || !nzchar(trimws(val))) {
    return(character())
  }
  parts <- trimws(unlist(strsplit(as.character(val), ";", fixed = TRUE)))
  unique(parts[nzchar(parts)])
}

.classify_sample_regime <- function(df_resid) {
  df_resid <- as.integer(df_resid)
  ifelse(
    df_resid < 80L, "small (<80: pcor_shrink)",
    ifelse(df_resid < 120L, "transitional (80-119: shrink_cov)",
           "large (>=120: mdl_cov)")
  )
}

#' Catalog of public RNA-seq studies
#'
#' Reads the catalog of GTEx v8, TCGA, SRA (`recount3`) and Expression Atlas
#' studies that comes with `gensbm`, or a catalog CSV of your own, and
#' optionally filters it by preset or source.
#'
#' @param preset Optional preset filter: `"curated"`, `"extra"`, `"all"`,
#'   `"recount3"`, or `"EA"`.
#' @param source Optional repository filter (`"recount3"` or `"EA"`).
#' @param catalog_path Optional path to a custom catalog CSV matching the
#'   bundled schema (`id,source,group,tissue,class,columns_to_ignore,preset,name`).
#' @return A `data.frame` of matching public RNA-seq study entries.
#' @export
#' @examples
#' cat_curated <- expression_dataset_catalog(preset = "curated")
#' head(cat_curated[, c("id", "source", "group", "tissue")])
expression_dataset_catalog <- function(preset = NULL,
                                       source = NULL,
                                       catalog_path = NULL) {
  if (is.null(catalog_path)) {
    catalog_path <- system.file("extdata", "datasets.csv", package = "gensbm")
  }
  if (!is.character(catalog_path) || length(catalog_path) != 1L ||
      !nzchar(catalog_path) || !file.exists(catalog_path)) {
    stop("Dataset catalog CSV not found: ", catalog_path, call. = FALSE)
  }

  cat_df <- utils::read.csv(
    catalog_path,
    stringsAsFactors = FALSE,
    na.strings = character(),
    comment.char = "#"
  )
  required_cols <- c(
    "id", "source", "group", "tissue", "class",
    "columns_to_ignore", "preset", "name"
  )
  missing_cols <- setdiff(required_cols, colnames(cat_df))
  if (length(missing_cols) > 0L) {
    stop("Catalog missing required columns: ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }

  out <- cat_df
  if (!is.null(preset)) {
    preset <- match.arg(preset, c("curated", "extra", "all", "recount3", "EA"))
    out <- switch(
      preset,
      curated = out[out$preset == "curated", , drop = FALSE],
      extra = out[out$preset == "extra", , drop = FALSE],
      recount3 = out[out$source == "recount3", , drop = FALSE],
      EA = out[out$source == "EA", , drop = FALSE],
      all = out
    )
  }
  if (!is.null(source)) {
    out <- out[out$source %in% source, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

.parse_sra_sample_attributes <- function(sample_attrs, sample_names) {
  n <- length(sample_attrs)
  parsed <- vector("list", n)
  all_keys <- character()

  for (i in seq_len(n)) {
    entry <- sample_attrs[i]
    if (is.na(entry) || !nzchar(entry)) {
      parsed[[i]] <- character()
      next
    }
    pairs <- strsplit(entry, "|", fixed = TRUE)[[1L]]
    vals <- character(length(pairs))
    keys <- character(length(pairs))
    keep <- logical(length(pairs))
    for (k in seq_along(pairs)) {
      kv <- strsplit(pairs[k], ";;", fixed = TRUE)[[1L]]
      if (length(kv) >= 1L && nzchar(kv[1L])) {
        keys[k] <- kv[1L]
        vals[k] <- if (length(kv) >= 2L) paste(kv[-1L], collapse = ";;") else ""
        keep[k] <- TRUE
      }
    }
    v <- stats::setNames(vals[keep], keys[keep])
    parsed[[i]] <- v
    all_keys <- union(all_keys, names(v))
  }

  if (length(all_keys) == 0L) {
    df <- data.frame(sample_id = sample_names, stringsAsFactors = FALSE)
    rownames(df) <- sample_names
    return(df)
  }

  clean_names <- make.names(all_keys, unique = TRUE)
  mat <- matrix("", nrow = n, ncol = length(all_keys),
                dimnames = list(sample_names, clean_names))
  for (i in seq_len(n)) {
    v <- parsed[[i]]
    if (length(v) > 0L) {
      idx <- match(names(v), all_keys)
      ok <- !is.na(idx)
      mat[i, idx[ok]] <- unname(v[ok])
    }
  }
  as.data.frame(mat, stringsAsFactors = FALSE)
}

.normalize_raw_metadata <- function(meta_obj, sample_names) {
  df <- as.data.frame(meta_obj, stringsAsFactors = FALSE)
  if (nrow(df) != length(sample_names)) {
    stop("Metadata row count does not match sample count", call. = FALSE)
  }
  rownames(df) <- sample_names
  for (nm in colnames(df)) {
    col <- df[[nm]]
    if (is.factor(col)) col <- as.character(col)
    if (is.character(col)) col[is.na(col)] <- ""
    df[[nm]] <- col
  }
  keep <- vapply(df, function(x) length(unique(x)) > 1L, logical(1))
  df[, keep, drop = FALSE]
}

.as_integer_counts_matrix <- function(mat) {
  rn <- rownames(mat)
  cn <- colnames(mat)
  mat <- as.matrix(mat)
  storage.mode(mat) <- "double"
  mat[!is.finite(mat) | mat < 0] <- 0
  max_int <- as.double(.Machine$integer.max)
  mat <- round(pmin(mat, max_int))
  storage.mode(mat) <- "integer"
  dimnames(mat) <- list(rn, cn)
  mat
}

# recount3 stores, per gene, the summed base-pair coverage of its exons.
# Dividing by the sample's average mapped length (for paired-end data STAR
# reports the sum over both mates) gives the number of sequenced fragments,
# the unit in which counting noise is Poisson.
# recount3::transform_counts() instead rescales every sample to 40 million
# reads, which hides the real depth: a sample sequenced to 5 million reads
# and one sequenced to 80 million get the same library size but very
# different noise.
.coverage_to_read_counts <- function(coverage, avg_mapped_length) {
  len <- as.numeric(avg_mapped_length)
  if (length(len) != ncol(coverage)) {
    stop("avg_mapped_length must have one value per sample", call. = FALSE)
  }
  bad <- !is.finite(len) | len <= 0
  if (any(bad)) {
    stop(sprintf(
      "%d sample(s) have no average mapped read length (e.g. '%s'), so read counts cannot be recovered from coverage",
      sum(bad), colnames(coverage)[which(bad)[1L]]
    ), call. = FALSE)
  }
  .as_integer_counts_matrix(sweep(as.matrix(coverage), 2L, len, "/"))
}

.RECOUNT3_MAPPED_LENGTH_COL <- "recount_qc.star.average_mapped_length"

# Raw files written before 0.13.1 hold recount3 counts rescaled to 40 million
# reads per sample.
.warn_if_rescaled_counts <- function(raw_obj, id) {
  if (identical(raw_obj$source, "recount3") && is.null(raw_obj$count_type)) {
    warning(sprintf(
      "Cached raw counts for '%s' are recount3 counts rescaled to 40 million reads per sample, not read counts. Download again with force = TRUE (or build_expression_cache(force = TRUE)) to store read counts.",
      id
    ), call. = FALSE)
  }
  invisible(raw_obj)
}

.get_recount3_projects <- function(bfc_dir) {
  if (!requireNamespace("recount3", quietly = TRUE)) {
    stop("Package 'recount3' is required to download GTEx/TCGA/SRA studies.",
         call. = FALSE)
  }
  if (!dir.exists(bfc_dir)) dir.create(bfc_dir, recursive = TRUE, showWarnings = FALSE)
  old_to <- getOption("timeout")
  on.exit(options(timeout = old_to), add = TRUE)
  options(timeout = max(1800, old_to))
  if (is.null(getOption("recount3_url"))) {
    options(recount3_url = "http://duffel.rail.bio/recount3")
  }
  bfc <- recount3::recount3_cache(cache_dir = bfc_dir)
  recount3::available_projects(bfc = bfc)
}

.download_recount3_study <- function(id, bfc_dir, human_projects = NULL) {
  for (pkg in c("recount3", "SummarizedExperiment")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required for recount3 downloads.", pkg),
           call. = FALSE)
    }
  }
  if (is.null(human_projects)) {
    human_projects <- .get_recount3_projects(bfc_dir)
  }
  proj_info <- subset(
    human_projects,
    human_projects$project == id & human_projects$project_type == "data_sources"
  )
  if (nrow(proj_info) != 1L) {
    stop(sprintf("Expected 1 recount3 project row for '%s', found %d",
                 id, nrow(proj_info)), call. = FALSE)
  }

  old_to <- getOption("timeout")
  on.exit(options(timeout = old_to), add = TRUE)
  options(timeout = max(1800, old_to))
  bfc <- recount3::recount3_cache(cache_dir = bfc_dir)
  rse <- recount3::create_rse(proj_info, bfc = bfc)

  cd <- SummarizedExperiment::colData(rse)
  if (!.RECOUNT3_MAPPED_LENGTH_COL %in% colnames(cd)) {
    stop(sprintf("recount3 project '%s' has no '%s' column, so read counts cannot be recovered from coverage",
                 id, .RECOUNT3_MAPPED_LENGTH_COL), call. = FALSE)
  }
  avg_len <- stats::setNames(as.numeric(cd[[.RECOUNT3_MAPPED_LENGTH_COL]]), colnames(rse))
  counts <- .coverage_to_read_counts(SummarizedExperiment::assay(rse, "raw_counts"), avg_len)
  sample_names <- colnames(counts)

  if (proj_info$file_source == "gtex") {
    cols <- grepl("gtex", colnames(cd), fixed = TRUE)
    meta_raw <- cd[, cols, drop = FALSE]
  } else if (proj_info$file_source == "tcga") {
    cols <- grepl("tcga", colnames(cd), fixed = TRUE)
    meta_raw <- cd[, cols, drop = FALSE]
  } else if ("sra.sample_attributes" %in% colnames(cd)) {
    meta_raw <- .parse_sra_sample_attributes(cd$sra.sample_attributes, sample_names)
  } else {
    meta_raw <- cd
  }

  meta_df <- .normalize_raw_metadata(meta_raw, sample_names)
  if (requireNamespace("S4Vectors", quietly = TRUE)) {
    SummarizedExperiment::assays(rse) <- S4Vectors::SimpleList(counts = counts)
    SummarizedExperiment::colData(rse) <- S4Vectors::DataFrame(meta_df)
  }

  list(
    id = id,
    source = "recount3",
    file_source = proj_info$file_source[[1L]],
    rse = rse,
    counts = counts,
    metadata = meta_df,
    count_type = "read_counts",
    avg_mapped_length = avg_len
  )
}

.download_ea_study <- function(id) {
  for (pkg in c("ExpressionAtlas", "SummarizedExperiment")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required for ExpressionAtlas downloads.", pkg),
           call. = FALSE)
    }
  }
  old_to <- getOption("timeout")
  on.exit(options(timeout = old_to), add = TRUE)
  options(timeout = max(1800, old_to))
  atlas_data <- ExpressionAtlas::getAtlasData(id)
  if (length(atlas_data) == 0L || !"rnaseq" %in% names(atlas_data[[1L]])) {
    stop(sprintf("ExpressionAtlas did not return an rnaseq experiment for '%s'", id),
         call. = FALSE)
  }
  rse <- atlas_data[[1L]]$rnaseq
  counts <- .as_integer_counts_matrix(SummarizedExperiment::assay(rse, "counts"))
  meta_df <- .normalize_raw_metadata(SummarizedExperiment::colData(rse), colnames(counts))

  list(
    id = id,
    source = "EA",
    file_source = "expression_atlas",
    rse = rse,
    counts = counts,
    metadata = meta_df,
    count_type = "read_counts"
  )
}

#' Download a public RNA-seq study from recount3 or Expression Atlas
#'
#' Downloads the raw counts and sample metadata of any GTEx v8, TCGA or SRA
#' project in `recount3`, or any RNA-seq study in `ExpressionAtlas`, and stores
#' them under `<cache_dir>/raw/<id>.rds`.
#'
#' The counts are read (fragment) counts. For `recount3` studies they are
#' recovered from the base-pair coverage and each sample's average mapped
#' read length, so library sizes are the real sequencing depths. Versions
#' before 0.13.1 stored `recount3::transform_counts()`, which rescales every
#' sample to 40 million reads; such a cached file gives a warning and should
#' be downloaded again with `force = TRUE`.
#'
#' @param id Study identifier (e.g. `"SALIVARY_GLAND"`, `"BRCA"`, `"SRP035988"`,
#'   or `"E-GEUV-1"`).
#' @param source Source: `"auto"` (looks up `id` in
#'   [expression_dataset_catalog()], defaulting to `"EA"` for `E-*` IDs and
#'   `"recount3"` otherwise), `"recount3"`, or `"EA"`.
#' @param cache_dir Cache root directory (defaults to
#'   `tools::R_user_dir("gensbm", "cache")`).
#' @param force If `TRUE`, re-downloads even if cached in `raw/`.
#' @param catalog_path Optional custom catalog CSV path used when `source = "auto"`.
#' @return A list containing `id`, `source`, `file_source`, `counts`, `metadata`,
#'   `rse` and `count_type` (`"read_counts"`). `recount3` studies also have
#'   `avg_mapped_length`, the per-sample divisor used to recover the counts.
#' @export
#' @examples
#' \dontrun{
#' raw <- download_expression_dataset("STAD")
#' dim(raw$counts)
#' }
download_expression_dataset <- function(id,
                                        source = c("auto", "recount3", "EA"),
                                        cache_dir = NULL,
                                        force = FALSE,
                                        catalog_path = NULL) {
  source <- match.arg(source)
  if (!is.character(id) || length(id) != 1L || !nzchar(id)) {
    stop("id must be a single non-empty study identifier", call. = FALSE)
  }
  if (is.null(cache_dir)) cache_dir <- .default_cache_dir()
  raw_dir <- file.path(cache_dir, "raw")
  bfc_dir <- file.path(cache_dir, "recount3_bfc")
  for (d in c(cache_dir, raw_dir, bfc_dir)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  raw_path <- file.path(raw_dir, paste0(id, ".rds"))
  if (!isTRUE(force) && file.exists(raw_path)) {
    return(.warn_if_rescaled_counts(readRDS(raw_path), id))
  }

  if (source == "auto") {
    cat_df <- tryCatch(
      expression_dataset_catalog(catalog_path = catalog_path),
      error = function(e) NULL
    )
    hit <- if (!is.null(cat_df)) cat_df$source[cat_df$id == id] else character(0)
    source <- if (length(hit) == 1L) hit else if (grepl("^E-", id)) "EA" else "recount3"
  }

  raw_obj <- switch(
    source,
    recount3 = .download_recount3_study(id, bfc_dir = bfc_dir),
    EA = .download_ea_study(id),
    stop("Unsupported source: ", source, call. = FALSE)
  )

  tmp_path <- paste0(raw_path, ".tmp")
  saveRDS(raw_obj, file = tmp_path, compress = "gzip")
  file.rename(tmp_path, raw_path)
  raw_obj
}

# ---- Preprocessing, covariate curation, VST, outlier removal, QR projection ----

.filter_tissue_subtypes <- function(id, counts, metadata, group = "") {
  is_gtex <- identical(group, "GTEx") || ("gtex.smafrze" %in% colnames(metadata))
  if (is_gtex && ("gtex.smafrze" %in% colnames(metadata))) {
    frze <- as.character(metadata[["gtex.smafrze"]])
    keep_frze <- !is.na(frze) & (frze == "RNASEQ")
    counts <- counts[, keep_frze, drop = FALSE]
    metadata <- metadata[keep_frze, , drop = FALSE]
  }
  if ("gtex.smtsd" %in% colnames(metadata)) {
    smtsd <- as.character(metadata[["gtex.smtsd"]])
    keep_sub <- if (identical(id, "ESOPHAGUS")) {
      !is.na(smtsd) & (smtsd == "Esophagus - Mucosa")
    } else {
      !is.na(smtsd) & !grepl("^Cells - ", smtsd)
    }
    counts <- counts[, keep_sub, drop = FALSE]
    metadata <- metadata[keep_sub, , drop = FALSE]
  }
  list(counts = counts, metadata = metadata)
}

.filter_control_samples <- function(counts, metadata,
                                    feature_filters = .CONTROL_FEATURE_FILTERS,
                                    min_samples = 10L) {
  filtered_counts <- counts
  filtered_meta <- metadata
  for (col in names(feature_filters)) {
    if (!(col %in% colnames(filtered_meta))) next
    # Missing or empty labels are never taken to mean "control".
    vals <- as.character(filtered_meta[[col]])
    vals[!is.na(vals) & trimws(vals) == ""] <- NA_character_
    allowed <- feature_filters[[col]]
    non_na_vals <- vals[!is.na(vals)]
    if (length(non_na_vals) == 0L) next
    tb <- table(non_na_vals)
    tb <- tb[names(tb) %in% allowed]
    if (length(tb) == 0L) next
    control_label <- names(tb)[which.max(tb)]
    keep <- !is.na(vals) & (vals == control_label)
    if (sum(keep) >= min_samples) {
      filtered_counts <- filtered_counts[, keep, drop = FALSE]
      filtered_meta <- filtered_meta[keep, , drop = FALSE]
    } else if (sum(keep) < length(vals)) {
      warning(sprintf(
        "Only %d '%s' samples labelled '%s' (fewer than %d): not restricting to controls on '%s'.",
        sum(keep), col, control_label, min_samples, col), call. = FALSE)
    }
  }
  list(counts = filtered_counts, metadata = filtered_meta)
}

.sum_technical_replicates <- function(counts, metadata) {
  if (!is.matrix(counts)) counts <- as.matrix(counts)
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
  metadata$sample_id <- colnames(counts)
  rownames(metadata) <- colnames(counts)

  candidates <- intersect(.REPLICATE_CANDIDATE_COLS, colnames(metadata))
  valid_candidates <- Filter(function(col) {
    v <- as.character(metadata[[col]])
    !anyNA(v) && all(nzchar(v)) && anyDuplicated(v) > 0L && length(unique(v)) >= 10L
  }, candidates)

  ind_cols <- intersect(.INDIVIDUAL_COLS, colnames(metadata))
  for (col in ind_cols) {
    v <- as.character(metadata[[col]])
    if (anyDuplicated(v[!is.na(v)])) {
      warning(sprintf(
        "Column '%s' has several samples per individual (%d samples, %d individuals). They are kept as separate samples, not summed; account for the dependence downstream (e.g. fit_cilp(cluster = ), or aggregate_pseudobulk()).",
        col, length(v), length(unique(v))), call. = FALSE)
      break
    }
  }

  rep_col <- ""
  if (length(valid_candidates) > 0L) {
    n_uniq <- vapply(valid_candidates, function(col) length(unique(metadata[[col]])), integer(1))
    rep_col <- valid_candidates[which.min(n_uniq)]
    rep_id <- as.character(metadata[[rep_col]])
    if (requireNamespace("edgeR", quietly = TRUE)) {
      dge <- edgeR::DGEList(counts = counts, samples = metadata)
      dge <- edgeR::sumTechReps(dge, ID = rep_id)
      counts <- dge$counts
      metadata <- dge$samples
    } else {
      u_ids <- unique(rep_id)
      grp <- match(rep_id, u_ids)
      counts <- t(rowsum(t(counts), group = grp, reorder = TRUE))
      colnames(counts) <- u_ids
      first <- match(u_ids, rep_id)
      metadata <- metadata[first, , drop = FALSE]
      rownames(metadata) <- u_ids
    }
  }
  list(counts = counts, metadata = metadata, replicate_col = rep_col)
}

.remove_redundant_features <- function(metadata) {
  if (ncol(metadata) < 2L) {
    return(list(metadata = metadata, redundant_features = character()))
  }
  sigs <- lapply(metadata, function(col) {
    v <- tolower(trimws(as.character(col)))
    v[is.na(v)] <- ""
    match(v, unique(v))
  })
  to_remove <- character()
  cols <- colnames(metadata)
  for (i in seq_len(length(cols) - 1L)) {
    f1 <- cols[i]
    if (f1 %in% to_remove) next
    for (j in (i + 1L):length(cols)) {
      f2 <- cols[j]
      if (f2 %in% to_remove) next
      if (identical(sigs[[f1]], sigs[[f2]])) to_remove <- c(to_remove, f2)
    }
  }
  keep_cols <- setdiff(cols, to_remove)
  list(metadata = metadata[, keep_cols, drop = FALSE], redundant_features = to_remove)
}

.is_valid_categorical_cov <- function(v, is_tcga = FALSE, max_missing = 0.10, max_dom = 0.98) {
  vc <- trimws(as.character(v))
  is_miss <- is.na(vc) | vc == ""
  if (is_tcga) is_miss <- is_miss | tolower(vc) == "not reported"
  if (mean(is_miss) > max_missing) return(FALSE)
  nonmiss <- vc[!is_miss]
  if (length(unique(nonmiss)) < 2L) return(FALSE)
  tb <- table(nonmiss)
  if (max(tb) > max_dom * length(nonmiss)) return(FALSE)
  TRUE
}

.is_valid_continuous_cov <- function(v, max_missing = 0.10) {
  v_num <- suppressWarnings(as.numeric(as.character(v)))
  if (mean(!is.finite(v_num)) > max_missing) return(FALSE)
  fin <- v_num[is.finite(v_num)]
  if (length(unique(fin)) < 2L) return(FALSE)
  s <- stats::sd(fin)
  !is.na(s) && s > 1e-12
}

# Columns that describe the biology a study is about. They are never used as
# nuisance covariates by the automatic selection (pass them in `covariates`
# to regress them out deliberately): projecting out the condition removes the
# co-expression it drives.
.CONDITION_COL_PATTERN <- paste0(
  "(^|[._ ])(disease|condition|treatment|treated|genotype|phenotype|diagnosis|",
  "status|case|control|group|infection|exposure|stimulus|stimulation|drug|dose|",
  "strain|cell[._ ]?type|tumou?r|cancer|stage|grade|subtype|response|outcome)([._ ]|$)"
)

.is_missing_label <- function(v) {
  vc <- trimws(as.character(v))
  is.na(vc) | vc == "" | tolower(vc) %in% c("na", "n/a", "nan", "not reported", "not available")
}

# Pool factor levels with at most `min_level_n` samples into "other", so one
# rare level does not cost a design column (or remove the whole factor).
.pool_rare_levels <- function(v, min_level_n = 2L) {
  vc <- trimws(as.character(v))
  miss <- .is_missing_label(vc)
  tb <- table(vc[!miss])
  rare <- names(tb)[tb <= min_level_n]
  if (length(rare) >= 1L && length(rare) < length(tb)) vc[vc %in% rare] <- "other"
  vc[miss] <- NA_character_
  vc
}

.select_study_covariates <- function(metadata, group = "",
                                     columns_to_ignore = character(),
                                     max_missing = 0.10,
                                     max_levels = 20L,
                                     max_dom = 0.98,
                                     max_design_frac = 0.25) {
  empty_audit <- list(redundant_features = character(), dropped_columns = character(),
                      condition_columns = character(), budget_dropped = character())
  if (ncol(metadata) == 0L) {
    return(list(metadata = metadata, categorical_cols = character(),
                continuous_cols = character(), audit = empty_audit))
  }
  reserved <- c(columns_to_ignore, "lib.size", "norm.factors", "group", "sample_id")
  n <- nrow(metadata)
  cand_cat <- cand_cont <- cond_cols <- character()
  curated <- identical(group, "GTEx") || identical(group, "TCGA")

  if (curated) {
    # Curated lists for the two consortia.
    is_tcga <- identical(group, "TCGA")
    cc <- setdiff(if (is_tcga) .TCGA_CATEGORICAL_COVS else .GTEX_CATEGORICAL_COVS, reserved)
    ct <- setdiff(if (is_tcga) .TCGA_CONTINUOUS_COVS else .GTEX_CONTINUOUS_COVS, reserved)
    cand_cat <- Filter(function(col) .is_valid_categorical_cov(metadata[[col]], is_tcga = is_tcga,
                                                               max_missing = max_missing,
                                                               max_dom = max_dom),
                       intersect(cc, colnames(metadata)))
    cand_cont <- Filter(function(col) .is_valid_continuous_cov(metadata[[col]], max_missing),
                        intersect(ct, colnames(metadata)))
  } else {
    # General studies: technical-looking columns only.
    cols <- setdiff(colnames(metadata), reserved)
    tcga_regex <- paste(.TCGA_DROP_PATTERNS, collapse = "|")
    cols <- cols[!(cols %in% .CRAP_METADATA_COLS | grepl(tcga_regex, cols))]
    is_cond <- grepl(.CONDITION_COL_PATTERN, cols, ignore.case = TRUE)
    cond_cols <- cols[is_cond]
    for (col in cols[!is_cond]) {
      v <- metadata[[col]]
      miss <- .is_missing_label(v)
      if (mean(miss) > max_missing) next
      num <- suppressWarnings(as.numeric(as.character(v[!miss])))
      if (length(num) && all(is.finite(num)) && length(unique(num)) >= 10L) {
        # numeric with many values, whether stored as numbers or text
        if (.is_valid_continuous_cov(v, max_missing)) cand_cont <- c(cand_cont, col)
      } else if (.is_valid_categorical_cov(.pool_rare_levels(v), max_missing = max_missing,
                                           max_dom = max_dom)) {
        cand_cat <- c(cand_cat, col)
      }
    }
  }

  # Rare levels pooled; factors with too many levels (identifiers, free text)
  # dropped; exact duplicates removed.
  out <- metadata[, character(), drop = FALSE]
  kept_cat <- character()
  for (col in cand_cat) {
    vp <- .pool_rare_levels(metadata[[col]])
    k <- length(unique(vp[!is.na(vp)]))
    # curated batch columns may have many levels: only the df budget limits them
    if (k < 2L || (!curated && k - 1L > max_levels)) next
    out[[col]] <- vp
    kept_cat <- c(kept_cat, col)
  }
  red <- if (length(kept_cat) >= 2L) {
    .remove_redundant_features(out[, kept_cat, drop = FALSE])
  } else {
    list(metadata = out, redundant_features = character())
  }
  kept_cat <- setdiff(kept_cat, red$redundant_features)
  for (col in cand_cont) out[[col]] <- suppressWarnings(as.numeric(as.character(metadata[[col]])))
  kept_cont <- cand_cont

  # Degrees-of-freedom budget: a nuisance design using more than
  # `max_design_frac` of the samples leaves too little for the network. Drop the
  # factors with the most levels first.
  cost <- function(cat, cont) {
    sum(vapply(cat, function(col) length(unique(out[[col]][!is.na(out[[col]])])) - 1L,
               integer(1))) + length(cont)
  }
  budget <- max(1L, floor(max_design_frac * n))
  budget_dropped <- character()
  while (cost(kept_cat, kept_cont) > budget && length(kept_cat)) {
    lv <- vapply(kept_cat, function(col) length(unique(out[[col]][!is.na(out[[col]])])), integer(1))
    worst <- kept_cat[which.max(lv)]
    kept_cat <- setdiff(kept_cat, worst)
    budget_dropped <- c(budget_dropped, worst)
  }
  while (cost(kept_cat, kept_cont) > budget && length(kept_cont)) {
    budget_dropped <- c(budget_dropped, utils::tail(kept_cont, 1L))
    kept_cont <- utils::head(kept_cont, -1L)
  }
  if (length(budget_dropped)) {
    warning(sprintf(
      "Nuisance design would use more than %.0f%% of the %d samples; not adjusting for: %s. Pass `covariates` to choose the design yourself.",
      100 * max_design_frac, n, paste(budget_dropped, collapse = ", ")), call. = FALSE)
  }

  kept_all <- c(kept_cat, kept_cont)
  list(
    metadata = out[, kept_all, drop = FALSE],
    categorical_cols = kept_cat,
    continuous_cols = kept_cont,
    audit = list(redundant_features = red$redundant_features,
                 dropped_columns = setdiff(colnames(metadata), c(kept_all, cond_cols)),
                 condition_columns = cond_cols,
                 budget_dropped = budget_dropped)
  )
}

# Covariates named by the caller: keep those passing the same validity checks
# as the curated GTEx / TCGA lists (missingness, a single level, a dominant
# level), drop exact duplicates, and coerce the continuous ones to numeric.
.select_given_covariates <- function(metadata, categorical, continuous, max_missing = 0.10) {
  absent <- setdiff(c(categorical, continuous), colnames(metadata))
  if (length(absent)) {
    stop("covariates not found in the metadata: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  kept_cat <- Filter(function(col) .is_valid_categorical_cov(metadata[[col]], max_missing = max_missing),
                     categorical)
  kept_cont <- Filter(function(col) .is_valid_continuous_cov(metadata[[col]], max_missing = max_missing),
                      continuous)
  red <- if (length(kept_cat) >= 2L) {
    .remove_redundant_features(metadata[, kept_cat, drop = FALSE])
  } else {
    list(metadata = metadata[, kept_cat, drop = FALSE], redundant_features = character())
  }
  kept_cat <- colnames(red$metadata)
  dropped <- setdiff(c(categorical, continuous), c(kept_cat, kept_cont))
  if (length(dropped)) {
    message("covariates dropped (too much missing data, one level, a dominant level or ",
            "duplicate): ", paste(dropped, collapse = ", "))
  }
  out <- metadata[, c(kept_cat, kept_cont), drop = FALSE]
  for (col in kept_cont) out[[col]] <- suppressWarnings(as.numeric(as.character(out[[col]])))
  list(metadata = out, categorical_cols = kept_cat, continuous_cols = kept_cont,
       audit = list(redundant_features = red$redundant_features, dropped_columns = dropped))
}

.make_design_matrix <- function(metadata, columns_to_ignore = character(),
                                continuous_cols = character()) {
  reserved <- c(columns_to_ignore, "lib.size", "norm.factors", "group", "sample_id")
  cols <- setdiff(colnames(metadata), reserved)
  n <- nrow(metadata)
  valid_cols <- character()
  df_clean <- data.frame(row.names = rownames(metadata))
  for (col in cols) {
    if (col %in% continuous_cols) {
      v_num <- suppressWarnings(as.numeric(as.character(metadata[[col]])))
      fin <- is.finite(v_num)
      if (!any(fin)) next
      if (any(!fin)) v_num[!fin] <- stats::median(v_num[fin])
      s <- stats::sd(v_num)
      if (is.na(s) || s <= 1e-12) next
      df_clean[[col]] <- (v_num - mean(v_num)) / s
      valid_cols <- c(valid_cols, col)
    } else {
      vc <- trimws(as.character(metadata[[col]]))
      vc[is.na(vc) | vc == ""] <- "missing"
      if (length(unique(vc)) < 2L) next
      df_clean[[col]] <- factor(vc)
      valid_cols <- c(valid_cols, col)
    }
  }
  if (length(valid_cols) == 0L) {
    return(matrix(1, nrow = n, ncol = 1L,
                  dimnames = list(rownames(metadata), "(Intercept)")))
  }
  rhs <- paste(sprintf("`%s`", valid_cols), collapse = " + ")
  fml <- stats::as.formula(paste("~ 1 +", rhs))
  design <- stats::model.matrix(fml, data = df_clean)
  qr_d <- qr(design)
  design[, qr_d$pivot[seq_len(qr_d$rank)], drop = FALSE]
}

.run_vst_for_dataset <- function(counts, metadata, design) {
  log_cpm <- function(m) {
    lib <- colSums(m)
    lib[lib <= 0] <- 1
    out <- log2(1 + sweep(pmax(m, 0), 2L, lib / 1e6, "/"))
    dimnames(out) <- dimnames(counts)
    attr(out, "normalization") <- "log2_cpm"
    out
  }
  if (!requireNamespace("DESeq2", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    warning("DESeq2 / SummarizedExperiment not installed: using log2(1 + CPM) instead of ",
            "the DESeq2 variance-stabilizing transformation; results differ from a VST cache.",
            call. = FALSE)
    return(log_cpm(counts))
  }
  col_df <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (ncol(col_df) == 0L) {
    col_df <- data.frame(intercept_only = rep.int("all", ncol(counts)),
                         row.names = colnames(counts))
  } else {
    rownames(col_df) <- colnames(counts)
  }
  cnt_int <- round(pmax(as.matrix(counts), 0))
  storage.mode(cnt_int) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = cnt_int,
                                        colData = col_df,
                                        design = design)
  if (nrow(dds) < 100L) {
    vsd <- tryCatch(
      DESeq2::varianceStabilizingTransformation(dds, fitType = "mean", blind = FALSE),
      error = function(e) NULL
    )
    if (is.null(vsd)) {
      warning("DESeq2 variance-stabilizing transformation failed: using log2(1 + CPM).",
              call. = FALSE)
      return(log_cpm(cnt_int))
    }
  } else {
    nsub_use <- min(1000L, nrow(dds))
    vsd <- tryCatch(
      DESeq2::vst(dds, blind = FALSE, nsub = nsub_use),
      error = function(e) {
        DESeq2::varianceStabilizingTransformation(dds, fitType = "mean", blind = FALSE)
      }
    )
  }
  mat <- as.matrix(SummarizedExperiment::assay(vsd))
  storage.mode(mat) <- "double"
  dimnames(mat) <- dimnames(counts)
  attr(mat, "normalization") <- "vst"
  mat
}

.ols_residuals <- function(expr, design) {
  qr_x <- qr(design)
  r <- qr_x$rank
  Qx <- qr.Q(qr_x)[, seq_len(r), drop = FALSE]
  res <- expr - (expr %*% Qx) %*% t(Qx)
  dimnames(res) <- dimnames(expr)
  res
}

.detect_dataset_outliers <- function(resids, method = c("rpca", "mad"),
                                     crit = 0.99, min_keep = 10L,
                                     max_svd_dim = 100L) {
  method <- match.arg(method)
  n <- ncol(resids)
  if (n <= min_keep) return(rep(TRUE, n))

  if (method == "rpca" && requireNamespace("rrcov", quietly = TRUE)) {
    xc <- sweep(resids, 1L, rowMeans(resids), "-")
    s <- svd(xc, nu = 0L)
    r_eff <- sum(s$d > 1e-8)
    if (r_eff < 3L) return(rep(TRUE, n))
    q <- min(r_eff, max_svd_dim)
    k_use <- min(20L, max(2L, floor((n - 1L) / 2L)), q - 1L)
    scores <- s$v[, seq_len(q), drop = FALSE] %*% diag(s$d[seq_len(q)], nrow = q, ncol = q)
    keep <- tryCatch({
      rpca <- rrcov::PcaGrid(scores, k = k_use, crit.pca.distances = crit)
      as.logical(rpca@flag)
    }, error = function(e) {
      warning("PcaGrid failed (", conditionMessage(e), "); falling back to MAD PCA outlier check",
              call. = FALSE)
      NULL
    })
    if (!is.null(keep) && length(keep) == n && sum(keep) >= min_keep) {
      return(keep)
    }
    if (!is.null(keep)) {
      warning(sprintf("Outlier filter retained %d/%d samples (< %d); keeping all samples",
                      sum(keep), n, min_keep), call. = FALSE)
      return(rep(TRUE, n))
    }
  }

  if (method == "rpca" && !requireNamespace("rrcov", quietly = TRUE)) {
    warning("rrcov not installed: using the MAD PCA outlier check instead of robust PCA ",
            "(outlier_method = \"rpca\").", call. = FALSE)
  }
  qc <- detect_sample_outliers(resids, n_pcs = 5L, z_threshold = 3.5)
  keep <- !(colnames(resids) %in% qc$outliers)
  if (sum(keep) < min_keep) return(rep(TRUE, n))
  keep
}

.annotate_human_genes <- function(ensembl_ids_raw) {
  ensembl_id <- .strip_ensembl_version(ensembl_ids_raw)
  mapped <- rep.int("", length(ensembl_id))
  if (requireNamespace("AnnotationDbi", quietly = TRUE) &&
      requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    syms <- tryCatch(
      suppressMessages(
        AnnotationDbi::mapIds(
          org.Hs.eg.db::org.Hs.eg.db,
          keys = unique(ensembl_id),
          column = "SYMBOL",
          keytype = "ENSEMBL",
          multiVals = "first"
        )
      ),
      error = function(e) NULL
    )
    if (!is.null(syms)) {
      m <- unname(syms[ensembl_id])
      m[is.na(m)] <- ""
      mapped <- m
    }
  }
  list(ensembl_id = ensembl_id,
       ensembl_id_raw = as.character(ensembl_ids_raw),
       symbol = mapped)
}

.compute_pca_summary <- function(mat, max_pcs = 10L) {
  xc <- sweep(mat, 1L, rowMeans(mat), "-")
  k_max <- min(max_pcs, nrow(xc), ncol(xc))
  s <- svd(xc, nu = 0L, nv = k_max)
  tot <- sum(s$d^2)
  pve <- if (tot > 0) (s$d^2) / tot else rep(0, length(s$d))
  k <- min(max_pcs, length(s$d))
  pcs <- diag(s$d[seq_len(k)], nrow = k, ncol = k) %*% t(s$v[, seq_len(k), drop = FALSE])
  rownames(pcs) <- paste0("PC", seq_len(k))
  colnames(pcs) <- colnames(mat)
  list(pve = pve[seq_len(k)], pcs = pcs)
}

.coerce_raw_study_input <- function(raw_obj, id = NULL) {
  if (is.list(raw_obj) && !is.data.frame(raw_obj) && !is.null(raw_obj$counts)) {
    counts <- raw_obj$counts
    meta <- if (!is.null(raw_obj$metadata)) raw_obj$metadata else data.frame(row.names = colnames(counts))
    return(list(
      id = if (is.null(id)) (raw_obj$id %||% "STUDY") else id,
      source = raw_obj$source %||% "custom",
      count_type = raw_obj$count_type,
      counts = as.matrix(counts),
      metadata = as.data.frame(meta, stringsAsFactors = FALSE)
    ))
  }
  if (inherits(raw_obj, "SummarizedExperiment") || inherits(raw_obj, "DGEList")) {
    inp <- .extract_expr_input(raw_obj)
    meta <- if (!is.null(inp$col_data)) inp$col_data else data.frame(row.names = colnames(inp$expr))
    return(list(
      id = if (is.null(id)) "STUDY" else id,
      source = class(raw_obj)[1L],
      counts = inp$expr,
      metadata = meta
    ))
  }
  if (is.matrix(raw_obj)) {
    meta <- data.frame(row.names = colnames(raw_obj))
    return(list(id = if (is.null(id)) "STUDY" else id, source = "matrix",
                counts = raw_obj, metadata = meta))
  }
  stop("raw_obj must be from download_expression_dataset(), SummarizedExperiment, DGEList, matrix, or list(counts, metadata)",
       call. = FALSE)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

#' Filter, normalize and residualize an RNA-seq study
#'
#' Runs the processing steps of the dataset cache in order: keep control
#' samples (optional), sum technical replicates, drop low-count and
#' mitochondrial genes, choose nuisance covariates, normalize with the `DESeq2`
#' variance-stabilizing transform (`log1p_cpm` when `DESeq2` is not installed),
#' remove outlier samples (robust PCA or MAD), project out the covariates with
#' [project_fixed_effects()], and map Ensembl ids to gene symbols (optional).
#'
#' Automatic nuisance covariates (when `covariates = NULL`): GTEx and TCGA use
#' curated column lists. Other studies use every metadata column that looks
#' technical. Columns whose names describe the biology (disease, condition,
#' treatment, genotype, cell type, ...) are never regressed out; they are
#' listed in `qc$condition_columns`. Numeric columns with 10 or more distinct
#' values, including numbers stored as text, are continuous. Factor levels
#' with 2 or fewer samples are pooled into "other". A factor is dropped when
#' more than 10% of samples are missing, it has one level, one level holds
#' more than 98% of samples, or it has more than 20 levels (identifiers, free
#' text). If the design would use more than a quarter of the samples, the
#' factors with the most levels are dropped, with a warning
#' (`qc$budget_dropped`). Samples are summed only over explicit technical
#' replicate columns; several samples per individual are kept, with a warning.
#' Automatic selection cannot know a study's design: check `qc` and pass
#' `covariates` when it matters.
#'
#' The returned `"gensbm_dataset"` object can be passed directly into
#' [fit_expression_network()], [cv_expression_network()], or
#' [detect_sample_outliers()].
#'
#' @param raw_obj Object from [download_expression_dataset()], a
#'   `SummarizedExperiment`, `DGEList`, count matrix, or `list(counts, metadata)`.
#' @param id Optional study identifier.
#' @param group Study group determining covariate curation rules (e.g. `"GTEx"`,
#'   `"TCGA"`, or `""` for general heuristic curation).
#' @param tissue Optional tissue annotation string.
#' @param name Optional descriptive study title.
#' @param columns_to_ignore Character vector of metadata columns excluded from
#'   nuisance adjustment.
#' @param control_only Whether to filter to control/normal-tissue
#'   samples using known clinical metadata columns (default `TRUE`).
#' @param remove_outliers Whether to remove sample outliers detected on
#'   first-pass residuals before final VST + QR projection (default `TRUE`).
#' @param outlier_method Outlier detector: `"rpca"` (uses `rrcov::PcaGrid()` on
#'   thin-SVD scores when installed) or `"mad"` ([detect_sample_outliers()]).
#' @param outlier_crit Quantile threshold passed to `rrcov::PcaGrid()` when
#'   `outlier_method = "rpca"` (default `0.99`).
#' @param min_max_cpm A gene is kept when its largest CPM over samples is at
#'   least this (default `1`).
#' @param min_mean_cpm Minimum mean CPM across samples required to retain a gene
#'   (default `5`).
#' @param drop_mt Whether to exclude human mitochondrial genes (default
#'   `TRUE`).
#' @param annotate_genes Whether to map Ensembl IDs to HGNC symbols via
#'   `org.Hs.eg.db` when available (default `TRUE`). Or a function taking the
#'   gene IDs and returning `list(ensembl_id, ensembl_id_raw, symbol)`, for
#'   other organisms.
#' @param covariates Optional character vector of metadata columns to use as
#'   the nuisance design, instead of the automatic selection. Columns still
#'   pass the validity checks (at most 10% missing, two or more levels, no
#'   level above 98%); exact duplicates are dropped.
#' @param continuous_covariates Subset of `covariates` treated as continuous
#'   (standardized); the rest are factors.
#' @param min_mean_count Minimum mean raw count required to retain a gene
#'   (default `0`, off).
#' @param max_low_cpm_prop Maximum fraction of samples in which a gene may have
#'   CPM below `min_max_cpm` (default `1`, off).
#' @param drop_genes Optional gene IDs to remove, or a function taking the gene
#'   IDs and returning one logical per gene (`TRUE` = drop); e.g. mitochondrial
#'   genes of another organism.
#' @return An object of class `"gensbm_dataset"` containing `projected`
#'   (`N x df_resid`), `vst`, `residuals`, `counts`, `design`, `metadata`,
#'   `genes`, `df_resid`, `n_genes`, `n_samples`, `n_outliers_removed`, `pca`,
#'   and `qc`. `qc` records the methods actually used (`normalization`, `cpm`,
#'   `outlier_method`, `covariate_selection`) and `design_columns`: missing
#'   optional packages change them, with a warning (log2 CPM without DESeq2,
#'   library-size CPM without edgeR, MAD outliers without rrcov).
#' @export
#' @examples
#' set.seed(1)
#' cnt <- matrix(rpois(40 * 24, lambda = 80), nrow = 40, ncol = 24,
#'               dimnames = list(paste0("G", 1:40), paste0("S", 1:24)))
#' meta <- data.frame(batch = rep(c("B1", "B2"), each = 12),
#'                    row.names = colnames(cnt))
#' ds <- residualize_expression_dataset(
#'   list(counts = cnt, metadata = meta),
#'   id = "DEMO", remove_outliers = FALSE, min_max_cpm = 0, min_mean_cpm = 0,
#'   drop_mt = FALSE, annotate_genes = FALSE
#' )
#' ds
residualize_expression_dataset <- function(raw_obj,
                                           id = NULL,
                                           group = "",
                                           tissue = "",
                                           name = NULL,
                                           columns_to_ignore = character(),
                                           control_only = TRUE,
                                           remove_outliers = TRUE,
                                           outlier_method = c("rpca", "mad"),
                                           outlier_crit = 0.99,
                                           min_max_cpm = 1,
                                           min_mean_cpm = 5,
                                           drop_mt = TRUE,
                                           annotate_genes = TRUE,
                                           covariates = NULL,
                                           continuous_covariates = character(),
                                           min_mean_count = 0,
                                           max_low_cpm_prop = 1,
                                           drop_genes = NULL) {
  outlier_method <- match.arg(outlier_method)
  if (!is.null(covariates) && !is.character(covariates)) {
    stop("covariates must be NULL or a character vector of metadata columns", call. = FALSE)
  }
  if (length(setdiff(continuous_covariates, covariates))) {
    stop("continuous_covariates must be a subset of covariates", call. = FALSE)
  }
  select_covs <- function(meta) {
    if (is.null(covariates)) {
      return(.select_study_covariates(meta, group = group, columns_to_ignore = cols_ignore))
    }
    .select_given_covariates(meta, setdiff(covariates, continuous_covariates),
                             continuous_covariates)
  }
  raw <- .coerce_raw_study_input(raw_obj, id = id)
  id <- raw$id
  counts <- raw$counts
  metadata <- raw$metadata
  if (is.null(rownames(counts))) rownames(counts) <- paste0("G", seq_len(nrow(counts)))
  if (is.null(colnames(counts))) colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  metadata <- .align_metadata_to_samples(metadata, colnames(counts), what = "metadata",
                                         on_mismatch = "relabel")

  raw_n_genes <- nrow(counts)
  raw_n_samples <- ncol(counts)

  extra_ignore <- if (identical(group, "GTEx") || identical(group, "TCGA")) {
    character()
  } else {
    .CRAP_METADATA_COLS
  }
  cols_ignore <- unique(c(columns_to_ignore, extra_ignore))

  sub_res <- .filter_tissue_subtypes(id, counts, metadata, group = group)
  ctrl_res <- if (isTRUE(control_only)) {
    .filter_control_samples(sub_res$counts, sub_res$metadata)
  } else {
    sub_res
  }
  rep_res <- .sum_technical_replicates(ctrl_res$counts, ctrl_res$metadata)
  cnt <- rep_res$counts
  meta <- rep_res$metadata

  # Drop all-zero genes then screen CPM
  nz <- rowSums(cnt) > 0
  if (any(!nz)) cnt <- cnt[nz, , drop = FALSE]

  has_edger <- requireNamespace("edgeR", quietly = TRUE)
  if (!has_edger) {
    warning("edgeR not installed: gene filters use library-size CPM instead of TMM CPM.",
            call. = FALSE)
  }
  compute_cpm <- function(m) {
    if (has_edger) {
      dge <- edgeR::DGEList(counts = m)
      dge <- edgeR::calcNormFactors(dge)
      return(edgeR::cpm(dge))
    }
    lib <- colSums(m)
    lib[lib <= 0] <- 1
    sweep(pmax(m, 0), 2L, lib / 1e6, "/")
  }

  cpm_mat <- compute_cpm(cnt)
  keep_g <- (apply(cpm_mat, 1L, max) >= min_max_cpm) & (rowMeans(cpm_mat) >= min_mean_cpm) &
    (rowMeans(cnt) >= min_mean_count) & (rowMeans(cpm_mat < min_max_cpm) <= max_low_cpm_prop)
  if (isTRUE(drop_mt)) {
    keep_g <- keep_g & !(.strip_ensembl_version(rownames(cnt)) %in% .MT_GENE_IDS)
  }
  if (!is.null(drop_genes)) {
    drop_g <- if (is.function(drop_genes)) as.logical(drop_genes(rownames(cnt))) else
      rownames(cnt) %in% drop_genes
    if (length(drop_g) != nrow(cnt) || anyNA(drop_g)) {
      stop("drop_genes must be gene IDs or a function returning one logical per gene",
           call. = FALSE)
    }
    keep_g <- keep_g & !drop_g
  }
  cnt <- cnt[keep_g, , drop = FALSE]
  if (nrow(cnt) < 2L) {
    stop("Fewer than 2 genes passed expression filtering in ", id, call. = FALSE)
  }

  if (identical(group, "GTEx") && id == "BLOOD") {
    # hemoglobin genes (HBB, HBA1, HBA2) dominate whole-blood libraries
    hb <- .strip_ensembl_version(rownames(cnt)) %in%
      c("ENSG00000244734", "ENSG00000206172", "ENSG00000188536")
    cnt <- cnt[!hb, , drop = FALSE]
  } else if (identical(group, "GTEx") && id == "STOMACH" && nrow(cnt) > 1L) {
    # one gene dominates GTEx stomach libraries (as in the original expVar cache)
    cnt <- cnt[-which.max(apply(cnt, 1L, max)), , drop = FALSE]
  }

  mean_cpm <- rowMeans(compute_cpm(cnt))
  cov_sel <- select_covs(meta)
  meta_1 <- cov_sel$metadata
  cont_1 <- cov_sel$continuous_cols

  design_1 <- .make_design_matrix(meta_1, columns_to_ignore = cols_ignore,
                                  continuous_cols = cont_1)
  vst_1 <- .run_vst_for_dataset(cnt, meta_1, design_1)
  norm_method <- attr(vst_1, "normalization") %||% "vst"
  resids_1 <- .ols_residuals(vst_1, design_1)

  keep_samples <- if (isTRUE(remove_outliers)) {
    .detect_dataset_outliers(resids_1, method = outlier_method, crit = outlier_crit)
  } else {
    rep(TRUE, ncol(cnt))
  }
  n_outliers <- sum(!keep_samples)

  cnt_clean <- cnt[, keep_samples, drop = FALSE]
  var_cnt_c <- rowSums((cnt_clean - rowMeans(cnt_clean))^2)
  keep_var <- is.finite(var_cnt_c) & (var_cnt_c > 1e-12)
  if (!all(keep_var)) {
    cnt_clean <- cnt_clean[keep_var, , drop = FALSE]
    mean_cpm <- rowMeans(compute_cpm(cnt_clean))
  }
  meta_sub <- meta[keep_samples, , drop = FALSE]
  if (n_outliers > 0L) {
    cov_clean <- select_covs(meta_sub)
    cov_sel <- cov_clean
    meta_clean <- cov_clean$metadata
    cont_clean <- cov_clean$continuous_cols
  } else {
    meta_clean <- meta_1
    cont_clean <- cont_1
  }
  cat_clean <- setdiff(colnames(meta_clean), cont_clean)
  design_clean <- .make_design_matrix(meta_clean, columns_to_ignore = cols_ignore,
                                      continuous_cols = cont_clean)

  if (n_outliers == 0L && identical(dim(design_clean), dim(design_1)) &&
      identical(colnames(design_clean), colnames(design_1))) {
    # Reuse the first-pass VST, restricted to genes that survived the
    # zero-variance filter on the cleaned counts.
    vst_clean <- vst_1[rownames(cnt_clean), , drop = FALSE]
  } else {
    vst_clean <- .run_vst_for_dataset(cnt_clean, meta_clean, design_clean)
    norm_method <- attr(vst_clean, "normalization") %||% "vst"
  }
  attr(vst_clean, "normalization") <- NULL

  residuals_clean <- .ols_residuals(vst_clean, design_clean)

  proj <- project_fixed_effects(vst_clean, design = design_clean, transform = "none")
  annot <- if (is.function(annotate_genes)) {
    annotate_genes(rownames(cnt_clean))
  } else if (isTRUE(annotate_genes)) {
    .annotate_human_genes(rownames(cnt_clean))
  } else {
    list(ensembl_id = .strip_ensembl_version(rownames(cnt_clean)),
         ensembl_id_raw = rownames(cnt_clean),
         symbol = rep.int("", nrow(cnt_clean)))
  }

  var_vst <- rowSums((vst_clean - rowMeans(vst_clean))^2) / max(1L, ncol(vst_clean) - 1L)
  genes_df <- data.frame(
    ensembl_id = annot$ensembl_id,
    ensembl_id_raw = annot$ensembl_id_raw,
    symbol = annot$symbol,
    mean_cpm = as.numeric(mean_cpm),
    var_vst = as.numeric(var_vst),
    var_resid = as.numeric(proj$resid_var),
    r2_fixed = as.numeric(proj$r2_fixed),
    stringsAsFactors = FALSE
  )

  structure(
    list(
      id = id,
      name = name %||% id,
      source = raw$source,
      group = group,
      tissue = tissue,
      count_type = raw$count_type %||%
        (if (identical(raw$source, "recount3")) "rescaled_40M" else "unknown"),
      counts = cnt_clean,
      vst = vst_clean,
      residuals = residuals_clean,
      projected = proj$raw_residuals,
      design = design_clean,
      metadata = meta_clean,
      genes = genes_df,
      df_resid = as.integer(proj$df_resid),
      n_genes = nrow(cnt_clean),
      n_samples = ncol(cnt_clean),
      n_outliers_removed = as.integer(n_outliers),
      pca = list(
        vst = .compute_pca_summary(vst_clean),
        resid = .compute_pca_summary(residuals_clean)
      ),
      qc = list(
        raw_genes = raw_n_genes,
        raw_samples = raw_n_samples,
        filtered_genes = nrow(cnt_clean),
        filtered_samples = ncol(cnt_clean),
        outliers_removed = as.integer(n_outliers),
        covariates_kept = colnames(meta_clean),
        categorical_covariates = cat_clean,
        continuous_covariates = cont_clean,
        replicate_col = rep_res$replicate_col,
        normalization = norm_method,
        cpm = if (has_edger) "tmm" else "library_size",
        outlier_method = if (!isTRUE(remove_outliers)) "none" else if (
          outlier_method == "rpca" && requireNamespace("rrcov", quietly = TRUE)) "rpca" else "mad",
        covariate_selection = if (is.null(covariates)) "heuristic" else "given",
        condition_columns = cov_sel$audit$condition_columns %||% character(),
        budget_dropped = cov_sel$audit$budget_dropped %||% character(),
        design_columns = ncol(design_clean)
      ),
      created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    ),
    class = "gensbm_dataset"
  )
}

#' @noRd
#' @export
print.gensbm_dataset <- function(x, ...) {
  cat(sprintf(
    "<gensbm_dataset '%s': %d genes x %d samples -> %d df_resid (%s), outliers removed = %d, covariates = %d>\n",
    x$id, x$n_genes, x$n_samples, x$df_resid,
    .classify_sample_regime(x$df_resid), x$n_outliers_removed,
    length(x$qc$covariates_kept)
  ))
  invisible(x)
}

.summarize_cached_dataset <- function(obj, rds_path) {
  size_mb <- round(file.info(rds_path)$size / (1024^2), 2)
  data.frame(
    id = obj$id,
    source = obj$source,
    group = obj$group,
    tissue = obj$tissue,
    n_genes = obj$n_genes,
    n_samples = obj$n_samples,
    df_resid = obj$df_resid,
    regime = .classify_sample_regime(obj$df_resid),
    outliers_removed = obj$n_outliers_removed,
    n_covariates = length(obj$qc$covariates_kept),
    covariates = paste(obj$qc$covariates_kept, collapse = ";"),
    n_symbols_mapped = sum(nzchar(obj$genes$symbol)),
    rds_path = rds_path,
    size_mb = size_mb,
    created_at = obj$created_at,
    stringsAsFactors = FALSE
  )
}

.write_cache_manifest <- function(cache_dir) {
  proc_dir <- file.path(cache_dir, "processed")
  rds_files <- sort(list.files(proc_dir, pattern = "\\.rds$", full.names = TRUE))
  if (length(rds_files) == 0L) {
    empty_df <- data.frame(
      id = character(), source = character(), group = character(),
      tissue = character(), n_genes = integer(), n_samples = integer(),
      df_resid = integer(), regime = character(), outliers_removed = integer(),
      n_covariates = integer(), covariates = character(),
      n_symbols_mapped = integer(), rds_path = character(),
      size_mb = numeric(), created_at = character(),
      stringsAsFactors = FALSE
    )
    utils::write.csv(empty_df, file.path(cache_dir, "manifest.csv"), row.names = FALSE)
    return(empty_df)
  }
  rows <- lapply(rds_files, function(f) .summarize_cached_dataset(readRDS(f), f))
  manifest <- do.call(rbind, rows)
  manifest <- manifest[order(manifest$df_resid), , drop = FALSE]
  rownames(manifest) <- NULL
  utils::write.csv(manifest, file.path(cache_dir, "manifest.csv"), row.names = FALSE)
  manifest
}

#' Download, process and cache public expression studies
#'
#' Downloads the chosen studies of [expression_dataset_catalog()] from
#' `recount3` or `ExpressionAtlas` (or reuses cached raw `.rds` files), runs
#' [residualize_expression_dataset()] on each, saves the `"gensbm_dataset"`
#' objects under `<cache_dir>/processed/<id>.rds`, and writes
#' `<cache_dir>/manifest.csv`.
#'
#' @param ids Optional character vector of study IDs overriding `preset`.
#' @param preset Catalog preset (`"curated"`, `"extra"`, `"all"`, `"recount3"`,
#'   or `"EA"`). Defaults to `"curated"`.
#' @param cache_dir Cache root directory (defaults to
#'   `tools::R_user_dir("gensbm", "cache")`).
#' @param catalog_path Optional custom catalog CSV path.
#' @param keep_raw Keep raw downloaded counts in `<cache_dir>/raw/`
#'   (default `TRUE`).
#' @param force Re-download raw data even if present (default `FALSE`).
#' @param reprocess Re-run preprocessing/residualization from raw cache
#'   even if processed `.rds` already exists (default `FALSE`).
#' @param control_only,remove_outliers,outlier_method,... Forwarded to
#'   [residualize_expression_dataset()].
#' @return A list with `manifest` (`data.frame`) and `failed` (character vector of
#'   IDs that errored), invisibly.
#' @export
#' @examples
#' \dontrun{
#' res <- build_expression_cache(ids = c("STAD", "LIHC"))
#' list_cached_expression()
#' }
build_expression_cache <- function(ids = NULL,
                                   preset = "curated",
                                   cache_dir = NULL,
                                   catalog_path = NULL,
                                   keep_raw = TRUE,
                                   force = FALSE,
                                   reprocess = FALSE,
                                   control_only = TRUE,
                                   remove_outliers = TRUE,
                                   outlier_method = c("rpca", "mad"),
                                   ...) {
  outlier_method <- match.arg(outlier_method)
  if (is.null(cache_dir)) cache_dir <- .default_cache_dir()

  catalog <- expression_dataset_catalog(catalog_path = catalog_path)
  if (!is.null(ids) && length(ids) > 0L) {
    ids <- unique(as.character(ids))
    unknown <- setdiff(ids, catalog$id)
    if (length(unknown) > 0L) {
      stop("Unknown dataset ID(s) in catalog: ", paste(unknown, collapse = ", "),
           call. = FALSE)
    }
    selected <- catalog[match(ids, catalog$id), , drop = FALSE]
  } else {
    selected <- expression_dataset_catalog(preset = preset, catalog_path = catalog_path)
  }
  if (nrow(selected) == 0L) {
    stop("No datasets matched selection criteria", call. = FALSE)
  }

  raw_dir <- file.path(cache_dir, "raw")
  proc_dir <- file.path(cache_dir, "processed")
  for (d in c(cache_dir, raw_dir, proc_dir)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  failed <- character()
  for (i in seq_len(nrow(selected))) {
    row <- selected[i, , drop = FALSE]
    id <- row$id
    proc_path <- file.path(proc_dir, paste0(id, ".rds"))
    if (!isTRUE(force) && !isTRUE(reprocess) && file.exists(proc_path)) {
      message(sprintf("(%d/%d) %s: using cached %s", i, nrow(selected), id, proc_path))
      next
    }

    ok <- tryCatch({
      raw_obj <- download_expression_dataset(
        id = id, source = row$source, cache_dir = cache_dir,
        force = force, catalog_path = catalog_path
      )
      ds <- residualize_expression_dataset(
        raw_obj,
        id = id,
        group = row$group,
        tissue = row$tissue,
        name = row$name,
        columns_to_ignore = .parse_ignored_columns(row$columns_to_ignore),
        control_only = control_only,
        remove_outliers = remove_outliers,
        outlier_method = outlier_method,
        ...
      )
      tmp_proc <- paste0(proc_path, ".tmp")
      saveRDS(ds, file = tmp_proc, compress = "gzip")
      file.rename(tmp_proc, proc_path)
      if (!isTRUE(keep_raw)) {
        raw_path <- file.path(raw_dir, paste0(id, ".rds"))
        if (file.exists(raw_path)) unlink(raw_path)
      }
      TRUE
    }, error = function(e) {
      message(sprintf("  !! FAILED %s: %s", id, conditionMessage(e)))
      FALSE
    })
    if (!isTRUE(ok)) failed <- c(failed, id)
  }

  manifest <- .write_cache_manifest(cache_dir = cache_dir)
  if (length(failed) > 0L) {
    warning(sprintf("Failed datasets (%d): %s", length(failed), paste(failed, collapse = ", ")),
            call. = FALSE)
  }
  invisible(list(manifest = manifest, failed = failed))
}

#' List the processed datasets in the cache
#'
#' @param cache_dir Cache root directory (defaults to
#'   `tools::R_user_dir("gensbm", "cache")`).
#' @return A `data.frame` summarizing cached datasets in `<cache_dir>/manifest.csv`.
#' @export
#' @examples
#' tmp_cache <- tempfile("gensbm_cache_")
#' list_cached_expression(cache_dir = tmp_cache)
list_cached_expression <- function(cache_dir = NULL) {
  if (is.null(cache_dir)) cache_dir <- .default_cache_dir()
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(cache_dir, "manifest.csv")
  if (!file.exists(manifest_path)) {
    return(.write_cache_manifest(cache_dir = cache_dir))
  }
  utils::read.csv(manifest_path, stringsAsFactors = FALSE)
}

#' Load a processed dataset from the cache
#'
#' @param id Study identifier cached under `<cache_dir>/processed/<id>.rds`.
#' @param cache_dir Cache root directory (defaults to
#'   `tools::R_user_dir("gensbm", "cache")`).
#' @return A `"gensbm_dataset"` object.
#' @export
#' @examples
#' \dontrun{
#' ds <- load_cached_expression("STAD")
#' net <- fit_expression_network(ds)
#' }
load_cached_expression <- function(id, cache_dir = NULL) {
  if (is.null(cache_dir)) cache_dir <- .default_cache_dir()
  path <- file.path(cache_dir, "processed", paste0(id, ".rds"))
  if (!file.exists(path)) {
    stop(sprintf("Cached dataset '%s' not found at %s", id, path), call. = FALSE)
  }
  readRDS(path)
}
