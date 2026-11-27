# Developing gensbm

Guide for building, testing, documenting, extending, and releasing
`gensbm`.

## 1. Prerequisites & Environment

- **R**: `R >= 4.1.0`.
- **Core dependency**: Local or installed
  [`rgraphtool`](https://github.com/diogro/rgraphtool) (`>= 0.5.0`)
  built with C++23 support.
- **Recommended dev tools**: `roxygen2`, `testthat (>= 3.0.0)`,
  `devtools`, `pkgdown`, `knitr`, `rmarkdown`, `ggplot2`, `corpcor`.
- **Optional Bioconductor / QC packages** (only needed for optional
  adapters and online dataset downloads): `SummarizedExperiment`,
  `DESeq2`, `edgeR`, `recount3`, `ExpressionAtlas`, `rrcov`,
  `AnnotationDbi`, `org.Hs.eg.db`.
- If packages live in a custom user library (e.g.
  `/dados/home/melo/R/x86_64-pc-linux-gnu-library/4.5`), set
  `R_LIBS_USER` explicitly when invoking `R` or `Rscript`:

``` bash
export R_LIBS_USER=/dados/home/melo/R/x86_64-pc-linux-gnu-library/4.5
```

## 2. Repository Layout

```text
gensbm/
├── R/                  # Statistical, network, DE, CILP, cache, and plotting modules
├── data/               # Bundled .rda datasets (example_expression, tcga_brca_example)
├── inst/extdata/       # Curated public RNA-seq dataset catalog (datasets.csv)
├── man/                # Generated Rd files (do not edit by hand; managed by roxygen2)
├── tests/testthat/     # Unit & integration tests (all fast offline fixtures)
├── vignettes/          # Long-form workflows rendered to docs/articles/
├── pkgdown/            # Site build script (build_site.R) and CSS overrides
├── _pkgdown.yml        # Navigation, reference grouping, and article index
├── ROADMAP.md          # Milestone tracker
├── NEWS.md             # Release notes
├── AGENTS.md           # Agent/contributor pitfalls and invariants
└── DEVELOPMENT.md      # This file
```

## 3. Common Development Workflows

### Regenerate documentation & NAMESPACE

``` bash
Rscript -e 'roxygen2::roxygenise(); roxygen2::roxygenise()'
```

### Install locally

``` bash
R CMD INSTALL --library="$R_LIBS_USER" .
```

### Run tests

Always ensure `gensbm` is loaded (either via
[`library(gensbm)`](https://github.com/diogro/gensbm) before
`test_dir()` or via
[`testthat::test_local()`](https://testthat.r-lib.org/reference/test_package.html)):

``` bash
# Single test file (e.g., assortativity, de, cilp)
Rscript -e 'library(gensbm); testthat::test_dir("tests/testthat", filter = "^cilp$", stop_on_failure = TRUE)'

# Full test suite
Rscript -e 'library(gensbm); testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'
```

### Build tarball and run full `R CMD check`

Always run tarball builds inside `/tmp` so no build artifacts pollute
the git working tree, and `cd` back before deleting the temporary
folder:

``` bash
mkdir -p /tmp/gensbm_check && (
  cd /tmp/gensbm_check &&
  R CMD build /home/melo/projects/gensbm &&
  R CMD check --no-manual gensbm_*.tar.gz
) && rm -rf /tmp/gensbm_check
```

Target: `Status: OK` (`0 errors`, `0 warnings`, `0 notes`).

### Rebuild and validate the `pkgdown` website

``` bash
Rscript pkgdown/build_site.R         # full rebuild into docs/
Rscript pkgdown/build_site.R --lazy  # fast incremental rebuild
Rscript -e 'pkgdown::check_pkgdown()'
```

After rendering vignettes, verify every expected plot exists as a
non-empty PNG under `docs/articles/<article>_files/figure-html/` and
inspect newly added figures visually for subtitle/label clipping or
blank legend levels.

## 4. Extending `gensbm` Safely

1.  **Keep statistical inference vectorised & self-contained**: Use base
    R QR/SVD, exact rotations, closed-form empirical Bayes / sandwich
    estimators, and `rgraphtool` graph/SBM primitives. Never add
    required Bioconductor imports.
2.  **Return consistent S3 objects**: Provide concise `print.<class>()`
    and `plot.<class>()` methods alongside dedicated `plot_*()`
    entrypoints. Keep input `expr` alignment handled cleanly via
    `.align_expr_network()` or `.extract_expr_input()`.
3.  **Wire new features into docs & checks**:
    - Add runnable `@examples` using `example_expression` or
      `tcga_brca_example` (under `< 5s` check budget).
    - Add unit tests verifying exact mathematical identities against
      reference calculations (e.g.,
      [`rgraphtool::assortativity()`](https://diogro.github.io/rgraphtool/reference/topology.html),
      full sandwich covariance) plus null calibration tests before
      running `R CMD check`.
    - Update `_pkgdown.yml`, `NEWS.md`, `ROADMAP.md`, `DESCRIPTION`
      `Version`, and relevant vignettes.

## 5. Pre-Commit Checklist

- [ ]
  [`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html)
  produces no unresolved topic warnings.
- [ ] `testthat::test_dir("tests/testthat", stop_on_failure = TRUE)`
  passes with `0` failures, `0` warnings, `0` skips.
- [ ] `R CMD check --no-manual` reports `Status: OK` (`0` errors, `0`
  warnings, `0` notes).
- [ ] `Rscript pkgdown/build_site.R` and
  [`pkgdown::check_pkgdown()`](https://pkgdown.r-lib.org/reference/check_pkgdown.html)
  succeed with no broken links or missing reference topics.
- [ ] Rendered vignette figures have been checked and no temporary files
  remain in the repo root.
