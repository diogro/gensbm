# Gene Ontology gene sets for any species with an annotation package

Builds the `gene_sets` input of
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
from a Bioconductor organism annotation package (`org.Hs.eg.db` for
human, `org.Mm.eg.db` for mouse, `org.Dm.eg.db` for Drosophila, and so
on).
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
itself has no built-in terms and is not tied to a species: any
term-to-gene table works, and this helper makes one from GO.

## Usage

``` r
go_gene_sets(
  genes,
  org_db,
  keytype = NULL,
  ontology = "BP",
  ancestors = TRUE,
  term_names = TRUE
)
```

## Arguments

- genes:

  Gene identifiers to annotate, usually `rownames(expr)`, a
  `"gensbm_network"`, or a `"gensbm_functional_modules"` fit (their
  genes are used).

- org_db:

  An `OrgDb` object, or the name of its package, such as
  `"org.Dm.eg.db"`. The package must be installed.

- keytype:

  The kind of identifier in `genes`, one of
  `AnnotationDbi::keytypes(org_db)` (for example `"SYMBOL"`,
  `"ENSEMBL"`, `"FLYBASE"`). With `NULL` (default) the keytype matching
  most of `genes` is used, and a message says which.

- ontology:

  GO branches to keep: any of `"BP"` (biological process, the default),
  `"MF"` (molecular function) and `"CC"` (cellular component).

- ancestors:

  If `TRUE` (default), a gene annotated to a term also belongs to every
  ancestor of that term, as is usual for enrichment. If `FALSE`, only
  direct annotations are used.

- term_names:

  If `TRUE` (default), sets are named by GO id and description
  (`"GO:0006412 translation"`), which needs the `GO.db` package. If
  `FALSE`, by GO id only.

## Value

A named list of character vectors (term -\> genes), with only the genes
in `genes`. Set sizes are filtered later, by the `min_set_size` and
`max_set_size` arguments of
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md).

## Details

Identifiers with a version suffix (`ENSG00000141510.17`) do not match an
annotation package; strip the suffix first. Gene sets from other sources
(pathway databases, `msigdbr`, a GMT file) can be passed to
[`enrich_modules()`](https://diogro.github.io/gensbm/reference/enrich_modules.md)
directly, as a named list or a two-column term/gene data frame.

## Examples

``` r
if (FALSE) { # \dontrun{
# Drosophila, with FlyBase gene ids as row names
sets <- go_gene_sets(rownames(expr), "org.Dm.eg.db")
fm <- fit_functional_modules(expr)
enrich_modules(fm, sets, max_set_size = 300L)
} # }
```
