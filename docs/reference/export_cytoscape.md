# Export a co-expression network to Cytoscape (TSV or GraphML)

Writes node and edge tables (`format = "tsv"`) or a valid GraphML XML
file (`format = "graphml"`) ready for direct import into Cytoscape or
igraph.

## Usage

``` r
export_cytoscape(
  network,
  file_prefix,
  format = c("tsv", "graphml"),
  level = 0L
)
```

## Arguments

- network:

  A `"gensbm_network"` or `"gensbm_layered_network"` object.

- file_prefix:

  Output file prefix (including directory). For `"tsv"`, creates
  `<file_prefix>_nodes.tsv` and `<file_prefix>_edges.tsv`; for
  `"graphml"`, creates `<file_prefix>.graphml`.

- format:

  Output format: `"tsv"` (default) or `"graphml"`.

- level:

  Hierarchy level (`0L` = finest) for module labels.

## Value

Character vector of written file path(s), invisibly.

## Examples

``` r
data(example_expression)
net <- fit_expression_network(
  example_expression$expr,
  col_data = example_expression$col_data,
  design = ~ batch + condition,
  method = "pcor_shrink",
  density = 0.025
)
pref <- tempfile("gensbm_export_")
export_cytoscape(net, pref, format = "graphml")
```
