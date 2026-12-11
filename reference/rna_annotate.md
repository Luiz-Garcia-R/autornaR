# Annotate genes in an imported RNA-seq project

Adds functional gene annotation to an imported RNA-seq project using
either Bioconductor OrgDb databases or a GTF annotation file.

The function supports human, mouse, and zebrafish projects with ENSEMBL
gene identifiers. Annotation is performed independently of the import
process, allowing users to select or update the annotation source
without modifying the original count data.

Annotation results are standardized into a common table containing
ENSEMBL gene identifiers, gene symbols, and Entrez Gene identifiers
(when available). The resulting table preserves the original gene order
and includes all genes from the imported dataset, including those
without an annotation match.

Annotation coverage and source provenance are recorded in the project
object. For GTF-based annotation, the input file path and MD5 checksum
are also stored to support reproducibility.

## Usage

``` r
rna_annotate(project, source = c("orgdb", "gtf"), gtf_file = NULL)
```

## Arguments

- project:

  An imported RNA-seq project created by
  [`rna_project()`](https://luiz-garcia-r.github.io/autornaR/reference/rna_project.md)
  and populated using
  [`rna_import()`](https://luiz-garcia-r.github.io/autornaR/reference/rna_import.md).

- source:

  Character. Annotation source: `"orgdb"` (default) or `"gtf"`. OrgDb
  uses the corresponding Bioconductor organism database, whereas GTF
  uses a user-provided annotation file.

- gtf_file:

  Character. Path to a GTF annotation file. Required when
  `source = "gtf"` and ignored when `source = "orgdb"`. Both
  uncompressed and gzip-compressed GTF files are supported.

## Value

An updated `rna_project` object containing:

- `gene_annotation`: Standardized annotation table with `gene_id`,
  `symbol`, and `entrez` columns.

- `annotation_info`: List containing annotation source, package
  information, provenance, and annotation coverage metrics.

The annotation table is stored in
`project$input$imp_data$gene_annotation`, while provenance and coverage
information are stored in `project$input$imp_data$annotation_info`.

## Details

This function currently supports ENSEMBL gene identifiers from human,
mouse, and zebrafish datasets. Version suffixes are removed from ENSEMBL
identifiers for annotation matching, while the original imported data
remain unchanged.

When `source = "orgdb"`, the function uses the corresponding
Bioconductor OrgDb package:

- Human: `org.Hs.eg.db`

- Mouse: `org.Mm.eg.db`

- Zebrafish: `org.Dr.eg.db`

When `source = "gtf"`, gene identifiers and symbols are retrieved from
gene-level records in the provided GTF file. Entrez Gene identifiers are
not provided by this source.

For OrgDb annotation, identifiers with multiple mappings are reported
and only the first mapping is retained. Genes without an annotation
match are preserved in the output table with missing annotation values.

Annotation coverage is summarized using the proportion of imported
ENSEMBL identifiers recognized by the annotation source and the
availability of gene symbols and Entrez Gene identifiers.

The function does not modify count data, normalized expression values,
metadata, or gene length information.

## Examples

``` r
if (FALSE) { # \dontrun{
# Annotate using the corresponding OrgDb database
my_project <- rna_annotate(my_project, source = "orgdb")

# Annotate using a GTF file
my_project <- rna_annotate(
  my_project,
  source = "gtf",
  gtf_file = "path/to/annotation.gtf"
)
} # }
```
