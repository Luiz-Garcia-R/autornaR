# =============================================================================
# RNA ANNOTATE
# =============================================================================

#' Annotate genes in an imported RNA-seq project
#'
#' @description
#' Adds functional gene annotation to an imported RNA-seq project using either
#' Bioconductor OrgDb databases or a GTF annotation file.
#'
#' The function supports human, mouse, and zebrafish projects with ENSEMBL
#' gene identifiers. Annotation is performed independently of the import
#' process, allowing users to select or update the annotation source without
#' modifying the original count data.
#'
#' Annotation results are standardized into a common table containing ENSEMBL
#' gene identifiers, gene symbols, and Entrez Gene identifiers (when available).
#' The resulting table preserves the original gene order and includes all genes
#' from the imported dataset, including those without an annotation match.
#'
#' Annotation coverage and source provenance are recorded in the project
#' object. For GTF-based annotation, the input file path and MD5 checksum
#' are also stored to support reproducibility.
#'
#' @param project An imported RNA-seq project created by \code{rna_project()}
#'   and populated using \code{rna_import()}.
#'
#' @param source Character. Annotation source:
#'   \code{"orgdb"} (default) or \code{"gtf"}.
#'   OrgDb uses the corresponding Bioconductor organism database, whereas
#'   GTF uses a user-provided annotation file.
#'
#' @param gtf_file Character. Path to a GTF annotation file. Required when
#'   \code{source = "gtf"} and ignored when \code{source = "orgdb"}.
#'   Both uncompressed and gzip-compressed GTF files are supported.
#'
#' @return
#' An updated \code{rna_project} object containing:
#' \itemize{
#'   \item \code{gene_annotation}: Standardized annotation table with
#'   \code{gene_id}, \code{symbol}, and \code{entrez} columns.
#'   \item \code{annotation_info}: List containing annotation source,
#'   package information, provenance, and annotation coverage metrics.
#' }
#'
#' The annotation table is stored in
#' \code{project$input$imp_data$gene_annotation}, while provenance and
#' coverage information are stored in
#' \code{project$input$imp_data$annotation_info}.
#'
#' @details
#' This function currently supports ENSEMBL gene identifiers from human,
#' mouse, and zebrafish datasets. Version suffixes are removed from ENSEMBL
#' identifiers for annotation matching, while the original imported data
#' remain unchanged.
#'
#' When \code{source = "orgdb"}, the function uses the corresponding
#' Bioconductor OrgDb package:
#' \itemize{
#'   \item Human: \code{org.Hs.eg.db}
#'   \item Mouse: \code{org.Mm.eg.db}
#'   \item Zebrafish: \code{org.Dr.eg.db}
#' }
#'
#' When \code{source = "gtf"}, gene identifiers and symbols are retrieved
#' from gene-level records in the provided GTF file. Entrez Gene identifiers
#' are not provided by this source.
#'
#' For OrgDb annotation, identifiers with multiple mappings are reported
#' and only the first mapping is retained. Genes without an annotation match
#' are preserved in the output table with missing annotation values.
#'
#' Annotation coverage is summarized using the proportion of imported
#' ENSEMBL identifiers recognized by the annotation source and the
#' availability of gene symbols and Entrez Gene identifiers.
#'
#' The function does not modify count data, normalized expression values,
#' metadata, or gene length information.
#'
#' @examples
#' \dontrun{
#' # Annotate using the corresponding OrgDb database
#' my_project <- rna_annotate(my_project, source = "orgdb")
#'
#' # Annotate using a GTF file
#' my_project <- rna_annotate(
#'   my_project,
#'   source = "gtf",
#'   gtf_file = "path/to/annotation.gtf"
#' )
#' }
#'
#' @export

rna_annotate <- function(
    project,
    source = c("orgdb", "gtf"),
    gtf_file = NULL
) {

# =============================================================================
# 1. Validate input
# =============================================================================

if (missing(project) || is.null(project)) {
  stop("Project must be provided. Use rna_project() first.")
}

source <- match.arg(source)

if (identical(source, "gtf")) {

  if (is.null(gtf_file) ||
      !is.character(gtf_file) ||
      length(gtf_file) != 1 ||
      is.na(gtf_file) ||
      !nzchar(trimws(gtf_file))) {
    stop(
      "A valid GTF file path must be provided when source = 'gtf'."
    )
  }

  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file)
  }

  if (dir.exists(gtf_file)) {
    stop("The provided GTF path points to a directory, not a file.")
  }

  if (file.access(gtf_file, mode = 4) != 0) {
    stop("The provided GTF file cannot be read.")
  }

}

proj <- project

if (is.null(proj$input) ||
    is.null(proj$input$imp_data)) {
  stop("No imported data found. Run rna_import() first.")
}

imp <- .get_imp(proj)

# =============================================================================
# 2. Retrieve project information
# =============================================================================

if (is.null(imp$data) ||
    !is.data.frame(imp$data) ||
    ncol(imp$data) < 2) {
  stop("Imported count data are missing or invalid.")
}

if (is.null(imp$organism) ||
    length(imp$organism) != 1 ||
    is.na(imp$organism) ||
    !imp$organism %in% c("human", "mouse", "zebrafish")) {
  stop("A valid organism must be available in the imported project.")
}

if (is.null(imp$gene_id_type) ||
    !identical(imp$gene_id_type, "ENSEMBL")) {
  stop(
    paste0(
      "Currently, gene annotation supports ENSEMBL IDs only. ",
      "Detected gene_id_type: ", imp$gene_id_type
    )
  )
}

organism <- imp$organism

# Gene IDs are stored in the first column of imported data
gene_ids <- as.character(imp$data[[1]])

if (length(gene_ids) == 0 ||
    anyNA(gene_ids) ||
    any(trimws(gene_ids) == "")) {
  stop("Gene identifiers contain missing or empty values.")
}

# Remove Ensembl version suffix for annotation matching
gene_ids_clean <- sub("\\..*$", "", gene_ids)

# Check duplicated identifiers after version removal
if (anyDuplicated(gene_ids_clean)) {
  stop(
    "Duplicated Ensembl identifiers detected after version removal. ",
    "Please resolve duplicated gene IDs before annotation."
  )
}

unique_ids <- unique(gene_ids_clean)

# =============================================================================
# 3. Retrieve gene annotation
# =============================================================================

if (source == "orgdb") {

  # ===============================================
  # 3.1. Select OrgDb package
  # ===============================================

  orgdb_package <- switch(
    organism,
    human = "org.Hs.eg.db",
    mouse = "org.Mm.eg.db",
    zebrafish = "org.Dr.eg.db"
  )

  .check_dependencies(
    c("AnnotationDbi", orgdb_package),
    bioc = TRUE
  )

  db <- switch(
    organism,
    human = org.Hs.eg.db::org.Hs.eg.db,
    mouse = org.Mm.eg.db::org.Mm.eg.db,
    zebrafish = org.Dr.eg.db::org.Dr.eg.db
  )

  # ===============================================
  # 3.2. Retrieve annotation
  # ===============================================

  map <- tryCatch(

    AnnotationDbi::select(
      db,
      keys = unique_ids,
      keytype = "ENSEMBL",
      columns = c("SYMBOL", "ENTREZID")
    ),

    error = function(e) {
      stop(
        paste0(
          "Could not annotate gene identifiers using ",
          orgdb_package,
          ".\n",
          "Original error: ",
          conditionMessage(e)
        ),
        call. = FALSE
      )
    }
  )

  # ===============================================
  # 3.3. Standardize annotation columns
  # ===============================================

  map <- data.frame(
    gene_id = map$ENSEMBL,
    symbol = map$SYMBOL,
    entrez = as.character(map$ENTREZID),
    stringsAsFactors = FALSE
  )

} else if (source == "gtf") {

  cat("Reading GTF file...\n")

  map <- .read_gtf_annotation(gtf_file)

  cat("GTF annotation loaded successfully.\n")

}

# =============================================================================
# 4. Handle multiple mappings
# =============================================================================

if (source == "orgdb") {

  valid_mapping <- !is.na(map$gene_id) &
    map$gene_id %in% gene_ids_clean

  mapping_counts <- table(map$gene_id[valid_mapping])

  multiple_mapping_ids <- names(
    mapping_counts[mapping_counts > 1]
  )

  n_multiple_mapping_ids <- length(multiple_mapping_ids)

  n_mapping_rows_removed <- sum(
    mapping_counts[mapping_counts > 1] - 1
  )

  if (n_multiple_mapping_ids > 0) {

    warning(
      n_multiple_mapping_ids,
      " Ensembl identifiers returned multiple mappings. ",
      "Only the first mapping was retained.",
      call. = FALSE
    )

  }

} else {

  n_multiple_mapping_ids <- NA_integer_
  n_mapping_rows_removed <- NA_integer_

}

map <- map[!duplicated(map$gene_id), , drop = FALSE]

# =============================================================================
# 5. Build annotation table
# =============================================================================

gene_map <- data.frame(
  gene_id = gene_ids_clean,
  symbol = map$symbol[
    match(gene_ids_clean, map$gene_id)
  ],
  entrez = map$entrez[
    match(gene_ids_clean, map$gene_id)
  ],
  stringsAsFactors = FALSE
)

# =============================================================================
# 6. Annotation statistics
# =============================================================================

# Total number of unique Ensembl identifiers
n_genes <- length(unique_ids)

# Ensembl identifiers recognized by annotation source
recognized_ids <- unique(
  map$gene_id[
    !is.na(map$gene_id) &
      map$gene_id %in% unique_ids
  ]
)

n_ensembl_recognized <- length(recognized_ids)

# Genes with available SYMBOL
valid_symbol <- !is.na(map$symbol) &
  nzchar(trimws(map$symbol))

symbol_ids <- unique(
  map$gene_id[valid_symbol]
)

n_symbol_mapped <- sum(unique_ids %in% symbol_ids)

# Genes with available ENTREZID
if (source == "orgdb") {

  valid_entrez <- !is.na(map$entrez) &
    nzchar(trimws(as.character(map$entrez)))

  entrez_ids <- unique(
    map$gene_id[valid_entrez]
  )

  n_entrez_mapped <- sum(unique_ids %in% entrez_ids)

  entrez_mapping_rate <- n_entrez_mapped / n_genes

} else {

  n_entrez_mapped <- NA_integer_
  entrez_mapping_rate <- NA_real_

}

# Mapping rates
ensembl_recognition_rate <- n_ensembl_recognized / n_genes
symbol_mapping_rate <- n_symbol_mapped / n_genes
entrez_mapping_rate <- n_entrez_mapped / n_genes

# Low coverage alert
coverage_threshold <- 0.80

if (ensembl_recognition_rate < coverage_threshold) {

  warning(
    "Low Ensembl recognition rate (",
    round(ensembl_recognition_rate * 100, 2),
    "%). ",
    "The annotation source may not be compatible ",
    "with the reference used for quantification. ",
    "Consider checking the annotation reference.",
    call. = FALSE
  )

}


# =============================================================================
# 7. Annotation provenance
# =============================================================================

# Retrieve Bioconductor version
bioc_version <- if (requireNamespace("BiocManager", quietly = TRUE)) {
  as.character(BiocManager::version())
} else {
  NA_character_
}

# Source-specific provenance
if (source == "orgdb") {

  annotation_package <- orgdb_package

  db_metadata <- tryCatch(
    AnnotationDbi::metadata(db),
    error = function(e) NULL
  )

  annotation_release <- NULL
  gtf_path <- NULL
  gtf_basename <- NULL
  gtf_md5 <- NULL

} else {

  annotation_package <- "rtracklayer"

  db_metadata <- NULL

  annotation_release <- NULL

  gtf_path <- normalizePath(
    gtf_file,
    winslash = "/",
    mustWork = TRUE
  )

  gtf_basename <- basename(gtf_path)

  gtf_md5 <- unname(
    tools::md5sum(gtf_path)
  )

}

# Retrieve annotation package version
annotation_package_version <- as.character(
  utils::packageVersion(annotation_package)
)

# Annotation information
annotation_info <- list(

  # Overview
  source = source,
  organism = organism,
  package = annotation_package,
  package_version = annotation_package_version,
  bioconductor_version = bioc_version,
  r_version = R.version.string,
  annotation_release = annotation_release,
  database_metadata = db_metadata,

  # GTF provenance
  gtf_file = gtf_path,
  gtf_basename = gtf_basename,
  gtf_md5 = gtf_md5,

  timestamp = Sys.time(),

  # Mapping information
  n_genes = n_genes,
  n_multiple_mapping_ids = n_multiple_mapping_ids,
  multiple_mapping_rate = n_multiple_mapping_ids / n_genes,
  n_mapping_rows_removed = n_mapping_rows_removed,
  multiple_mapping_method = "first",
  low_coverage_threshold = coverage_threshold,

  # Annotation coverage
  n_ensembl_recognized = n_ensembl_recognized,
  ensembl_recognition_rate = ensembl_recognition_rate,
  n_symbol_mapped = n_symbol_mapped,
  symbol_mapping_rate = symbol_mapping_rate,
  n_entrez_mapped = n_entrez_mapped,
  entrez_mapping_rate = entrez_mapping_rate
)

# =============================================================================
# 8. Attach to project
# =============================================================================

proj$input$imp_data$gene_annotation <- gene_map
proj$input$imp_data$annotation_info <- annotation_info

# Preserve the original import log
if (is.null(proj$logs)) {
proj$logs <- list()
}

proj$logs$gene_annotation <- c(
list(timestamp = Sys.time()),
annotation_info
)

# =============================================================================
# 9. Return
# =============================================================================

.print_header("RNA Annotation")

.print_block("Overview", function() {

  cat("Source:                  ", source, "\n")
  cat("Organism:                ", organism, "\n")
  cat("Annotation package:      ", annotation_info$package, "\n")
  cat("Package version:         ",
      annotation_info$package_version, "\n")
  cat("Bioconductor:            ",
      annotation_info$bioconductor_version, "\n")

  if (source == "gtf") {

    cat("GTF file:                ",
        annotation_info$gtf_basename, "\n")

    cat("GTF MD5:                 ",
        annotation_info$gtf_md5, "\n")

  }

})

.print_block("Annotation coverage", function() {

  cat("Unique genes:            ", n_genes, "\n")
  cat("\n")

  cat("Ensembl recognized:       ",
      n_ensembl_recognized, " (",
      round(ensembl_recognition_rate * 100, 2),
      "%)\n", sep = "")

  cat("SYMBOL available:         ",
      n_symbol_mapped, " (",
      round(symbol_mapping_rate * 100, 2),
      "%)\n", sep = "")

  if (source == "orgdb") {

    cat("ENTREZID available:       ",
        n_entrez_mapped, " (",
        round(entrez_mapping_rate * 100, 2),
        "%)\n", sep = "")

    cat("Multiple mappings:       ",
        n_multiple_mapping_ids, "\n")

  } else {

    cat("ENTREZID available:       Not provided by GTF\n")
    cat("Multiple mappings:        Not quantified\n")

  }

})

return(invisible(proj))

}
