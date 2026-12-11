# =============================================================================
# RNA IMPORT
# =============================================================================

#' Import RNA-seq count data from multiple formats
#'
#' @description
#' Imports and standardizes RNA-seq count data from common formats
#' (HISAT2, STAR, featureCounts, tximport, or pre-cleaned matrices).
#'
#' The function automatically detects gene identifiers (either as a column
#' or row names), sample columns, and gene ID types. It performs basic
#' validation and cleaning steps to ensure compatibility with downstream
#' analysis.
#'
#' When ENSEMBL identifiers are detected, version numbers are removed and
#' duplicated IDs are collapsed by summation. Sample names can be optionally
#' cleaned or manually renamed.
#'
#' If metadata is provided, the function automatically detects the sample
#' identifier column and validates its correspondence with the count matrix.
#' Summary information (e.g., group sizes) is reported when available.
#'
#' Gene length information is extracted when available in the input data
#' and stored separately for downstream normalization methods such as TPM.
#' Functional gene annotation is not performed during import and can be
#' added separately using \code{rna_annotate()}.
#'
#' @param project \code{rna_project} object created by \code{rna_project()}.
#'
#' @param count_matrix Data frame containing raw counts and gene identifiers.
#'
#' @param metadata Optional data frame with sample information. The sample
#' column is automatically detected based on column names or matching values
#' with the count matrix. If detection fails, the function will return an error
#' (in strict mode).
#'
#' @param format Character. Input format: \code{"clean"}, \code{"hisat2"},
#'   \code{"star"}, \code{"featureCounts"}, or \code{"tximport"}.
#'
#' @param gene_col Optional character specifying the column containing gene
#' identifiers. If \code{NULL} (default), the function will attempt to detect
#' the gene column automatically. If no suitable column is found, row names
#' will be used when possible.
#'
#' @param group_col Optional character specifying the column containing sample
#' groups. If \code{NULL} (default), group information is not explicitly
#' selected during import.
#'
#' @param rename_samples Optional character vector to rename sample columns.
#' Must have the same length and order as the detected sample columns.
#'
#' @param gene_id_type Character. Gene identifier type:
#'   \code{"auto"}, \code{"ENSEMBL"}, \code{"SYMBOL"}, or \code{"ENTREZ"}.
#'   Default is \code{"auto"}.
#'
#' @param organism Character. Organism name:
#'   \code{"auto"}, \code{"mouse"}, \code{"human"}, or \code{"zebrafish"}.
#'
#' @param clean_names Logical. If \code{TRUE}, automatically cleans sample
#' names by removing file extensions and special characters.
#'
#' @param strict Logical. If \code{TRUE}, stops execution on validation errors.
#'
#' @param save Logical. Whether to store results in the active
#' \code{rna_project}.
#'
#' @param envir Environment where to assign the object.
#'
#' @return
#' An updated \code{rna_project} object containing the imported RNA-seq data.
#' The imported data include:
#' \itemize{
#'   \item \code{data}: Processed count matrix.
#'   \item \code{metadata}: Metadata table (if provided).
#'   \item \code{n_genes}: Number of genes.
#'   \item \code{n_samples}: Number of samples.
#'   \item \code{gene_id_type}: Detected or specified gene ID type.
#'   \item \code{organism}: Organism used.
#'   \item \code{gene_length}: Gene length information, when available.
#'   \item \code{warnings}: Validation warnings generated during import.
#'   \item \code{groups}: Optional named list with group sizes if a
#'   \code{Group} column is present in metadata.
#' }
#'
#' @details
#' This function serves as the entry point of the RNA-seq analysis workflow.
#' It is designed to handle heterogeneous input formats with minimal user
#' intervention by automatically detecting key structural components such as
#' gene identifiers and sample labels.
#'
#' The function does not perform normalization, transformation, or functional
#' gene annotation. Gene annotation can be added as a separate step using
#' \code{rna_annotate()}.
#'
#' @examples
#' \dontrun{
#' # Basic import with metadata
#' rna_import(project = my_project,
#'            count_matrix = counts_df,
#'            metadata = meta_df)
#'
#' # Import with metadata and specifying an organism
#' rna_import(my_project,
#'            count_matrix = counts_df,
#'            metadata = meta_df,
#'            organism = "mouse")
#'
#' # Import with a specific format
#' rna_import(my_project,
#'            count_matrix = counts_df,
#'            metadata = meta_df,
#'            format = "star")
#' }
#'
#' @importFrom stats na.omit
#'
#' @export


rna_import <- function(
    project,
    count_matrix,
    metadata = NULL,
    format = c("clean", "hisat2", "star", "featureCounts", "tximport"),
    gene_col = NULL,
    group_col = NULL,
    gene_id_type = c("auto", "ENSEMBL", "SYMBOL", "ENTREZ"),
    organism = c("auto", "mouse", "human", "zebrafish"),
    rename_samples = NULL,
    clean_names = TRUE,
    strict = TRUE,
    save = TRUE,
    envir = parent.frame()
) {

gene_id_type <- match.arg(gene_id_type)
organism <- match.arg(organism)
format <- match.arg(format)

# =============================================================================
# 1. Get active project
# =============================================================================

if (missing(project) || is.null(project)) {
  stop(
    "Project must be provided. Create a project using rna_project() first.",
    call. = FALSE
  )
}

if (!inherits(project, "rna_project")) {
  stop(
    "Invalid project object. Please create a valid project using rna_project() first.",
    call. = FALSE
  )
}

proj <- project

# =============================================================================
# 2. Setup validation
# =============================================================================

errors <- character()
warnings_list <- character()

add_error <- function(msg) errors <<- c(errors, msg)
add_warning <- function(msg) warnings_list <<- c(warnings_list, msg)

if (length(errors) > 0 && strict) {
  stop(paste(errors, collapse = "\n"))
}

# =============================================================================
# 3. Detect gene column & Handle rownames
# =============================================================================

# Coerce matrix to data.frame to allow list-like column manipulation
if (!is.data.frame(count_matrix)) {
  if (is.matrix(count_matrix)) {
    count_matrix <- as.data.frame(count_matrix)
    # Optional: alert the user about the coercion
    add_warning("'count_matrix' provided as matrix. Coerced to data.frame.")
  } else {
    add_error("'count_matrix' must be a data.frame or a numeric matrix.")
  }
}

if (is.null(colnames(count_matrix)) || ncol(count_matrix) == 0) {
  add_error("count_matrix has no columns.")
}

# Expand search pool for typical column names
possible_gene_cols <- c(
  "Gene_ID", "Geneid", "geneid", "GeneID", "GENEID",
  "Ensembl_ID", "ENSEMBL_ID", "ensembl_id", "Gene", "gene",
  "ID", "id", "Symbol", "symbol"
)

if (!is.null(gene_col)) {
  possible_gene_cols <- c(gene_col, possible_gene_cols)
}

found <- intersect(possible_gene_cols, colnames(count_matrix))

if (length(found) > 0) {
  gene_col <- found[1]

} else {
  rn <- rownames(count_matrix)

  if (!is.null(rn) && length(rn) > 0) {

    # Check if rownames are just default numeric sequences (1, 2, 3...)
    is_sequential <- all(rn == as.character(seq_len(nrow(count_matrix))))

    if (!is_sequential) {
      rn_sample <- rn[1:min(100, length(rn))]

      # Heuristic: looks for ENSEMBL prefix or general standard symbols
      looks_like_gene <- mean(grepl("^ENS|^[A-Za-z0-9\\-\\.]+$", rn_sample)) > 0.8

      if (looks_like_gene) {
        if (is.null(gene_col)) {
          gene_col <- "GeneID"
        }

        # Now safe to execute because count_matrix is guaranteed to be a data.frame
        count_matrix[[gene_col]] <- rn

        # Added drop = FALSE to prevent coercion to vector if there is only 1 sample
        count_matrix <- count_matrix[, c(gene_col, setdiff(colnames(count_matrix), gene_col)), drop = FALSE]
        add_warning("Gene IDs detected in rownames and moved to column.")
      }

    } else {

      if (!is.null(gene_col)) {
        add_error(sprintf("The specified gene_col '%s' was not found in the data.", gene_col))

      } else {
        add_error("No gene identifier column detected in columns or rownames. Please specify 'gene_col'.")
      }
    }
  }
}

# =============================================================================
# 4. Detect gene ID type
# =============================================================================

.detect_gene_id_type <- function(ids) {
  ids <- na.omit(ids)
  ids <- ids[1:min(length(ids), 100)]

  ids_clean <- sub("\\..*$", "", ids)

  if (mean(grepl("^ENS[A-Z]*G[0-9]+$", ids_clean)) > 0.8)
    return("ENSEMBL")

  if (mean(grepl("^[0-9]+$", ids)) > 0.9)
    return("ENTREZ")

  if (mean(!grepl("^ENS", ids) &
           grepl("^[A-Za-z][A-Za-z0-9\\-\\.]*$", ids)) > 0.8)
    return("SYMBOL")

  return(NA_character_)
}

# =============================================================================
# 5. Identify count columns
# =============================================================================

if (format %in% c("hisat2", "star", "featureCounts")) {
  count.cols <- grep("\\.bam$|\\.counts$", colnames(count_matrix), value = TRUE)

  if (length(count.cols) == 0) {
    meta_cols <- c("Start", "START", "End", "END", "Length", "LENGTH", "Chr", "CHR", "Strand", "STRAND")
    count.cols <- setdiff(
      colnames(count_matrix)[sapply(count_matrix, is.numeric)],
      c(gene_col, meta_cols)
    )
  }

  if (length(count.cols) == 0)
    add_error("No count columns found.")
}

if (format %in% c("clean", "tximport")) {
  count.cols <- setdiff(colnames(count_matrix), gene_col)

  if (length(count.cols) == 0)
    add_error("No count columns found.")
}

# =============================================================================
# 6. Build matrix
# =============================================================================

if (length(errors) == 0) {

  count_matrix_counts <- count_matrix[, c(gene_col, count.cols), drop = FALSE]

  if (gene_id_type == "auto") {
    gene_id_type <- .detect_gene_id_type(count_matrix_counts[[gene_col]])

    if (is.na(gene_id_type) && strict)
      stop("Could not detect gene_id_type.")
  }

  if (gene_id_type == "ENSEMBL") {

    count_matrix_counts[[gene_col]] <- sub("\\..*$", "", count_matrix_counts[[gene_col]])

    if (any(duplicated(count_matrix_counts[[gene_col]]))) {

      add_warning("Duplicate ENSEMBL IDs collapsed.")

      collapsed <- aggregate(
        count_matrix_counts[, -1],
        by = list(Gene = count_matrix_counts[[gene_col]]),
        FUN = sum
      )

      colnames(collapsed)[1] <- gene_col
      count_matrix_counts <- collapsed
    }
  }
}

# =============================================================================
# 7. Resolve organism
# =============================================================================

if (organism == "auto") {

  if (gene_id_type %in% c("SYMBOL", "ENTREZ")) {
    add_error("Cannot infer organism from SYMBOL/ENTREZ IDs. Please specify 'organism'.")

  } else {
    organism <- .detect_organism(count_matrix_counts[[gene_col]])

    if (organism == "unknown") {
      add_error("Could not infer organism from ENSEMBL IDs.")

    } else {
      add_warning(paste0(
        "Organism inferred as: ", organism,
        " (based on ENSEMBL prefix)"
      ))
    }
  }

} else {
  if (!organism %in% c("human", "mouse", "zebrafish")) {
    add_error("Invalid organism. Must be 'human', 'mouse', or 'zebrafish'.")
  }
}

# =============================================================================
# 8. Extract gene length
# =============================================================================

gene_length <- NULL

possible_length_cols <- c("Length", "LENGTH", "length")
length_col_found <- intersect(possible_length_cols, colnames(count_matrix))

if (length(length_col_found) > 0) {

  source_ids <- as.character(count_matrix[[gene_col]])
  source_ids_clean <- sub("\\..*$", "", source_ids)

  target_ids <- as.character(count_matrix_counts[[gene_col]])

  idx <- match(target_ids, source_ids_clean)

  gene_length <- data.frame(
    gene_id = target_ids,
    gene_length = as.numeric(count_matrix[[length_col_found[1]]][idx]),
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# 9. Clean sample names
# =============================================================================

if (clean_names && format %in% c("hisat2", "star", "featureCounts")) {

  clean_sample_names <- function(x) {
    x <- basename(x)
    x <- gsub("\\.(bam|counts|txt|csv)$", "", x, ignore.case = TRUE)
    x <- gsub("[^A-Za-z0-9_\\-]+", "", x)
    x
  }

  colnames(count_matrix_counts)[-1] <- clean_sample_names(
    colnames(count_matrix_counts)[-1]
  )
}

# =============================================================================
# 10. Sample names
# =============================================================================

if (length(errors) == 0) {

  sample.cols <- setdiff(colnames(count_matrix_counts), gene_col)

  if (!is.null(rename_samples)) {

    if (length(rename_samples) == length(sample.cols)) {

      colnames(count_matrix_counts)[match(sample.cols,colnames(count_matrix_counts))] <- rename_samples
      sample.cols <- rename_samples

    } else {
      add_warning("rename_samples length mismatch.")
    }
  }

} else {
  sample.cols <- character(0)
}

# =============================================================================
# 11. Metadata
# =============================================================================

if (!is.null(metadata)) {

  if (!is.data.frame(metadata))
    add_error("'metadata' must be data.frame.")

  detected_sample_col <- NULL

  # ===============================================
  # 11.1. Try by column name
  # ===============================================

  possible_sample_cols <- c(
    "Sample", "sample", "SampleID", "sample_id",
    "Sample_Id", "sampleId", "ID", "id",
    "Run", "run", "filename", "file", "File",
    "Sample_Name", "sample_name"
  )

  found <- intersect(possible_sample_cols, colnames(metadata))

  if (length(found) > 0) {
    detected_sample_col <- found[1]
  }

  # ===============================================
  # 11.2. Try by matching values
  # ===============================================

  if (is.null(detected_sample_col)) {

    matches <- sapply(metadata, function(col) {
      if (!is.character(col) && !is.factor(col)) return(0)
      sum(col %in% sample.cols)
    })

    best_col <- names(which.max(matches))

    if (length(best_col) > 0 && matches[best_col] > 0) {
      detected_sample_col <- best_col
      add_warning(paste0(
        "Sample column inferred from values: '", best_col, "'"
      ))
    }
  }

  # ===============================================
  # 11.3. Final validation
  # ===============================================

  if (is.null(detected_sample_col)) {
    add_error("Could not detect sample column in metadata.")
  } else {

    # Standard sample name
    metadata$Sample <- as.character(metadata[[detected_sample_col]])
    sample.cols <- as.character(sample.cols)

    # Normalization of sample names
    metadata$Sample <- .normalize_sample_names(metadata$Sample)
    sample.cols <- .normalize_sample_names(sample.cols)

    colnames(count_matrix_counts)[
      colnames(count_matrix_counts) != gene_col
    ] <- sample.cols

    # Trim
    metadata$Sample <- trimws(metadata$Sample)
    sample.cols <- trimws(sample.cols)

    # Check matching before reordering
    matched <- sum(metadata$Sample %in% sample.cols)

    if (matched == 0) {
      add_error("No matching samples between metadata and count matrix.")
    }

    # Preserve original metadata order
    metadata_original <- metadata

    # Reorder safely
    idx <- match(sample.cols, metadata$Sample)

    if (any(is.na(idx))) {

      missing_samples <- sample.cols[is.na(idx)]

      add_warning(
        paste0(
          "Samples in count matrix not found in metadata: ",
          paste(missing_samples, collapse = ", ")
        )
      )
    }

    metadata <- metadata[idx[!is.na(idx)], , drop = FALSE]

    if (detected_sample_col != "Sample") {
      add_warning(paste0(
        "Using '", detected_sample_col, "' as Sample column."
      ))
    }

    if (matched < length(sample.cols)) {
      missing_in_meta <- setdiff(sample.cols, metadata$Sample)
      missing_in_counts <- setdiff(metadata$Sample, sample.cols)

      add_warning(paste0(
        "Mismatch detected: ",
        length(missing_in_meta), " samples missing in metadata, ",
        length(missing_in_counts), " samples missing in count matrix."
      ))
    }
  }

  # ===============================================
  # 11.4. Match validation
  # ===============================================

  missing <- setdiff(metadata$Sample, sample.cols)

    if (length(missing) > 0)
      add_warning("Metadata samples not in matrix.")
  }

# =============================================================================
# 12. Group column validation
# =============================================================================

group_info <- NULL

if (!is.null(metadata)) {

  detected_group_col <- NULL
  original_group_levels <- NULL

  # ===============================================
  # 12.1. Manual override
  # ===============================================

  if (!is.null(group_col)) {

    if (group_col %in% colnames(metadata)) {
      detected_group_col <- group_col
    } else {
      add_error(paste0("group_col '", group_col, "' not found in metadata."))
    }

  } else {

    # ===============================================
    # 12.1.1. Try common names
    # ===============================================

    possible_group_cols <- c(
      "Group", "group", "Condition", "condition",
      "Treatment", "treatment", "Class", "class",
      "Phenotype", "phenotype"
    )

    found <- intersect(possible_group_cols, colnames(metadata))

    if (length(found) > 0) {
      detected_group_col <- found[1]
      add_warning(paste0(
        "Group column inferred as: '", detected_group_col, "'"
      ))
    }

    # ===============================================
    # 12.1.2. Heuristic fallback
    # ===============================================

    if (is.null(detected_group_col)) {

      candidates <- sapply(metadata, function(col) {
        if (!is.character(col) && !is.factor(col)) return(Inf)
        n_unique <- length(unique(col))
        if (n_unique > 1 && n_unique <= nrow(metadata) * 0.5) {
          return(n_unique)
        }
        return(Inf)
      })

      best <- names(which.min(candidates))

      if (length(best) > 0 && is.finite(candidates[best])) {
        detected_group_col <- best
        add_warning(paste0(
          "Group column heuristically inferred as: '", best, "'"
        ))
      }
    }
  }

  # ===============================================
  # 12.2. Build group info
  # ===============================================

  if (!is.null(detected_group_col)) {

    if (is.null(original_group_levels)) {

      original_group_levels <- unique(
        as.character(metadata_original[[detected_group_col]])
      )

    }

    detected_levels <- original_group_levels

    metadata$Group <- factor(
      metadata[[detected_group_col]],
      levels = detected_levels
    )

    group_info <- list(
      column = detected_group_col,
      levels = detected_levels,
      sizes = as.list(table(metadata$Group))
    )

    add_warning(
      paste0(
        "Group order detected: ",
        paste(detected_levels, collapse = " -> ")
      )
    )

  } else {
    add_warning("No group column detected.")
  }
}

# =============================================================================
# 13. Output object
# =============================================================================

# Final object
obj <- list(
  timestamp = Sys.time(),
  data = count_matrix_counts,
  metadata = metadata,
  warnings = warnings_list,
  n_genes = nrow(count_matrix_counts),
  n_samples = length(sample.cols),
  detected_format = format,
  gene_id_type = gene_id_type,
  organism = organism,
  groups = group_info,
  gene_length = gene_length
)

class(obj) <- "imp_data"

# =============================================================================
# 14. Attach to project
# =============================================================================

if (save) {

proj <- .attach_to_project(
  proj,
  obj,
  slot = "input",
  subtype = "imp_data",
  log = list(
    n_genes = obj$n_genes,
    n_samples = obj$n_samples,
    format = format,
    gene_id_type = gene_id_type,
    organism = organism,
    n_groups = length(group_info),
    group_sizes = group_info,
    warnings = warnings_list
  )
)
}

# =============================================================================
# 15. Return
# =============================================================================

counts_only <- count_matrix_counts[,setdiff(
  colnames(count_matrix_counts), gene_col), drop = FALSE]

.print_header("RNA Import")

.print_block("Overview", function() {
  cat("Format:            ", format, "\n")
  cat("Gene ID type:      ", gene_id_type, "\n")
  cat("Genes:             ", nrow(count_matrix_counts), "\n")
  cat("Samples:           ", length(sample.cols), "\n")
  cat("Organism:          ", organism, "\n")
})

.print_block("Data integrity", function() {

  # convert safely
  counts_only <- data.frame(lapply(counts_only, as.numeric))

  cat("Missing values:    ", sum(is.na(counts_only)), "\n")
  cat("Min count:         ", suppressWarnings(min(counts_only, na.rm = TRUE)), "\n")
  cat("Max count:         ", suppressWarnings(max(counts_only, na.rm = TRUE)), "\n")

  dup_genes <- sum(duplicated(count_matrix_counts[[gene_col]]))
  cat("Duplicated genes:  ", dup_genes, "\n")
  zero_prop <- mean(counts_only == 0, na.rm = TRUE)
  cat("Zero proportion:   ", round(zero_prop, 3), "\n")
})

.print_block("Samples (preview)", function() {
  preview <- head(sample.cols, 5)
  cat("First samples:     ", paste(preview, collapse = ", "), "\n")

  if (!is.null(rename_samples)) {
    cat("Custom names:       Yes\n")
  } else {
    cat("Custom names:       No\n")
  }

  cat("Cleaned names:     ", ifelse(clean_names, "Yes", "No"), "\n")
})

.print_block("Metadata", function() {

  if (is.null(metadata)) {
    cat("Metadata:          None\n")
  } else {
    cat("Metadata samples:  ", nrow(metadata), "\n")
    if ("Group" %in% colnames(metadata)) {

      group_counts <- table(metadata$Group)

      cat("Groups:            ", length(group_counts), "\n")
      cat("Group sizes:\n")

      for (g in names(group_counts)) {
        cat("  -", g, ":", group_counts[g], "\n")
      }

    } else {
      cat("Groups:            Not found (no 'Group' column)\n")
    }

    matched <- sum(metadata$Sample %in% sample.cols)
    cat("Matched samples:   ", matched, "/", length(sample.cols), "\n")
  }
})

# ===============================================
# 15.1. Warnings block
# ===============================================

if (length(warnings_list) > 0) {
  .print_block("Warnings", function() {
    for (w in warnings_list) {
      cat("- ", w, "\n", sep = "")
    }
  })
}
if (any(counts_only < 0, na.rm = TRUE)) {
  cat("Negative values detected!\n")
}

return(invisible(proj))

}

