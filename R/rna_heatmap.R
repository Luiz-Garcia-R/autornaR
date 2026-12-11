# =============================================================================
# RNA HEATMAP
# =============================================================================

#' Expression heatmap of normalized RNA-seq data
#'
#' Generates a clustered heatmap from normalized expression data, allowing
#' flexible gene selection based on differential expression results,
#' variance, or user-defined gene sets.
#'
#' @param project \code{rna_project} object created by \code{rna_project()}.
#'
#' @param group_col Character. Column name in metadata defining sample groups
#'   for column annotation (default: \code{"Group"}).
#'
#' @param top_n Integer. Number of genes to include (default: \code{100}).
#'
#' @param genes Character vector. User-defined gene identifiers to include in
#'   the heatmap. Overrides other selection methods if provided.
#'
#' @param use_variance Logical. If \code{TRUE}, selects the top \code{top_n}
#'   most variable genes across samples (default: \code{FALSE}).
#'
#' @param zscore Logical. If \code{TRUE}, applies row-wise z-score normalization
#'   prior to plotting (default: \code{TRUE}).
#'
#' @param cluster_rows Logical. Whether to cluster genes (rows)
#'   (default: \code{TRUE}).
#'
#' @param cluster_cols Logical. Whether to cluster samples (columns)
#'   (default: \code{TRUE}).
#'
#' @param group_colors Character. Vector or named list for group colors.
#'
#' @param show_rownames Logical. Whether to display gene names
#'   (default: \code{FALSE}).
#'
#' @param show_colnames Logical. Whether to display sample names
#'   (default: \code{FALSE}).
#'
#' @param show_regulation Logical. If \code{TRUE}, adds a row annotation
#'   indicating up- and down-regulated genes (default: \code{FALSE}).
#'
#' @param seed Optional integer used to set the random seed for reproducibility.
#' If `NULL`, the existing random number generator state is used.
#'
#' @param save Logical. Whether to store results in the active
#'   \code{rna_project} (default: \code{TRUE}).
#'
#' @return Invisibly returns an object of class \code{heatmap_result} containing:
#' \describe{
#'   \item{genes_used}{Character vector of genes included in the heatmap.}
#'   \item{heatmap_matrix}{Matrix used for plotting (z-scored if applicable).}
#'   \item{annotation_col}{Data frame with sample group annotations.}
#'   \item{comparison}{Comparison used (if applicable).}
#'   \item{params}{List of parameters and metadata.}
#' }
#'
#' @details
#' Gene selection follows a mutually exclusive strategy:
#' \itemize{
#'   \item \code{use_variance}: selects genes with highest variance across
#'     samples. When \code{FALSE}, selects genes based on differential
#'     expression statistics (typically lowest \code{padj} or \code{pvalue}).
#'   \item \code{genes}: uses a user-defined gene set.
#' }
#'
#' If no selection method is provided, the function defaults to using the most
#' recent stored comparison.
#'
#' Expression values can be optionally standardized (z-score) per gene to
#' highlight relative expression patterns across samples. Values are clipped
#' to the range \code{[-2, 2]} to improve visualization stability.
#'
#' The heatmap is generated using \pkg{pheatmap}, with optional row and column
#' clustering and annotation tracks.
#'
#' @examples
#' \dontrun{
#' # Basic usage
#' rna_heatmap(project = my_project)
#'
#' # Using most variable genes
#' rna_heatmap(my_project,
#'             use_variance = TRUE)
#'
#' # Using a custom gene set
#' rna_heatmap(my_project,
#'             genes = c("GeneA", "GeneB", "GeneC"))
#' }
#'
#' @importFrom utils tail
#'
#' @export

rna_heatmap <- function(project,
                        group_col = "Group",
                        top_n = 100,
                        genes = NULL,
                        use_variance = FALSE,
                        zscore = TRUE,
                        cluster_rows = TRUE,
                        cluster_cols = TRUE,
                        group_colors = NULL,
                        show_rownames = FALSE,
                        show_colnames = FALSE,
                        show_regulation = FALSE,
                        seed = NULL,
                        save = TRUE
                        ) {

# =============================================================================
# 0. Basic checks
# =============================================================================

.check_dependencies("pheatmap")

#  Set seed
old_seed <- .set_seed(seed)
on.exit(.reset_seed(old_seed), add = TRUE)

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

expr_mat <- as.matrix(.get_expr(proj))
metadata <- .get_meta(proj)

gene_map <- .get_gene_annotation(proj, required = FALSE)

if (!is.null(gene_map)) {
  gene_map <- .align_gene_annotation(gene_map, expr_mat)
}

if (is.null(proj$analyses$comparison)) {
  stop("No comparison found. Run rna_compare() first.")
}

comp_obj <- .get_comp(proj)

if (!inherits(comp_obj, "rnaCompare")) {
  stop("Current comparison is not a valid comparison.")
}

if (!"Sample" %in% colnames(metadata))
  stop("Metadata must contain a 'Sample' column.")

# =============================================================================
# 3. Resolve comparison
# =============================================================================

res_df <- NULL

if (is.null(genes) && !use_variance) {

  res_df <- comp_obj$res

  message(
    "[rna_heatmap] Using comparison: ",
    comp_obj$groups$test, " vs ", comp_obj$groups$reference
  )

} else {

  res_df <- NULL
}

groups <- c(
  comp_obj$groups$test,
  comp_obj$groups$reference
)

if (length(groups) != 2) {
  stop("rna_heatmap() supports only 2-group comparisons.")
}

comparison_label <- paste(
  groups[1],
  "vs",
  groups[2]
)

# =============================================================================
# 4. Gene selection & ID resolution
# =============================================================================

# Original gene IDs
gene_ids <- rownames(expr_mat)

if (is.null(gene_ids)) {
  stop("Expression matrix must contain gene IDs as rownames.")
}

# ===============================================
# 4.1. Resolve user-provided genes
# ===============================================

if (!is.null(genes)) {

  genes <- .resolve_gene_ids(
    genes = genes,
    expr_mat = expr_mat,
    gene_annotation = gene_map
  )

}

# ===============================================
# 4.2. Select genes
# ===============================================

genes_sel <- .select_heatmap_genes(
  expr_mat = expr_mat,
  res_df = res_df,
  genes = genes,
  use_variance = use_variance,
  top_n = top_n
)

genes_sel <- intersect(genes_sel, gene_ids)

if (length(genes_sel) < 2) {
  stop(
    "Heatmap requires at least 2 genes.\nSelected genes: ",
    length(genes_sel)
  )
}

# Preserve original gene IDs
genes_sel_ids <- genes_sel

mat_top <- expr_mat[genes_sel_ids, , drop = FALSE]

# =============================================================================
# 5. Gene annotation
# =============================================================================

# Generate display labels
gene_labels <- .get_gene_labels(
  genes = genes_sel_ids,
  gene_annotation = gene_map
)

# Apply labels to heatmap matrix
rownames(mat_top) <- unname(gene_labels)

# Update selected genes for output
genes_sel <- unname(gene_labels)

# =============================================================================
# 5.1. Gene regulation annotation
# =============================================================================

gene_regulation <- NULL

if (!is.null(res_df)) {

  common_genes <- intersect(
    genes_sel_ids,
    rownames(res_df)
  )

  if (length(common_genes) > 0) {

    # Support both DESeq2 and limma result columns
    fc_col <- if ("log2FoldChange" %in% colnames(res_df)) {
      "log2FoldChange"
    } else if ("logFC" %in% colnames(res_df)) {
      "logFC"
    } else {
      NULL
    }

    if (!is.null(fc_col)) {

      fc_vals <- res_df[common_genes, fc_col]

      reg_vec <- ifelse(fc_vals > 0, "Up", "Down")

      names(reg_vec) <- common_genes

      gene_regulation <- data.frame(
        Regulation = unname(reg_vec),
        row.names = gene_labels[common_genes],
        stringsAsFactors = FALSE
      )
    }
  }
}

# =============================================================================
# 6. Apply z-score normalization
# =============================================================================

if (zscore) {
  mat_top <- t(scale(t(mat_top)))
}

# remove NA / Inf
mat_top[!is.finite(mat_top)] <- 0

# clamp extremes
mat_top[mat_top > 2] <- 2
mat_top[mat_top < -2] <- -2

if (any(!is.finite(mat_top))) {
  warning("Non-finite values detected in heatmap matrix. Replaced with 0.")
}

# =============================================================================
# 7. Prepare annotation & Colors
# =============================================================================

if (!group_col %in% colnames(metadata)) {
  stop(
    "Column '", group_col, "' not found in metadata.\n",
    "Available columns: ", paste(colnames(metadata), collapse = ", ")
  )
}

rownames(metadata) <- metadata$Sample

group_factor <- factor(
  metadata[colnames(mat_top), group_col],
  levels = unique(metadata[colnames(mat_top), group_col])
)

ann_col <- data.frame(
  Group = group_factor,
  row.names = colnames(mat_top)
)

# ===============================================
# 7.1. Build annotation_colors list dynamically
# ===============================================
annotation_colors <- list()

unique_groups <- levels(group_factor)
n_groups <- length(unique_groups)

if (!is.null(group_colors)) {
  # Custom colors provided by user
  if (!is.null(names(group_colors))) {
    # Named vector supplied
    annotation_colors[["Group"]] <- group_colors
  } else {
    # Unnamed vector supplied
    if (length(group_colors) < n_groups) {
      stop("Insufficient colors provided in 'group_colors' for all levels in ", group_col)
    }
    group_cols <- group_colors[1:n_groups]
    names(group_cols) <- unique_groups
    annotation_colors[["Group"]] <- group_cols
  }
} else {
  # DEFAULT: Replicate standard ggplot2 discrete color palette
  # Check if scales dependency is present, otherwise fallback to base hcl
  default_cols <- if (requireNamespace("scales", quietly = TRUE)) {
    scales::hue_pal()(n_groups)
  } else {
    # Fallback equivalent formula to ggplot2 hue palette in base R
    grDevices::hcl(h = seq(15, 375, length = n_groups + 1)[1:n_groups], l = 65, c = 100)
  }

  names(default_cols) <- unique_groups
  annotation_colors[["Group"]] <- default_cols
}

# ===============================================
# 7.2. Set Regulation colors if requested
# ===============================================

if (show_regulation && !is.null(gene_regulation)) {
  annotation_row <- gene_regulation
  annotation_colors[["Regulation"]] <- c(Up = "#E69F00", Down = "#009E73")
} else {
  annotation_row <- NULL
}

# =============================================================================
# 8. Plot heatmap
# =============================================================================

palette = grDevices::colorRampPalette(c("#3B4CC0", "white", "#d7191c"))(100)

p <- pheatmap::pheatmap(
  mat_top,
  cluster_rows = cluster_rows,
  cluster_cols = cluster_cols,
  show_rownames = show_rownames,
  show_colnames = show_colnames,
  annotation_col = ann_col,
  annotation_row = annotation_row,
  annotation_colors = annotation_colors,
  annotation_names_col = FALSE,
  annotation_names_row = FALSE,
  color = palette,
  border_color = NA,
  angle_col = 45,
  main = paste("Top", length(genes_sel), "genes heatmap")
)

print(p)

# =============================================================================
# 10. Return object
# =============================================================================

# Seed handling
seed <- if (is.null(seed)) {
  "not set"
} else {
  as.character(seed)
}

# Parameters
params <- list(
  timestamp = Sys.time(),
  group_col = group_col,
  top_n = top_n,
  use_variance = use_variance,
  zscore = zscore,
  cluster_rows = cluster_rows,
  cluster_cols = cluster_cols,
  dist_method = "euclidean",
  clustering_method = "complete",
  seed = seed
)

# Final object
obj <- list(
  genes_used = genes_sel,
  gene_ids = genes_sel_ids,
  heatmap_matrix = mat_top,
  annotation_col = ann_col,
  annotation_row = annotation_row,
  comparison = comparison_label,
  params = params,
  plot = p
)

class(obj) <- "heatmap_result"

# =============================================================================
# 11. Attach to project
# =============================================================================

if (save) {

  proj <- .attach_to_project(
    proj,
    obj,
    slot = "analyses",
    subtype = "heatmap",
    log = list(
      n = length(genes_sel),
      group = group_col,
      seed = seed
    )
  )
}

print(obj)

return(invisible(proj))

}

# =============================================================================
# 12. Print S3
# =============================================================================
#' Print method for GO objects
#' @name heatmap_result
#' @docType class
NULL
#' @method print heatmap_result
#' @export

print.heatmap_result <- function(x, ...) {

.print_header("Heatmap Result")

.print_block("Heatmap info", function() {
  cat("Genes used:      ", length(x$genes_used), "\n", sep = "")
  cat("Z-score:         ", x$params$zscore, "\n", sep = "")
  cat("Top n genes:     ", x$params$top_n, "\n", sep = "")
  cat("Cluster rows:    ", x$params$cluster_rows, "\n", sep = "")
  cat("Cluster cols:    ", x$params$cluster_cols, "\n", sep = "")
  cat("Seed:            ", x$params$seed, "\n", sep = "")
})

.print_block("Top 5 genes", function(){
  print(utils::head(x$genes_used, n = 5))
})

invisible(x)

}
