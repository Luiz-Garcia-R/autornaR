# ============================================================================ #
#                     ### Auxiliary general functions ###                      #
# ============================================================================ #

# =============================================================================
# Auxiliary print functions
# =============================================================================
#' @keywords internal

.print_header <- function(title) {
  cat("\n")
  cat(strrep("=", 50), "\n")
  cat(title, "\n")
  cat(strrep("=", 50), "\n")
}

#' @keywords internal
.print_block <- function(title, content, width = 40) {
  cat("\n", title, "\n", sep = "")
  cat(strrep("-", width), "\n")
  content()
  cat(strrep("-", width), "\n")
}

# =============================================================================
# Attach to project
# =============================================================================
#' @keywords internal

.attach_to_project <- function(proj,
                               obj,
                               slot,
                               subtype,
                               log = list()) {

  slot <- as.character(slot)

  if (!slot %in% c("input", "data", "analyses", "qc")) {
    stop("Invalid slot.")
  }

  # Ensure base structure
  if (is.null(proj[[slot]])) {
    proj[[slot]] <- list()
  }

  # Replace previous object
  proj[[slot]][[subtype]] <- obj

  # ===============================================
  # Logs
  # ===============================================

  if (is.null(proj$logs)) {
    proj$logs <- list()
  }

  proj$logs[[subtype]] <- c(
    list(timestamp = Sys.time()),
    log
  )

  proj
}

# =============================================================================
# Set seed
# =============================================================================
#' @keywords internal

.set_seed <- function(seed) {
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    set.seed(seed)
    return(old_seed)
  }
  return(NULL)
}

# =============================================================================
# Reset seed
# =============================================================================
#' @keywords internal

.reset_seed <- function(old_seed) {
  if (!is.null(old_seed)) {
    .Random.seed <<- old_seed
  }
}

# =============================================================================
# Check dependencies
# =============================================================================
#' @keywords internal

.check_dependencies <- function(pkgs, bioc = FALSE) {

  missing <- pkgs[
    !vapply(pkgs, requireNamespace,
            logical(1), quietly = TRUE)
  ]

  if (length(missing) > 0) {

    if (bioc && !requireNamespace("BiocManager", quietly = TRUE)) {
      stop(
        "Package 'BiocManager' is required to install ",
        "the missing Bioconductor dependencies.\n\n",
        "Install it using:\n",
        "install.packages('BiocManager')",
        call. = FALSE
      )
    }

    installer <- if (bioc) {
      paste0(
        "BiocManager::install(c(",
        paste(sprintf('"%s"', missing), collapse = ", "),
        "))"
      )
    } else {
      paste0(
        "install.packages(c(",
        paste(sprintf('"%s"', missing), collapse = ", "),
        "))"
      )
    }

    stop(
      paste0(
        "Missing required packages: ",
        paste(missing, collapse = ", "),
        "\n\nInstall using:\n",
        installer
      ),
      call. = FALSE
    )
  }
}

# =============================================================================
# Smart pathway naming
# =============================================================================
#' @keywords internal

.smart_pathway_name <- function(x, max_words = 6) {

  vapply(
    x,
    function(xx) {

      if (is.na(xx) || !nzchar(xx)) {
        return("Unknown_Pathway")
      }

      # 1. Remove prefixes
      xx <- gsub("^(REACTOME_|KEGG_|HALLMARK_|GOBP_|GO_)", "", xx)

      # 2. Normalize
      xx <- gsub("_", " ", xx)
      xx <- tolower(xx)

      # 3. Smart substitution (semantic compression)
      xx <- gsub("positive regulation of", "+reg.", xx)
      xx <- gsub("negative regulation of", "-reg.", xx)
      xx <- gsub("regulation of", "reg.", xx)

      xx <- gsub("immune response", "immune resp.", xx)
      xx <- gsub("inflammatory response", "inflammation", xx)

      xx <- gsub("b cell", "b-cell", xx)
      xx <- gsub("t cell", "t-cell", xx)

      xx <- gsub("mediated", "", xx)

      words <- unlist(strsplit(xx, "\\s+"))
      words <- words[nzchar(words)]

      if (length(words) > 1) {
        words <- words[c(TRUE, words[-1] != words[-length(words)])]
      }

      priority <- c(
        "immune","inflammation","interferon","cytokine",
        "apoptosis","cell","dna","repair",
        "metabolism","glycolysis","lipid",
        "signaling","mtor","nfkb","jak","stat"
      )

      idx_priority <- which(words %in% priority)
      if (length(idx_priority) > 0) {
        words <- c(words[idx_priority], words[-idx_priority])
      }

      words <- head(words, max_words)

      out <- paste(words, collapse = " ")
      out <- tools::toTitleCase(out)

      out <- gsub("\\s+", " ", out)
      out <- trimws(out)

      if (!nzchar(out)) {
        out <- "Unknown_Pathway"
      }

      out
    },
    FUN.VALUE = character(1)
  )
}

# =============================================================================
# Go enrichment
# =============================================================================
#' @keywords internal

.run_go_enrichment <- function(
    gene_ids,
    OrgDb,
    from_type = "ENSEMBL",
    ont = "BP",
    p_cutoff = 0.1
) {

  if (length(gene_ids) == 0) return(NULL)

  keytype_map <- c(
    ENSEMBL = "ENSEMBL",
    ENTREZ  = "ENTREZID",
    SYMBOL  = "SYMBOL"
  )

  if (!from_type %in% names(keytype_map)) {
    stop("Unsupported gene_id_type: ", from_type)
  }

  if (from_type != "ENTREZ") {

    mapped <- clusterProfiler::bitr(
      gene_ids,
      fromType = keytype_map[[from_type]],
      toType = "ENTREZID",
      OrgDb = OrgDb
    )

    if (nrow(mapped) == 0) return(NULL)

    gene_ids <- mapped$ENTREZID
  }

  ego <- clusterProfiler::enrichGO(
    gene = gene_ids,
    OrgDb = OrgDb,
    keyType = "ENTREZID",
    ont = ont,
    pAdjustMethod = "BH",
    qvalueCutoff = p_cutoff,
    readable = TRUE
  )

  return(ego)
}

# =============================================================================
# Heatmap gene selection
# =============================================================================
#' @keywords internal

.select_heatmap_genes <- function(expr_mat,
                                  res_df = NULL,
                                  genes = NULL,
                                  use_variance = FALSE,
                                  top_n = 100) {

  if (!is.null(res_df)) {

    if ("padj" %in% colnames(res_df) && sum(!is.na(res_df$padj)) > 0) {
      score_col <- "padj"
    } else if ("pvalue" %in% colnames(res_df)) {
      score_col <- "pvalue"
    } else {
      stop("Comparison results must contain 'padj' or 'pvalue'.")
    }

    genes_sel <- rownames(
      head(res_df[order(res_df[[score_col]]), , drop = FALSE], top_n)
    )

  } else if (!is.null(genes)) {

    genes_sel <- genes

  } else if (use_variance) {

    var_genes <- apply(expr_mat, 1, var, na.rm = TRUE)
    genes_sel <- names(sort(var_genes, decreasing = TRUE))[1:min(top_n, length(var_genes))]

  } else {

    stop("No gene selection method provided.")
  }

  # Check if genes exist in matrix
  genes_sel <- genes_sel[genes_sel %in% rownames(expr_mat)]

  if (length(genes_sel) == 0)
    stop("No selected genes found in expression matrix.")

  missing <- setdiff(genes_sel, rownames(expr_mat))

  if (length(missing) > 0)
    message("[rna.heatmap] ", length(missing), " genes not found in expression matrix.")

  genes_sel
}

# =============================================================================
# Resolve gene identifiers
# =============================================================================
#' @keywords internal

.resolve_gene_ids <- function(genes,
                              expr_mat,
                              gene_annotation = NULL) {

  if (is.null(genes) || length(genes) == 0) {
    stop("'genes' must contain at least one gene identifier.")
  }

  genes <- as.character(genes)

  if (anyNA(genes) || any(genes == "")) {
    stop("'genes' cannot contain NA or empty values.")
  }

  gene_ids <- rownames(expr_mat)

  if (is.null(gene_ids)) {
    stop("Expression matrix must contain gene IDs as rownames.")
  }

  resolved <- character()
  missing <- character()
  ambiguous <- character()

  # Normalize Ensembl version suffixes for matching
  clean_ids <- sub("\\..*$", "", gene_ids)

  for (gene in genes) {

    # Direct ID match
    idx <- match(gene, gene_ids)

    if (!is.na(idx)) {
      resolved <- c(resolved, gene_ids[idx])
      next
    }

    # Symbol lookup
    if (!is.null(gene_annotation)) {

      if (!all(c("gene_id", "symbol") %in%
               colnames(gene_annotation))) {
        stop("Invalid gene annotation structure.")
      }

      idx <- which(
        !is.na(gene_annotation$symbol) &
          gene_annotation$symbol == gene
      )

      if (length(idx) > 0) {

        annotation_ids <- sub(
          "\\..*$",
          "",
          gene_annotation$gene_id[idx]
        )

        matched_ids <- gene_ids[
          clean_ids %in% annotation_ids
        ]

        matched_ids <- unique(matched_ids)

        if (length(matched_ids) > 0) {

          if (length(matched_ids) > 1) {
            ambiguous <- c(ambiguous, gene)
          }

          resolved <- c(resolved, matched_ids)
          next
        }
      }
    }

    missing <- c(missing, gene)
  }

  resolved <- unique(resolved)

  if (length(ambiguous) > 0) {
    warning(
      "Some gene symbols matched multiple gene IDs: ",
      paste(unique(ambiguous), collapse = ", "),
      ". All matching IDs were retained.",
      call. = FALSE
    )
  }

  if (length(missing) > 0) {
    warning(
      "Some genes could not be resolved and were ignored: ",
      paste(unique(missing), collapse = ", "),
      call. = FALSE
    )
  }

  if (length(resolved) == 0) {
    stop(
      "None of the supplied genes were found in the expression matrix ",
      "or available annotation."
    )
  }

  resolved
}

# =============================================================================
# Get gene labels
# =============================================================================
#' @keywords internal

.get_gene_labels <- function(genes,
                             gene_annotation = NULL,
                             unique = TRUE) {

  genes <- as.character(genes)

  # Default labels: original gene IDs
  gene_labels <- genes

  if (!is.null(gene_annotation)) {

    if (!all(c("gene_id", "symbol") %in%
             colnames(gene_annotation))) {
      stop("Invalid gene annotation structure.")
    }

    annotation_ids <- sub(
      "\\..*$",
      "",
      gene_annotation$gene_id
    )

    genes_clean <- sub("\\..*$", "", genes)

    idx <- match(genes_clean, annotation_ids)

    mapped_symbols <- gene_annotation$symbol[idx]

    valid_symbols <- !is.na(mapped_symbols) &
      mapped_symbols != ""

    gene_labels[valid_symbols] <- mapped_symbols[valid_symbols]
  }

  if (unique) {
    gene_labels <- make.unique(gene_labels)
  }

  names(gene_labels) <- genes

  gene_labels
}

# =============================================================================
# Get gene annotation
# =============================================================================
#' @keywords internal

.align_gene_annotation <- function(gene_annotation, expr_mat) {

  if (is.null(gene_annotation)) {
    stop("Gene annotation not found.")
  }

  genes_expr <- rownames(expr_mat)

  if (is.null(genes_expr)) {
    stop("Expression matrix must have rownames.")
  }

  genes_expr_clean <- sub("\\..*$", "", genes_expr)
  gene_annotation$gene_id <- sub("\\..*$", "", gene_annotation$gene_id)

  idx <- match(genes_expr_clean, gene_annotation$gene_id)

  aligned <- gene_annotation[idx, , drop = FALSE]
  aligned$gene_id <- genes_expr_clean

  return(aligned)
}

# =============================================================================
# Detect organism
# =============================================================================
#' @keywords internal
#' @importFrom stats na.omit

.detect_organism <- function(ids) {
  ids <- na.omit(ids)
  ids <- ids[1:min(100, length(ids))]
  ids <- sub("\\..*$", "", ids)

  if (mean(grepl("^ENSG", ids)) > 0.8) return("human")
  if (mean(grepl("^ENSMUSG", ids)) > 0.8) return("mouse")
  if (mean(grepl("^ENSDARG", ids)) > 0.8) return("zebrafish")

  return("unknown")
}

# =============================================================================
# Normalize sample names
# =============================================================================
#' @keywords internal

.normalize_sample_names <- function(x) {

  x <- trimws(x)

  x <- gsub(
    "\\.(bam|counts|txt|csv)$",
    "",
    x,
    ignore.case = TRUE
  )

  x
}

# =============================================================================
# Bootstrap AUC
# =============================================================================
#' @keywords internal

.bootstrap_auc <- function(df, group_col, safe_gene_labels, method, score_method, n_boot = 1000) {

  aucs <- numeric(n_boot)

  for (i in seq_len(n_boot)) {

    idx <- unlist(
      lapply(split(seq_len(nrow(df)), df[[group_col]]),
             function(i) sample(i, length(i), replace = TRUE))
    )

    df_boot <- df[idx, , drop = FALSE]

    # ===============================================
    # prediction
    # ===============================================

    if (method == "single_gene") {

      pred <- df_boot[[safe_gene_labels[1]]]

    } else if (method == "logistic") {

      formula_str <- paste(group_col, "~", paste(safe_gene_labels, collapse = " + "))

      model <- stats::glm(
        as.formula(formula_str),
        data = df_boot,
        family = stats::binomial
      )

      pred <- stats::predict(model, type = "response")

    } else if (method == "signature") {

      if (score_method == "mean") {

        pred <- rowMeans(df_boot[, safe_gene_labels, drop = FALSE])

      } else if (score_method == "pca") {

        pca <- prcomp(df_boot[, safe_gene_labels, drop = FALSE], scale. = TRUE)
        pc1 <- pca$x[, 1]

        # Force direction
        if (cor(pc1, df_boot[[group_col]]) < 0) {
          pc1 <- -pc1
        }

        pred <- pc1

      }
    }

    # ===============================================
    # ROC
    # ===============================================

    if (length(unique(pred)) < 2) {
      aucs[i] <- NA
      next
    }

    logistic_obj <- pROC::roc(
      df_boot[[group_col]],
      pred,
      quiet = TRUE
    )

    aucs[i] <- as.numeric(pROC::auc(logistic_obj))
  }

  aucs <- aucs[!is.na(aucs)]

  ci_boot <- quantile(aucs, probs = c(0.025, 0.975), na.rm = TRUE)

  list(
    auc_boot = aucs,
    ci_boot = ci_boot
  )
}


# =============================================================================
# Prepare expression data for WGCNA
# =============================================================================
#' @keywords internal

.prepare_wgcna_data <- function(
    expr_mat,
    metadata,
    genes_n = 10000,
    verbose = TRUE
) {

# ===============================================
# Validate arguments
# ===============================================

if (!is.null(genes_n)) {

  if (length(genes_n) != 1L ||
      !is.numeric(genes_n) ||
      !is.finite(genes_n) ||
      genes_n < 1 ||
      genes_n != floor(genes_n) ||
      genes_n > .Machine$integer.max) {

    stop("`genes_n` must be a positive integer or NULL.")
  }

  genes_n <- as.integer(genes_n)
}

if (!is.logical(verbose) ||
    length(verbose) != 1L ||
    is.na(verbose)) {

  stop("`verbose` must be TRUE or FALSE.")
}

# ===============================================
# Validate expression matrix
# ===============================================

if (!is.matrix(expr_mat) || !is.numeric(expr_mat)) {
  stop("Expression data must be a numeric matrix.")
}

if (nrow(expr_mat) < 2L || ncol(expr_mat) < 3L) {
  stop(
    "Expression matrix must contain at least 2 genes ",
    "and 3 samples."
  )
}

if (is.null(rownames(expr_mat)) ||
    is.null(colnames(expr_mat)) ||
    anyNA(rownames(expr_mat)) ||
    anyNA(colnames(expr_mat)) ||
    any(!nzchar(trimws(rownames(expr_mat)))) ||
    any(!nzchar(trimws(colnames(expr_mat)))) ||
    anyDuplicated(rownames(expr_mat)) ||
    anyDuplicated(colnames(expr_mat))) {

  stop(
    "Expression matrix must have unique, non-empty gene ",
    "and sample identifiers."
  )
}

# Work on local objects.
expr <- expr_mat

# ===============================================
# Validate and align metadata
# ===============================================

if (is.null(metadata) || !is.data.frame(metadata)) {
  stop("Metadata must be a data.frame.")
}

if ("Sample" %in% colnames(metadata)) {

  sample_ids <- as.character(metadata$Sample)

} else {

  sample_ids <- rownames(metadata)

  if (is.null(sample_ids)) {
    stop(
      "Metadata must contain a 'Sample' column ",
      "or sample IDs as row names."
    )
  }
}

if (anyNA(sample_ids) ||
    any(!nzchar(trimws(sample_ids))) ||
    anyDuplicated(sample_ids)) {

  stop(
    "Metadata sample identifiers must be non-missing, ",
    "non-empty and unique."
  )
}

rownames(metadata) <- sample_ids

missing_samples <- setdiff(colnames(expr), sample_ids)

if (length(missing_samples) > 0L) {
  stop(
    "The following expression samples are missing from metadata: ",
    paste(missing_samples, collapse = ", ")
  )
}

# Preserve expression-matrix sample order.
metadata <- metadata[colnames(expr), , drop = FALSE]

# ===============================================
# Record initial dimensions
# ===============================================

initial_genes <- rownames(expr)
initial_samples <- colnames(expr)

n_genes_initial <- nrow(expr)
n_samples_initial <- ncol(expr)

if (verbose) {
  message(
    "[WGCNA] Initial data: ",
    n_genes_initial, " genes and ",
    n_samples_initial, " samples."
  )
}

# ===============================================
# Exclude genes with invalid or zero variance
# ===============================================

gene_var <- apply(expr, 1L, stats::var)

eligible <- is.finite(gene_var) & gene_var > 0

genes_invalid_variance <- rownames(expr)[!eligible]

expr <- expr[eligible, , drop = FALSE]
gene_var <- gene_var[eligible]

if (nrow(expr) < 2L) {
  stop("Fewer than 2 genes with non-zero variance remain.")
}

# ===============================================
# Select most variable genes
# ===============================================

ord <- order(gene_var, decreasing = TRUE)

if (!is.null(genes_n)) {
  ord <- head(ord, min(genes_n, length(ord)))
}

expr <- expr[ord, , drop = FALSE]

genes_selected <- rownames(expr)

genes_excluded_selection <- setdiff(
  setdiff(initial_genes, genes_invalid_variance),
  genes_selected
)

if (verbose) {
  message(
    "[WGCNA] Selected ",
    nrow(expr), " variable genes."
  )
}

# ===============================================
# Prepare data for WGCNA
# ===============================================

# WGCNA expects samples in rows and genes in columns.
datExpr <- t(expr)

# ===============================================
# Quality control
# ===============================================

gsg <- WGCNA::goodSamplesGenes(
  datExpr,
  verbose = 0
)

# Record exclusions before filtering.
samples_removed_qc <- rownames(datExpr)[!gsg$goodSamples]
genes_removed_qc <- colnames(datExpr)[!gsg$goodGenes]

if (length(samples_removed_qc) > 0L ||
    length(genes_removed_qc) > 0L) {

  if (verbose) {
    message(
      "[WGCNA] Removing ",
      length(samples_removed_qc), " problematic samples and ",
      length(genes_removed_qc), " problematic genes."
    )
  }
}

datExpr <- datExpr[
  gsg$goodSamples,
  gsg$goodGenes,
  drop = FALSE
]

# Keep metadata synchronized with retained samples.
metadata <- metadata[
  rownames(datExpr),
  ,
  drop = FALSE
]

if (nrow(datExpr) < 3L || ncol(datExpr) < 2L) {
  stop(
    "Insufficient samples or genes remain after quality control."
  )
}

# ===============================================
# Return prepared data and provenance
# ===============================================

list(
  datExpr = datExpr,
  metadata = metadata,

  n_genes_initial = n_genes_initial,
  n_samples_initial = n_samples_initial,

  n_genes = ncol(datExpr),
  n_samples = nrow(datExpr),

  genes_used = colnames(datExpr),
  samples_used = rownames(datExpr),

  genes_invalid_variance = genes_invalid_variance,
  genes_excluded_selection = genes_excluded_selection,
  genes_removed_qc = genes_removed_qc,
  samples_removed_qc = samples_removed_qc
)
}

# =============================================================================
# Prepare expression data for WGCNA
# =============================================================================
#' @keywords internal

.calculate_wgcna_metrics <- function(datExpr, MEs, wgcna_obj) {

  net <- wgcna_obj$network
  genes_modules <- wgcna_obj$genes_modules

  # ===============================================
  # Intramodular connectivity
  # ===============================================

  connectivity <- vector("list", length(net$blockGenes))

  for (b in seq_along(net$blockGenes)) {

    block_idx <- net$blockGenes[[b]]

    block_expr <- datExpr[, block_idx, drop = FALSE]
    block_colors <- net$colors[block_idx]

    adj <- WGCNA::adjacency(
      block_expr,
      power = wgcna_obj$power,
      type = wgcna_obj$network_type
    )

    connectivity[[b]] <- WGCNA::intramodularConnectivity(
      adj,
      colors = block_colors
    )

    rownames(connectivity[[b]]) <- colnames(block_expr)
  }

  connectivity <- do.call(rbind, connectivity)

  # ===============================================
  # Module membership (kME)
  # ===============================================

  kME_matrix <- stats::cor(
    datExpr,
    MEs,
    use = "pairwise.complete.obs",
    method = wgcna_obj$cor_method
  )

  gene_module <- as.character(genes_modules$Module)

  gene_idx <- match(
    genes_modules$Gene,
    rownames(kME_matrix)
  )

  kME <- vapply(seq_along(gene_module), function(i) {

    if (is.na(gene_module[i]) ||
        gene_module[i] %in% c("0", "grey")) {
      return(NA_real_)
    }

    me_name <- paste0("ME", gene_module[i])

    if (!me_name %in% colnames(kME_matrix)) {
      return(NA_real_)
    }

    kME_matrix[gene_idx[i], me_name]

  }, numeric(1))

  # ===============================================
  # Organize gene metrics
  # ===============================================

  connectivity_idx <- match(
    genes_modules$Gene,
    rownames(connectivity)
  )

  gene_metrics <- data.frame(
    Gene = genes_modules$Gene,
    Module = genes_modules$Module,
    ModuleColor = genes_modules$ModuleColor,
    kME = kME,
    kWithin = connectivity[connectivity_idx, "kWithin"],
    kTotal = connectivity[connectivity_idx, "kTotal"],
    kOut = connectivity[connectivity_idx, "kOut"],
    stringsAsFactors = FALSE
  )

  # ===============================================
  # Safe summary functions
  # ===============================================

  safe_mean <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    mean(x, na.rm = TRUE)
  }

  safe_median <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    stats::median(x, na.rm = TRUE)
  }

  # ===============================================
  # Module summary
  # ===============================================

  module_data <- gene_metrics[
    !is.na(gene_metrics$ModuleColor) &
      gene_metrics$ModuleColor != "grey",
    ,
    drop = FALSE
  ]

  module_groups <- split(
    module_data,
    module_data$ModuleColor
  )

  module_summary <- do.call(
    rbind,
    lapply(module_groups, function(x) {

      data.frame(
        Module = x$Module[1],
        ModuleColor = x$ModuleColor[1],
        NGenes = nrow(x),
        Mean_kME = safe_mean(x$kME),
        Median_kME = safe_median(x$kME),
        Mean_kWithin = safe_mean(x$kWithin),
        Median_kWithin = safe_median(x$kWithin),
        stringsAsFactors = FALSE
      )
    })
  )

  rownames(module_summary) <- NULL

  module_summary <- module_summary[
    order(module_summary$NGenes, decreasing = TRUE),
  ]

  list(
    gene_metrics = gene_metrics,
    module_summary = module_summary
  )
}

# =============================================================================
# Build independent WGCNA network for a group
# =============================================================================
#' @keywords internal

.build_wgcna_group_network <- function(
    datExpr,
    power,
    network_type,
    tom_type,
    cor_method,
    max_block_size,
    min_module_size,
    deep_split,
    reassign_threshold,
    merge_cut_height,
    numeric_labels,
    pam_respects_dendro,
    threads = NULL
) {

  cor <- WGCNA::cor

  wgcna_args <- list(
    datExpr = datExpr,
    power = power,
    networkType = network_type,
    TOMType = tom_type,
    corType = cor_method,
    maxBlockSize = max_block_size,
    minModuleSize = min_module_size,
    deepSplit = deep_split,
    reassignThreshold = reassign_threshold,
    mergeCutHeight = merge_cut_height,
    numericLabels = numeric_labels,
    pamRespectsDendro = pam_respects_dendro,
    saveTOMs = FALSE,
    verbose = 1
  )

  if (!is.null(threads)) {
    wgcna_args$nThreads <- as.integer(threads)
  }

  net <- do.call(
    WGCNA::blockwiseModules,
    wgcna_args
  )

  # Standardize module labels as colors
  colors <- if (numeric_labels) {
    WGCNA::labels2colors(net$colors)
  } else {
    as.character(net$colors)
  }

  names(colors) <- colnames(datExpr)

  list(
    network = net,
    colors = colors,
    MEs = net$MEs
  )
}

# =============================================================================
# Calculate module hub stability
# =============================================================================
#' @keywords internal

.calculate_wgcna_hub_stability <- function(
    datExpr_reference,
    datExpr_test,
    reference_colors,
    hub_quantile = 0.90
) {

  # ===============================================
  # Align genes and module assignments
  # ===============================================

  common_genes <- intersect(
    colnames(datExpr_reference),
    colnames(datExpr_test)
  )

  if (length(common_genes) < 3) {
    return(data.frame())
  }

  datExpr_reference <- datExpr_reference[
    ,
    common_genes,
    drop = FALSE
  ]

  datExpr_test <- datExpr_test[
    ,
    common_genes,
    drop = FALSE
  ]

  reference_colors <- reference_colors[common_genes]

  if (anyNA(reference_colors)) {
    stop("Some genes are missing module assignments.")
  }

  # Exclude unassigned genes
  modules <- unique(as.character(reference_colors))

  modules <- modules[
    !modules %in% c("grey", "0", "NA")
  ]

  if (length(modules) == 0) {
    return(data.frame())
  }

  # ===============================================
  # Calculate module eigengenes using fixed module membership
  # ===============================================

  module_colors <- setNames(
    as.character(reference_colors),
    common_genes
  )

  me_reference <- WGCNA::moduleEigengenes(
    datExpr_reference,
    colors = module_colors,
    excludeGrey = TRUE
  )$eigengenes

  me_test <- WGCNA::moduleEigengenes(
    datExpr_test,
    colors = module_colors,
    excludeGrey = TRUE
  )$eigengenes

  # ===============================================
  # Calculate module membership and hub stability
  # ===============================================

  results <- vector("list", length(modules))

  for (i in seq_along(modules)) {

    module <- modules[i]

    genes <- names(reference_colors)[
      as.character(reference_colors) == module
    ]

    me_name <- paste0("ME", module)

    if (!me_name %in% colnames(me_reference) ||
        !me_name %in% colnames(me_test)) {
      next
    }

    if (length(genes) < 3) next

    # Calculate kME in both groups
    kME_reference <- stats::cor(
      datExpr_reference[, genes, drop = FALSE],
      me_reference[, me_name],
      use = "pairwise.complete.obs"
    )

    kME_test <- stats::cor(
      datExpr_test[, genes, drop = FALSE],
      me_test[, me_name],
      use = "pairwise.complete.obs"
    )

    kME_reference <- as.numeric(kME_reference)
    kME_test <- as.numeric(kME_test)

    names(kME_reference) <- genes
    names(kME_test) <- genes

    # Retain genes with valid kME in both groups
    valid <- is.finite(kME_reference) &
      is.finite(kME_test)

    kME_reference <- kME_reference[valid]
    kME_test <- kME_test[valid]

    n_genes <- length(kME_reference)

    if (n_genes < 3) next

    # ===============================================
    # Identify top hubs
    # ===============================================

    n_hubs <- max(
      1,
      ceiling(n_genes * (1 - hub_quantile))
    )

    hubs_reference <- names(
      sort(abs(kME_reference), decreasing = TRUE)
    )[seq_len(n_hubs)]

    hubs_test <- names(
      sort(abs(kME_test), decreasing = TRUE)
    )[seq_len(n_hubs)]

    common_hubs <- intersect(
      hubs_reference,
      hubs_test
    )

    union_hubs <- union(
      hubs_reference,
      hubs_test
    )

    # ===============================================
    # Calculate stability metrics
    # ===============================================

    kME_correlation <- if (
      stats::sd(kME_reference) > 0 &&
      stats::sd(kME_test) > 0
    ) {
      stats::cor(
        kME_reference,
        kME_test,
        method = "pearson"
      )
    } else {
      NA_real_
    }

    results[[i]] <- data.frame(
      Module = module,
      N_genes = n_genes,
      N_hubs = n_hubs,
      Hub_overlap = length(common_hubs),
      Hub_Jaccard = length(common_hubs) / length(union_hubs),
      kME_correlation = kME_correlation,
      stringsAsFactors = FALSE
    )
  }

  # ===============================================
  # Return results
  # ===============================================

  results <- Filter(Negate(is.null), results)

  if (length(results) == 0) {
    return(data.frame())
  }

  results <- do.call(rbind, results)

  rownames(results) <- NULL

  results
}

# =============================================================================
# Calculate intramodular adjacency and extract network edges
# =============================================================================
#' @keywords internal

.calculate_wgcna_module_adjacency <- function(
    wgcna_obj,
    module,
    edge_threshold,
    datExpr = wgcna_obj$datExpr,
    hub_quantile = 0.90
) {

  # ===============================================
  # Retrieve network information
  # ===============================================

  net <- wgcna_obj$network
  genes_modules <- wgcna_obj$genes_modules

  if (is.null(net$blockGenes) || length(net$blockGenes) == 0L) {
    stop("WGCNA block information is missing.", call. = FALSE)
  }

    # ===============================================
    # Validate hub quantile
    # ===============================================

    if (!is.numeric(hub_quantile) ||
        length(hub_quantile) != 1L ||
        is.na(hub_quantile) ||
        !is.finite(hub_quantile) ||
        hub_quantile < 0 ||
        hub_quantile > 1) {
      stop(
        "`hub_quantile` must be a finite numeric value between 0 and 1.",
        call. = FALSE
      )
    }

  # ===============================================
  # Identify module genes
  # ===============================================

  module <- as.character(module)

  module_map <- unique(
    genes_modules[
      ,
      c("Module", "ModuleColor"),
      drop = FALSE
    ]
  )

  selected_module <- module_map[
    as.character(module_map$Module) == module,
    ,
    drop = FALSE
  ]

  if (nrow(selected_module) == 0L) {
    stop(
      sprintf("Module '%s' was not found in the WGCNA network.", module),
      call. = FALSE
    )
  }

  if (nrow(selected_module) > 1L) {
    stop(
      "The selected module is associated with multiple colors.",
      call. = FALSE
    )
  }

  module_color <- as.character(selected_module$ModuleColor[1])

  if (module_color == "grey") {
    stop(
      "The grey module cannot be visualized as a co-expression module.",
      call. = FALSE
    )
  }

  module_genes <- as.character(
    genes_modules$Gene[
      as.character(genes_modules$Module) == module
    ]
  )

  if (anyDuplicated(module_genes)) {
    stop(
      "Duplicated genes were found in the module assignments.",
      call. = FALSE
    )
  }

  if (length(module_genes) < 2L) {
    stop(
      "The selected module must contain at least two genes.",
      call. = FALSE
    )
  }

  # ===============================================
  # Match genes to expression matrix
  # ===============================================

  gene_idx <- match(
    module_genes,
    colnames(datExpr)
  )

  if (anyNA(gene_idx)) {
    stop(
      "Some module genes were not found in the expression matrix.",
      call. = FALSE
    )
  }

  # ===============================================
  # Build node table
  # ===============================================

  nodes <- data.frame(
    name = module_genes,
    gene = module_genes,
    module = module,
    module_color = module_color,
    stringsAsFactors = FALSE
  )

  # ===============================================
  # Reconstruct adjacency by block
  # ===============================================

  edge_list <- vector("list", length(net$blockGenes))

  # Store intramodular connectivity
  k_within <- setNames(
    numeric(length(module_genes)),
    module_genes
  )

  for (b in seq_along(net$blockGenes)) {

    block_idx <- net$blockGenes[[b]]

    # Select genes belonging to the requested module
    selected_idx <- intersect(
      block_idx,
      gene_idx
    )

    if (length(selected_idx) < 2L) {
      next
    }

    block_expr <- datExpr[
      ,
      selected_idx,
      drop = FALSE
    ]

    # Reconstruct adjacency using original network parameters
    adj <- WGCNA::adjacency(
      block_expr,
      power = wgcna_obj$power,
      type = wgcna_obj$network_type,
      corFnc = if (wgcna_obj$cor_method == "pearson") {
        "cor"
      } else {
        "bicor"
      },
      corOptions = "use = 'p'"
    )

    # Calculate intramodular connectivity
    connectivity <- WGCNA::intramodularConnectivity(
      adj,
      colors = rep(module_color, ncol(adj))
    )

    k_within[rownames(adj)] <- connectivity$kWithin

    # Extract upper-triangular edges above threshold
    edge_idx <- which(
      upper.tri(adj) &
        is.finite(adj) &
        adj >= edge_threshold,
      arr.ind = TRUE
    )

    if (nrow(edge_idx) == 0L) {
      next
    }

    edge_list[[b]] <- data.frame(
      from = rownames(adj)[edge_idx[, 1]],
      to = colnames(adj)[edge_idx[, 2]],
      adjacency = adj[edge_idx],
      stringsAsFactors = FALSE
    )
  }

  # Identify hub genes based on intramodular connectivity
  k_within <- k_within[nodes$name]

  if (anyNA(k_within)) {
    stop(
      "Intramodular connectivity could not be calculated for all module genes.",
      call. = FALSE
    )
  }

  nodes$kWithin <- unname(k_within)

  if (hub_quantile == 1) {

    hub_cutoff <- NULL
    nodes$is_hub <- FALSE
    nodes$hub_rank <- NA_integer_

  } else {

  hub_cutoff <- stats::quantile(
    nodes$kWithin,
    probs = hub_quantile,
    na.rm = TRUE,
    names = FALSE
  )

  nodes$is_hub <- nodes$kWithin >= hub_cutoff

  nodes$hub_rank <- rank(
    -nodes$kWithin,
    ties.method = "min"
  )
}

  # ===============================================
  # Combine edges
  # ===============================================

  edge_list <- Filter(
    Negate(is.null),
    edge_list
  )

  if (length(edge_list) == 0L) {

    edges <- data.frame(
      from = character(),
      to = character(),
      adjacency = numeric(),
      stringsAsFactors = FALSE
    )

  } else {

    edges <- do.call(rbind, edge_list)

    rownames(edges) <- NULL
  }

  # ===============================================
  # Return results
  # ===============================================

  list(
    nodes = nodes,
    edges = edges,
    module = module,
    module_color = module_color,
    hub_cutoff = hub_cutoff,
    hub_quantile = hub_quantile,
    n_genes = nrow(nodes),
    n_hubs = sum(nodes$is_hub),
    n_edges = nrow(edges)
  )
}

# =============================================================================
# Get group-specific WGCNA data
# =============================================================================
#' @keywords internal

.get_wgcna_group_data <- function(
    project,
    wgcna_obj,
    group = NULL
) {

  datExpr <- wgcna_obj$datExpr
  MEs <- wgcna_obj$MEs

  # ===============================================
  # Global analysis
  # ===============================================

  if (is.null(group)) {
    return(list(
      datExpr = datExpr,
      MEs = MEs,
      group = NULL,
      n_samples = nrow(datExpr)
    ))
  }
  # ===============================================
  # Validate group
  # ===============================================

  if (!is.character(group) ||
      length(group) != 1L ||
      is.na(group) ||
      !nzchar(trimws(group))) {
    stop(
      "`group` must be NULL or a single non-empty character value.",
      call. = FALSE
    )
  }

  # ===============================================
  # Retrieve metadata
  # ===============================================

  metadata <- .get_meta(project)

  if (!all(c("Sample", "Group") %in% colnames(metadata))) {
    stop(
      "Metadata must contain 'Sample' and 'Group' columns.",
      call. = FALSE
    )
  }

  if (anyDuplicated(metadata$Sample)) {
    stop(
      "Metadata contains duplicated sample identifiers.",
      call. = FALSE
    )
  }

  if (anyDuplicated(rownames(datExpr))) {
    stop(
      "Expression matrix contains duplicated sample identifiers.",
      call. = FALSE
    )
  }

  # ===============================================
  # Align metadata to expression matrix
  # ===============================================

  meta_idx <- match(rownames(datExpr), metadata$Sample)

  if (anyNA(meta_idx)) {
    stop(
      "Some expression samples were not found in metadata.",
      call. = FALSE
    )
  }

  sample_groups <- as.character(metadata$Group[meta_idx])

  available_groups <- unique(
    sample_groups[!is.na(sample_groups)]
  )

  if (!group %in% available_groups) {
    stop(
      sprintf(
        "Group '%s' was not found in project metadata. Available groups: %s.",
        group,
        paste(available_groups, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # ===============================================
  # Select group samples
  # ===============================================

  group_idx <- which(
    !is.na(sample_groups) & sample_groups == group
  )

  if (length(group_idx) < 3L) {
    stop(
      sprintf(
        "Group '%s' has fewer than 3 samples.",
        group
      ),
      call. = FALSE
    )
  }

  samples_group <- rownames(datExpr)[group_idx]

  datExpr_group <- datExpr[
    samples_group,
    ,
    drop = FALSE
  ]

  # ===============================================
  # Align eigengenes
  # ===============================================

  if (is.null(rownames(MEs)) ||
      anyDuplicated(rownames(MEs))) {
    stop(
      "Module eigengenes must have unique sample identifiers.",
      call. = FALSE
    )
  }

  me_idx <- match(samples_group, rownames(MEs))

  if (anyNA(me_idx)) {
    stop(
      "Some expression samples were not found in the eigengene matrix.",
      call. = FALSE
    )
  }

  MEs_group <- MEs[
    me_idx,
    ,
    drop = FALSE
  ]

  if (length(group_idx) < 10L) {
    warning(
      sprintf(
        "Group '%s' contains only %d samples. Group-specific network estimates may be unstable.",
        group,
        length(group_idx)
      ),
      call. = FALSE
    )
  }

  list(
    datExpr = datExpr_group,
    MEs = MEs_group,
    group = group,
    n_samples = length(group_idx)
  )
}


# =============================================================================
# Read GTF annotation
# =============================================================================
#' @keywords internal

.read_gtf_annotation <- function(gtf_file) {

.check_dependencies("S4Vectors", bioc = TRUE)

# =================================================
# Validate input
# =================================================

if (is.null(gtf_file) ||
    !is.character(gtf_file) ||
    length(gtf_file) != 1 ||
    is.na(gtf_file) ||
    !nzchar(trimws(gtf_file))) {
  stop("A valid GTF file path must be provided.")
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

# =================================================
# Import GTF
# ===============================================

.check_dependencies(
  "rtracklayer",
  bioc = TRUE
)

gtf <- tryCatch(

  rtracklayer::import(gtf_file),

  error = function(e) {
    stop(
      "Could not import GTF file.\n",
      "Original error: ",
      conditionMessage(e),
      call. = FALSE
    )
  }
)

# ===============================================
# Retrieve gene features
# ===============================================

gtf_metadata <- as.data.frame(S4Vectors::mcols(gtf))


if (!"type" %in% colnames(gtf_metadata)) {
  stop("The imported GTF does not contain a 'type' attribute.")
}

gene_idx <- !is.na(gtf_metadata$type) &
  gtf_metadata$type == "gene"

if (!any(gene_idx)) {
  stop("No gene features were found in the GTF file.")
}

gene_metadata <- gtf_metadata[gene_idx, , drop = FALSE]

# ===============================================
# Extract gene identifiers and symbols
# ===============================================

if (!"gene_id" %in% colnames(gene_metadata)) {
  stop("The GTF file does not contain a 'gene_id' attribute.")
}

if (!"gene_name" %in% colnames(gene_metadata)) {
  stop("The GTF file does not contain a 'gene_name' attribute.")
}

gene_id <- as.character(gene_metadata$gene_id)
symbol <- as.character(gene_metadata$gene_name)

# ===============================================
# Validate extracted identifiers
# ===============================================

valid_ids <- !is.na(gene_id) &
  nzchar(trimws(gene_id))

gene_id <- gene_id[valid_ids]
symbol <- symbol[valid_ids]

if (length(gene_id) == 0) {
  stop("No valid gene identifiers were found in the GTF file.")
}

# Remove Ensembl version suffixes
gene_id <- sub("\\..*$", "", gene_id)

# ===============================================
# Handle duplicated gene identifiers
# ===============================================

if (anyDuplicated(gene_id)) {
  warning(
    "Duplicated gene identifiers detected in the GTF file. ",
    "Only the first occurrence was retained.",
    call. = FALSE
  )
}

keep <- !duplicated(gene_id)

gene_id <- gene_id[keep]
symbol <- symbol[keep]

# ===============================================
# Build annotation table
# ===============================================

gene_annotation <- data.frame(
  gene_id = gene_id,
  symbol = symbol,
  entrez = NA_character_,
  stringsAsFactors = FALSE
)

return(gene_annotation)

}
