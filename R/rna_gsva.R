# =============================================================================
# RNA GSVA
# =============================================================================

#' Gene Set Variation Analysis (GSVA)
#'
#' @description
#'   Estimates pathway activity scores for individual samples using gene
#'   expression data and predefined gene sets. Gene sets can be obtained from
#'   a previous \code{rna_gsea()} analysis, MSigDB collections, or
#'   user-supplied pathways.
#'
#'   Unlike GSEA, which evaluates pathway enrichment between experimental
#'   conditions using a ranked gene list, GSVA-based methods estimate
#'   pathway-level variation across individual samples, allowing downstream
#'   comparisons and longitudinal analyses.
#'
#' @param project An \code{rna_project} object containing normalized gene
#'   expression data.
#'
#' @param source Character specifying the source of gene sets:
#'   \code{"gsea"} to reuse pathways from a previous GSEA analysis,
#'   \code{"msigdb"} to retrieve gene sets from MSigDB, or
#'   \code{"custom"} to use user-supplied pathways.
#'
#' @param gsea Optional object of class \code{gsea_result}, required when
#'   \code{source = "gsea"}.
#'
#' @param pathways Optional named list of gene sets, required when
#'   \code{source = "custom"}. Each element should contain gene identifiers
#'   corresponding to the expression matrix.
#'
#' @param pathway_id_type Character specifying gene identifier for gene mapping:
#'   \code{"gene_id"}, \code{"symbol"}, or \code{"entrez"}.
#'
#' @param pathway_scope Character specifying which pathways to retrieve from
#'   a previous GSEA result: \code{"top"}, \code{"significant"}, or
#'   \code{"all"}. Only applicable when \code{source = "gsea"}.
#'
#' @param geneset_collection Character specifying the MSigDB collection
#'   when \code{source = "msigdb"} (e.g., \code{"H"}, \code{"C2"},
#'   \code{"C5"}).
#'
#' @param geneset_subcollection Optional character specifying an MSigDB
#'   subcollection (e.g., \code{"CP:REACTOME"}, \code{"GO:BP"}).
#'
#' @param method Character specifying the pathway scoring method:
#'   \code{"gsva"}, \code{"ssgsea"}, \code{"zscore"}, or \code{"plage"}.
#'
#' @param kcdf Character specifying the kernel distribution used by GSVA
#'   to estimate expression distributions.
#'
#' @param min_size Integer specifying the minimum number of genes required
#'   for a gene set to be included in the analysis.
#'
#' @param max_size Integer specifying the maximum number of genes allowed
#'   in a gene set.
#'
#' @param save Logical. If \code{TRUE}, stores the GSVA result in the
#'   \code{rna_project} object.
#'
#' @section Gene set sources:
#'   Gene sets can be obtained from three different sources:
#'   \itemize{
#'     \item \strong{GSEA:} reuses pathways from a previous \code{rna_gsea()}
#'       analysis. The \code{pathway_scope} argument determines whether the
#'       top-ranked, statistically significant, or all available pathways are
#'       considered.
#'
#'     \item \strong{MSigDB:} retrieves gene sets directly from Molecular
#'       Signatures Database collections, allowing pathway activity estimation
#'       independently of a previous GSEA analysis.
#'
#'     \item \strong{Custom:} accepts user-defined gene sets, allowing the
#'       evaluation of specific biological signatures or experimental gene
#'       lists.
#'   }
#'
#' @section Scoring methods:
#'   Four methods are available for estimating pathway activity:
#'   \itemize{
#'     \item \strong{GSVA:} estimates variation in pathway activity across
#'       samples using a non-parametric approach based on expression
#'       distributions.
#'
#'     \item \strong{ssGSEA:} calculates enrichment scores for each gene set
#'       within individual samples based on gene expression rankings.
#'
#'     \item \strong{z-score:} combines standardized expression values of genes
#'       within each gene set to estimate pathway-level scores.
#'
#'     \item \strong{PLAGE:} uses singular value decomposition (SVD) to derive
#'       pathway activity scores from the expression profiles of genes within
#'       each set.
#'   }
#'
#'   These methods differ in their scoring assumptions and numerical properties.
#'   Scores obtained using different methods should not be assumed to be
#'   directly comparable.
#'
#' @section Interpretation:
#'   The resulting scores represent relative pathway-level expression patterns
#'   across samples and can be used in downstream analyses, including
#'   differential comparisons, clustering, correlation analysis, and
#'   longitudinal modeling.
#'
#'   Higher scores generally indicate stronger representation of the
#'   corresponding gene expression signature, but do not necessarily demonstrate
#'   increased biochemical activity or functional activation of the pathway.
#'   For PLAGE, score direction is arbitrary and should be interpreted with
#'   respect to the underlying expression patterns.
#'
#'   Results depend on the selected gene sets, gene identifier compatibility,
#'   expression data, and scoring method. Gene sets containing too few or too
#'   many genes after matching to the expression matrix are excluded according
#'   to \code{min_size} and \code{max_size}.
#'
#' @section Pipeline context:
#'   GSVA is typically performed after expression normalization and before
#'   downstream statistical analyses. Unlike GSEA, it does not require a
#'   previous differential expression comparison and can therefore be used
#'   to investigate pathway-level variation across all samples in a project.
#'
#' @return
#'   An object of class \code{gsva_result} containing the pathway activity
#'   scores and associated analysis information.
#'
#' @seealso
#'   \code{\link{rna_gsea}},
#'   \code{\link{rna_compare}},
#'   \code{\link[GSVA]{gsva}}
#'
#' @export

rna_gsva <- function(
    project,
    source = c("gsea", "msigdb", "custom"),
    pathways = NULL,
    pathway_id_type = c("gene_id", "symbol", "entrez"),
    pathway_scope = c("top", "significant", "all"),
    geneset_collection = "H",
    geneset_subcollection = NULL,
    method = c("gsva", "ssgsea", "zscore", "plage"),
    kcdf = "Gaussian",
    min_size = 10,
    max_size = 500,
    save = TRUE
) {

# =============================================================================
# 0. Basic checks
# =============================================================================

source <- match.arg(source)
pathway_scope <- match.arg(pathway_scope)
method <- match.arg(method)
pathway_id_type <- match.arg(pathway_id_type)

.check_dependencies("GSVA", bioc = TRUE)

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

expr <- as.matrix(.get_expr(proj))
organism <- .get_organism(proj)

gene_map <- NULL

# =============================================================================
# 2. Obtain pathways
# =============================================================================

pathway_metadata <- NULL

# ===============================================
# 2.1. gsea
# ===============================================

if (source == "gsea") {

  gsea_obj <- .get_gsea(proj)

  if (is.null(gsea_obj)) {
    stop(
      "No GSEA result found in project. Run rna_gsea() first."
    )
  }

  if (pathway_scope == "all") {

    pathways <- gsea_obj$pathways
    pathway_metadata <- gsea_obj$gsea_full

  } else if (pathway_scope == "significant") {

    sig_names <- gsea_obj$gsea_full$pathway[
      !is.na(gsea_obj$gsea_full$padj) &
        gsea_obj$gsea_full$padj <
        gsea_obj$params$padj_gsea
    ]

    pathways <- gsea_obj$pathways[sig_names]

    pathway_metadata <- gsea_obj$gsea_full[
      !is.na(gsea_obj$gsea_full$padj) &
        gsea_obj$gsea_full$padj <
        gsea_obj$params$padj_gsea,
    ]

  } else if (pathway_scope == "top") {

    top_names <- gsea_obj$gsea_top$pathway

    pathways <- gsea_obj$pathways[top_names]

    pathway_metadata <- gsea_obj$gsea_top
  }

  pathway_id_type <- "gene_id"
}

# ===============================================
# 2.2. MSigDB
# ===============================================

if (source == "msigdb") {

  .check_dependencies("msigdbr")

  species_name <- switch(
    organism,
    human = "Homo sapiens",
    mouse = "Mus musculus",
    zebrafish = "Danio rerio"
  )

  if (is.null(geneset_subcollection)) {

    msig <- msigdbr::msigdbr(
      species = species_name,
      collection = geneset_collection
    )

  } else {

    msig <- msigdbr::msigdbr(
      species = species_name,
      collection = geneset_collection,
      subcollection = geneset_subcollection
    )
  }

  # Detect Ensembl identifiers
  gene_ids <- rownames(expr)

  clean_gene_ids <- sub("\\..*$", "", gene_ids)

  is_ensembl <- length(gene_ids) > 0 &&
    all(grepl("^ENS[A-Z]*G[0-9]+$", clean_gene_ids))

  if (is_ensembl) {

    message(
      "[rna_gsva] Using Ensembl identifiers directly from MSigDB."
    )

    if (!"ensembl_gene" %in% colnames(msig)) {
      stop(
        "MSigDB does not provide the 'ensembl_gene' column."
      )
    }

    msig_ids <- as.character(msig$ensembl_gene)

    pathway_id_type <- "gene_id"

  } else {

    message(
      "[rna_gsva] Using gene annotation to map MSigDB symbols."
    )

    gene_map <- .get_gene_annotation(
      proj,
      required = FALSE
    )

    if (is.null(gene_map)) {
      stop(
        "Gene annotation is required because the expression matrix ",
        "does not use Ensembl gene identifiers. ",
        "Run rna_annotate() first."
      )
    }

    gene_map <- .align_gene_annotation(
      gene_map,
      expr
    )

    if (!"symbol" %in% colnames(gene_map)) {
      stop(
        "Gene annotation does not contain a 'symbol' column."
      )
    }

    gene_symbols <- as.character(gene_map$symbol)

    valid_annotation <- !is.na(gene_symbols) &
      gene_symbols != ""

    id_lookup <- split(
      gene_map$gene_id[valid_annotation],
      gene_symbols[valid_annotation]
    )

    msig_ids <- as.character(msig$gene_symbol)

    pathway_id_type <- "symbol"
  }

  # Build pathway list
  valid <- !is.na(msig_ids) &
    msig_ids != "" &
    !is.na(msig$gs_name) &
    msig$gs_name != ""

  pathways <- split(
    msig_ids[valid],
    msig$gs_name[valid]
  )

  # Convert symbols to original gene IDs when necessary
  if (pathway_id_type == "symbol") {

    pathways <- lapply(pathways, function(pathway) {

      mapped_ids <- unlist(
        id_lookup[
          intersect(pathway, names(id_lookup))
        ],
        use.names = FALSE
      )

      unique(mapped_ids)
    })
  }

  pathway_metadata <- data.frame(
    pathway = names(pathways),
    source = "MSigDB"
  )
}

# ===============================================
# 2.3. Custom
# ===============================================

if (source == "custom") {

  if (is.null(pathways)) {
    stop(
      "Provide 'pathways' when source = 'custom'."
    )
  }

  if (!is.list(pathways) || is.null(names(pathways))) {
    stop(
      "'pathways' must be a named list of gene sets."
    )
  }

  if (pathway_id_type != "gene_id") {

    gene_map <- .get_gene_annotation(
      proj,
      required = FALSE
    )

    if (is.null(gene_map)) {
      stop(
        "Gene annotation is required to convert custom pathways. ",
        "Run rna_annotate() first."
      )
    }

    gene_map <- .align_gene_annotation(
      gene_map,
      expr
    )

    annotation_column <- switch(
      pathway_id_type,
      symbol = "symbol",
      entrez = "entrez"
    )

    if (!annotation_column %in% colnames(gene_map)) {
      stop(
        "Gene annotation does not contain column '",
        annotation_column, "'."
      )
    }

    external_ids <- as.character(
      gene_map[[annotation_column]]
    )

    valid_annotation <- !is.na(external_ids) &
      external_ids != ""

    id_lookup <- split(
      gene_map$gene_id[valid_annotation],
      external_ids[valid_annotation]
    )

    pathways <- lapply(pathways, function(pathway) {

      pathway <- as.character(pathway)

      mapped_ids <- unlist(
        id_lookup[
          intersect(pathway, names(id_lookup))
        ],
        use.names = FALSE
      )

      unique(mapped_ids)
    })
  }

  pathway_metadata <- data.frame(
    pathway = names(pathways),
    source = "Custom"
  )
}

# =============================================================================
# 3. Harmonize and filter pathways
# =============================================================================

# Match pathways to expression matrix
expr_genes <- rownames(expr)

if (is.null(expr_genes)) {
  stop("Expression matrix must have rownames.")
}

# Normalize Ensembl versions for matching
clean_expr_genes <- sub("\\..*$", "", expr_genes)

expr_id_lookup <- split(
  expr_genes,
  clean_expr_genes
)

pathways <- lapply(pathways, function(x) {

  x <- as.character(x)

  # Normalize Ensembl versions
  clean_ids <- sub("\\..*$", "", x)

  # Recover original expression IDs
  mapped_ids <- unlist(
    expr_id_lookup[
      intersect(clean_ids, names(expr_id_lookup))
    ],
    use.names = FALSE
  )

  unique(mapped_ids)
})

# Remove empty pathways
pathways <- pathways[lengths(pathways) > 0]

# Filter by effective pathway size
pathways <- pathways[
  lengths(pathways) >= min_size &
    lengths(pathways) <= max_size
]

if (length(pathways) == 0) {
  stop(
    "No pathways remaining after matching gene identifiers ",
    "and filtering by pathway size."
  )
}

# Keep metadata aligned with retained pathways
if (!is.null(pathway_metadata) &&
    "pathway" %in% colnames(pathway_metadata)) {

  pathway_metadata <- pathway_metadata[
    match(names(pathways), pathway_metadata$pathway),
    ,
    drop = FALSE
  ]
}

# =============================================================================
# 4. Run GSVA
# =============================================================================

if (method == "gsva") {

  param <- GSVA::gsvaParam(
    exprData = expr,
    geneSets = pathways,
    kcdf = kcdf
  )

} else if (method == "ssgsea") {

  param <- GSVA::ssgseaParam(
    exprData = expr,
    geneSets = pathways
  )

} else if (method == "zscore") {

  param <- GSVA::zscoreParam(
    exprData = expr,
    geneSets = pathways
  )

} else if (method == "plage") {

  param <- GSVA::plageParam(
    exprData = expr,
    geneSets = pathways
  )
}

message(
  "[rna_gsva] ",
  length(pathways),
  " pathways retained after matching and size filtering."
)

score_matrix <- GSVA::gsva(param)

# =============================================================================
# 5. Return object
# =============================================================================

# Parameters
params <- list(
  timestamp = Sys.time(),
  source = source,
  method = method,
  organism = organism,
  geneset_collection = geneset_collection,
  geneset_subcollection = geneset_subcollection,
  pathway_scope = pathway_scope,
  pathway_id_type = pathway_id_type,
  min_size = min_size,
  max_size = max_size
)

# Final object
obj <- list(
  params = params,
  pathway_scores = score_matrix,
  pathways = pathways,
  pathway_metadata = pathway_metadata,
  n_pathways = nrow(score_matrix),
  n_samples = ncol(score_matrix),
  input_summary = list(
    n_genes = nrow(expr),
    n_pathways = length(pathways),
    pathway_id_type = pathway_id_type
  )
)

class(obj) <- "gsva_result"

# =============================================================================
# 6. Attach to project
# =============================================================================

if (save) {

  proj <- .attach_to_project(
    proj,
    obj,
    slot = "analyses",
    subtype = "gsva",
    log = list(
      source = source,
      method = method,
      n_pathways = nrow(score_matrix)
    )
  )
}

return(invisible(proj))

}

# ===============================================================================
# 7. Console summary
# =============================================================================
#' @method print gsva_result
#' @export

print.gsva_result <- function(x, ...) {

  cat("\nGSVA Analysis\n")
  cat("----------------------\n")
  cat("Method: ", x$params$method, "\n", sep = "")
  cat("Pathways: ", x$n_pathways, "\n", sep = "")
  cat("Samples: ", x$n_samples, "\n", sep = "")
  cat("\n")

}
