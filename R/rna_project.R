# =============================================================================
# RNA PROJECT
# =============================================================================

#' Initialize an RNA-seq Analysis Project
#'
#' @description
#'   Creates an empty \code{rna_project} object that serves as the central
#'   container for organizing RNA-seq data, analysis results, and project
#'   metadata within the \pkg{autornaR} workflow.
#'
#'   The object provides a standardized structure for storing imported data,
#'   processed data, analysis records, and execution logs throughout the
#'   analysis workflow.
#'
#' @param project_name
#'   Optional character string specifying the project name. If \code{NULL},
#'   the default name \code{"rna_project"} is used.
#'
#' @return
#'   Invisibly returns an object of class \code{"rna_project"}, containing
#'   the following components:
#'
#'   \describe{
#'     \item{project_info}{
#'       Project metadata, including a unique identifier (\code{id}),
#'       project name (\code{name}), creation timestamp (\code{created}),
#'       preprocessing information (\code{preprocessing}), and a list
#'       of downstream analyses (\code{analyses}).
#'     }
#'     \item{input}{
#'       Container for imported input data, initially containing
#'       \code{imp_data = NULL}.
#'     }
#'     \item{data}{
#'       Container for processed data generated throughout the
#'       analysis workflow. Initially set to \code{NULL}.
#'     }
#'     \item{logs}{
#'       Container for execution logs and analysis records.
#'       Initially an empty list.
#'     }
#'     \item{version}{
#'       Version of \pkg{autornaR} used to initialize the project.
#'     }
#'   }
#'
#' @details
#'   Each project receives a unique identifier generated using a UUID
#'   and a creation timestamp.
#'
#'   The \code{rna_project} object acts as a centralized data structure
#'   throughout the \pkg{autornaR} workflow. Subsequent package functions
#'   can use this structure to store imported data, processed datasets,
#'   analysis results, and execution information.
#'
#'   The project is initialized with empty components and does not
#'   automatically import data, perform preprocessing, or execute analyses.
#'
#' @examples
#' # Initialize a new RNA-seq project
#' my_project <- rna_project(project_name = "my_project")
#'
#' # Initialize a project using the default name
#' another_project <- rna_project()
#'
#' # Inspect project metadata
#' my_project$project_info
#'
#' # Check project structure
#' str(my_project)
#'
#' @seealso
#'   \code{\link{rna_import}},
#'   \code{\link{rna_normalize}},
#'   \code{\link{rna_qc}},
#'   \code{\link{rna_compare}}
#'
#' @export

rna_project <- function(project_name = NULL) {

  # Generate project ID
  project_id <- uuid::UUIDgenerate()

  # Object creation
  obj <- list(

    project_info = list(
      id = project_id,
      name = if (is.null(project_name)) {
        "rna_project"
      } else {
        project_name
      },
      created = Sys.time(),
      preprocessing = NULL,
      analyses = list()
    ),

    input = list(
      imp_data = NULL
    ),

    data = NULL,

    logs = list(),

    # Package version
    version = as.character(
      utils::packageVersion("autornaR")
    )
  )

  # Object class
  class(obj) <- "rna_project"

  # Message
  message(
    "New RNA project initialized. ID: ",
    project_id
  )

  return(invisible(obj))

}
