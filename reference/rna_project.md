# Initialize an RNA-seq Analysis Project

Creates an empty `rna_project` object that serves as the central
container for organizing RNA-seq data, analysis results, and project
metadata within the autornaR workflow.

The object provides a standardized structure for storing imported data,
processed data, analysis records, and execution logs throughout the
analysis workflow.

## Usage

``` r
rna_project(project_name = NULL)
```

## Arguments

- project_name:

  Optional character string specifying the project name. If `NULL`, the
  default name `"rna_project"` is used.

## Value

Invisibly returns an object of class `"rna_project"`, containing the
following components:

- project_info:

  Project metadata, including a unique identifier (`id`), project name
  (`name`), creation timestamp (`created`), preprocessing information
  (`preprocessing`), and a list of downstream analyses (`analyses`).

- input:

  Container for imported input data, initially containing
  `imp_data = NULL`.

- data:

  Container for processed data generated throughout the analysis
  workflow. Initially set to `NULL`.

- logs:

  Container for execution logs and analysis records. Initially an empty
  list.

- version:

  Version of autornaR used to initialize the project.

## Details

Each project receives a unique identifier generated using a UUID and a
creation timestamp.

The `rna_project` object acts as a centralized data structure throughout
the autornaR workflow. Subsequent package functions can use this
structure to store imported data, processed datasets, analysis results,
and execution information.

The project is initialized with empty components and does not
automatically import data, perform preprocessing, or execute analyses.

## See also

[`rna_import`](https://luiz-garcia-r.github.io/autornaR/reference/rna_import.md),
[`rna_normalize`](https://luiz-garcia-r.github.io/autornaR/reference/rna_normalize.md),
[`rna_qc`](https://luiz-garcia-r.github.io/autornaR/reference/rna_qc.md),
[`rna_compare`](https://luiz-garcia-r.github.io/autornaR/reference/rna_compare.md)

## Examples

``` r
# Initialize a new RNA-seq project
my_project <- rna_project(project_name = "my_project")
#> New RNA project initialized. ID: a5e360e2-3cdf-4fb9-ac15-af30ea435fd9

# Initialize a project using the default name
another_project <- rna_project()
#> New RNA project initialized. ID: 45f9e0a8-c5a2-42eb-95ba-53cb96c6c508

# Inspect project metadata
my_project$project_info
#> $id
#> [1] "a5e360e2-3cdf-4fb9-ac15-af30ea435fd9"
#> 
#> $name
#> [1] "my_project"
#> 
#> $created
#> [1] "2026-12-07 20:54:59 UTC"
#> 
#> $preprocessing
#> NULL
#> 
#> $analyses
#> list()
#> 

# Check project structure
str(my_project)
#> List of 5
#>  $ project_info:List of 5
#>   ..$ id           : chr "a5e360e2-3cdf-4fb9-ac15-af30ea435fd9"
#>   ..$ name         : chr "my_project"
#>   ..$ created      : POSIXct[1:1], format: "2026-12-07 20:54:59"
#>   ..$ preprocessing: NULL
#>   ..$ analyses     : list()
#>  $ input       :List of 1
#>   ..$ imp_data: NULL
#>  $ data        : NULL
#>  $ logs        : list()
#>  $ version     : chr "0.6.2"
#>  - attr(*, "class")= chr "rna_project"
```
