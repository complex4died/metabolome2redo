read_analysis_config <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required. Install it with install.packages('yaml').", call. = FALSE)
  }
  if (!file.exists(path)) stop("Config file not found: ", path, call. = FALSE)

  cfg <- yaml::read_yaml(path)
  required <- c("inputs", "columns", "samples", "groups", "preprocess", "analysis", "output_dir")
  missing <- setdiff(required, names(cfg))
  if (length(missing)) stop("Missing config sections: ", paste(missing, collapse = ", "), call. = FALSE)
  cfg
}

resolve_project_path <- function(path, project_root) {
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) return(path)
  file.path(project_root, path)
}

check_input_files <- function(cfg, project_root) {
  paths <- unlist(cfg$inputs[c("clinical_rdata", "pos_intensity", "neg_intensity",
                               "pos_sample_info", "neg_sample_info")], use.names = TRUE)
  paths <- vapply(paths, resolve_project_path, character(1), project_root = project_root)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    detail <- paste(sprintf("  %s: %s", names(missing), missing), collapse = "\n")
    stop("Input files are missing. Update config/analysis.yml or pass a local config file:\n", detail,
         call. = FALSE)
  }
  paths
}

validate_config_packages <- function(cfg) {
  packages <- c("data.table", "dplyr", "ggplot2", "ggrepel", "FactoMineR", "limma")
  if (isTRUE(cfg$analysis$oplsda$enabled)) packages <- c(packages, "ropls")
  if (length(cfg$analysis$plsda_components %||% integer())) packages <- c(packages, "mixOmics")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

