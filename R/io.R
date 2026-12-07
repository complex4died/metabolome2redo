read_delimited <- function(path, encoding = "UTF-8") {
  data.table::fread(path, encoding = encoding, data.table = FALSE, check.names = FALSE)
}

convert_chinese_columns <- function(df, source_encoding = "") {
  if (!nzchar(source_encoding)) return(df)
  targets <- intersect(c("ChineseName", "ClassI (Chinese)", "ClassII (Chinese)", "ClassIII (Chinese)"), names(df))
  for (column in targets) {
    df[[column]] <- iconv(df[[column]], from = source_encoding, to = "UTF-8", sub = "")
  }
  df
}

read_clinical_data <- function(path, object_name) {
  env <- new.env(parent = emptyenv())
  loaded <- load(path, envir = env)
  if (!object_name %in% loaded) {
    stop("Object '", object_name, "' was not found in ", path,
         ". Objects found: ", paste(loaded, collapse = ", "), call. = FALSE)
  }
  get(object_name, envir = env, inherits = FALSE)
}

read_assay <- function(intensity_path, sample_info_path, polarity, cfg) {
  intensity <- read_delimited(intensity_path, cfg$encoding$fread %||% "UTF-8")
  sample_info <- read_delimited(sample_info_path, cfg$encoding$fread %||% "UTF-8")
  intensity <- convert_chinese_columns(intensity, cfg$encoding$chinese_source %||% "")

  id_col <- cfg$columns$compound_id
  level_col <- cfg$columns$level
  sample_col <- cfg$columns$sample_name
  required_intensity <- c(id_col, level_col)
  required_samples <- sample_col
  missing_intensity <- setdiff(required_intensity, names(intensity))
  missing_samples <- setdiff(required_samples, names(sample_info))
  if (length(missing_intensity)) stop(polarity, " intensity table lacks columns: ", paste(missing_intensity, collapse = ", "))
  if (length(missing_samples)) stop(polarity, " sample table lacks column: ", sample_col)

  sample_names <- as.character(sample_info[[sample_col]])
  matched <- intersect(sample_names, names(intensity))
  if (!length(matched)) stop("No sample columns from ", polarity, " sample info match the intensity table.")
  if (length(matched) != length(unique(sample_names))) {
    warning(polarity, ": ", length(unique(sample_names)) - length(matched),
            " sample names were not found in the intensity table.", call. = FALSE)
  }
  sample_info <- sample_info[match(matched, sample_names), , drop = FALSE]
  feature_meta <- intensity[, setdiff(names(intensity), matched), drop = FALSE]
  feature_meta[[id_col]] <- as.character(feature_meta[[id_col]])
  keep <- as.character(feature_meta[[level_col]]) %in% as.character(cfg$preprocess$level_values)
  feature_meta <- feature_meta[keep, , drop = FALSE]
  values <- intensity[keep, matched, drop = FALSE]
  values[] <- lapply(values, function(x) as.numeric(as.character(x)))
  matrix <- as.matrix(values)
  rownames(matrix) <- feature_meta[[id_col]]
  if (anyDuplicated(rownames(matrix))) stop(polarity, " has duplicate compound IDs.")
  list(matrix = matrix, meta = feature_meta, sample_info = sample_info, polarity = polarity)
}

write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

