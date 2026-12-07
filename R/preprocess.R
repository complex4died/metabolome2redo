half_min_impute_row <- function(mat) {
  mat <- as.matrix(mat)
  for (i in seq_len(nrow(mat))) {
    values <- mat[i, ]
    observed <- values[is.finite(values) & values > 0]
    if (!length(observed)) next
    values[is.na(values) | values <= 0] <- min(observed) / 2
    mat[i, ] <- values
  }
  mat
}

compute_rsd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  average <- mean(x)
  if (!is.finite(average) || average == 0) return(NA_real_)
  100 * stats::sd(x) / abs(average)
}

pareto_scale_rows <- function(mat) {
  t(apply(mat, 1, function(x) {
    spread <- stats::sd(x, na.rm = TRUE)
    if (!is.finite(spread) || spread == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / sqrt(spread)
  }))
}

prepare_assay <- function(assay, cfg) {
  mat <- assay$matrix
  if (isTRUE(cfg$preprocess$zero_is_missing)) mat[mat == 0] <- NA_real_

  qc_pattern <- cfg$samples$qc_pattern %||% "^QC"
  sample_ids <- sub(paste0("^", assay$prefix), "", colnames(mat))
  qc_cols <- grepl(qc_pattern, sample_ids)
  if (!any(qc_cols)) stop("No QC samples detected for ", assay$polarity, ". Check samples.qc_pattern and sample names.")
  rsd <- apply(mat[, qc_cols, drop = FALSE], 1, compute_rsd)
  rsd_table <- data.frame(Compound_ID = rownames(mat), RSD = unname(rsd), stringsAsFactors = FALSE)
  threshold <- cfg$preprocess$qc_rsd_max
  keep <- is.finite(rsd) & rsd <= threshold
  mat <- mat[keep, , drop = FALSE]
  meta <- assay$meta[match(rownames(mat), assay$meta[[cfg$columns$compound_id]]), , drop = FALSE]
  rsd_table <- rsd_table[order(rsd_table$RSD), , drop = FALSE]

  if (identical(cfg$preprocess$imputation, "half_min")) mat <- half_min_impute_row(mat)
  else stop("Unsupported imputation method: ", cfg$preprocess$imputation)
  all_missing <- rowSums(is.finite(mat)) == 0
  if (any(all_missing)) {
    warning(sum(all_missing), " all-missing features removed from ", assay$polarity, ".", call. = FALSE)
    mat <- mat[!all_missing, , drop = FALSE]
    meta <- meta[!all_missing, , drop = FALSE]
  }

  log_base <- cfg$preprocess$log_base %||% 2
  pseudocount <- cfg$preprocess$log_pseudocount %||% 1
  log_mat <- log(mat + pseudocount, base = log_base)
  scaled <- if (isTRUE(cfg$preprocess$pareto_scale)) pareto_scale_rows(log_mat) else log_mat
  rownames(scaled) <- rownames(log_mat)
  colnames(scaled) <- colnames(log_mat)
  list(matrix = mat, log = log_mat, scaled = scaled, meta = meta, rsd = rsd_table)
}

map_groups <- function(x, mapping) {
  values <- as.character(x)
  for (key in names(mapping)) values[!is.na(values) & values == key] <- as.character(mapping[[key]])
  values
}

join_sample_metadata <- function(clinical, pos_info, neg_info, cfg) {
  dplyr::mutate(pos_info, sample_id = sub(paste0("^", cfg$samples$pos_prefix), "", .data[[cfg$columns$sample_name]])) |>
    dplyr::select(pos_name = dplyr::all_of(cfg$columns$sample_name), sample_id) -> pos_map
  dplyr::mutate(neg_info, sample_id = sub(paste0("^", cfg$samples$neg_prefix), "", .data[[cfg$columns$sample_name]])) |>
    dplyr::select(neg_name = dplyr::all_of(cfg$columns$sample_name), sample_id) -> neg_map

  id_col <- cfg$columns$clinical_id
  group_col <- cfg$columns$clinical_group
  needed <- c(id_col, group_col)
  if (length(setdiff(needed, names(clinical)))) stop("Clinical data lacks required columns: ", paste(setdiff(needed, names(clinical)), collapse = ", "))
  clinical |>
    dplyr::mutate(sample_id = as.character(.data[[id_col]]),
                  Groups_new = map_groups(.data[[group_col]], cfg$groups$mapping)) |>
    dplyr::left_join(pos_map, by = "sample_id") |>
    dplyr::left_join(neg_map, by = "sample_id")
}

