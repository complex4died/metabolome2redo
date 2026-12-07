sample_group_table <- function(sample_names, metadata, assay_name, cfg) {
  key <- if (assay_name == "pos") "pos_name" else "neg_name"
  ix <- match(sample_names, metadata[[key]])
  group <- as.character(metadata$Groups_new[ix])
  is_qc <- grepl(cfg$samples$qc_pattern %||% "^QC", sub(paste0("^", cfg$samples[[paste0(assay_name, "_prefix")]]), "", sample_names))
  group[is.na(group) & is_qc] <- "QC"
  if (anyNA(group)) stop("Unmapped non-QC samples in ", assay_name, ": ", paste(sample_names[is.na(group)], collapse = ", "))
  data.frame(Sample = sample_names, Group = group, stringsAsFactors = FALSE)
}

run_pca <- function(mat, metadata, assay_name, cfg, output_dir) {
  groups <- sample_group_table(colnames(mat), metadata, assay_name, cfg)
  pca <- FactoMineR::PCA(as.data.frame(t(mat)), scale.unit = FALSE, graph = FALSE)
  variance <- round(pca$eig[, 2], 1)
  scores <- as.data.frame(pca$ind$coord)
  scores$Sample <- rownames(scores)
  scores <- dplyr::left_join(scores, groups, by = "Sample")
  plot <- ggplot2::ggplot(scores, ggplot2::aes(x = Dim.1, y = Dim.2, fill = Group)) +
    ggplot2::geom_point(size = 3, shape = 21, color = "white", alpha = 0.9) +
    ggplot2::scale_fill_manual(values = cfg$plots$colors, drop = FALSE) +
    ggplot2::labs(x = paste0("PC1 (", variance[1], "%)"),
                  y = paste0("PC2 (", variance[2], "%)"),
                  title = paste0("PCA ", toupper(assay_name)), fill = "Group") +
    ggplot2::theme_classic()
  ellipse_data <- scores[!scores$Group %in% "QC", , drop = FALSE]
  if (nrow(ellipse_data) && any(table(ellipse_data$Group) >= 3)) {
    plot <- plot + ggplot2::stat_ellipse(
      data = ellipse_data[ellipse_data$Group %in% (cfg$groups$pca %||% unique(ellipse_data$Group)), , drop = FALSE],
      ggplot2::aes(color = Group), level = cfg$plots$ellipse_level %||% 0.95,
      linetype = 2, show.legend = FALSE
    )
  }
  path <- file.path(output_dir, "plots", paste0("pca_", assay_name, ".tiff"))
  ggplot2::ggsave(path, plot, device = "tiff", dpi = cfg$plots$dpi %||% 600,
                  width = cfg$plots$width %||% 6, height = cfg$plots$height %||% 6)
  list(model = pca, scores = scores, plot = plot)
}

run_plsda <- function(mat, metadata, assay_name, cfg, output_dir) {
  group_names <- cfg$groups$supervised
  group_col <- if (assay_name == "pos") "pos_name" else "neg_name"
  samples <- metadata[!is.na(metadata[[group_col]]) & metadata$Groups_new %in% group_names, , drop = FALSE]
  samples <- samples[match(colnames(mat)[colnames(mat) %in% samples[[group_col]]], samples[[group_col]]), , drop = FALSE]
  if (length(unique(samples$Groups_new)) < 2L) stop("PLS-DA requires at least two groups for ", assay_name)
  x <- t(mat[, samples[[group_col]], drop = FALSE])
  y <- factor(samples$Groups_new, levels = group_names)
  model <- mixOmics::plsda(x, y, ncomp = cfg$analysis$plsda_components)
  scores <- as.data.frame(model$variates$X[, 1:2, drop = FALSE])
  scores$Group <- y
  variance <- model$prop_expl_var$X
  plot <- ggplot2::ggplot(scores, ggplot2::aes(comp1, comp2, fill = Group, color = Group)) +
    ggplot2::geom_point(shape = 21, size = 3, alpha = 0.9) +
    ggplot2::scale_fill_manual(values = cfg$plots$colors) + ggplot2::scale_color_manual(values = cfg$plots$colors) +
    ggplot2::labs(title = paste(toupper(assay_name), "PLS-DA"),
      x = paste0("comp1 (", round(variance[1] * 100, 1), "%)"),
      y = paste0("comp2 (", round(variance[2] * 100, 1), "%)")) + ggplot2::theme_classic()
  ggplot2::ggsave(file.path(output_dir, "plots", paste0("plsda_", assay_name, ".tiff")), plot,
    device = "tiff", dpi = cfg$plots$dpi %||% 600, width = cfg$plots$width %||% 6, height = cfg$plots$height %||% 6)
  list(model = model, scores = scores, plot = plot)
}

run_limma <- function(log_mat, feature_meta, metadata, assay_name, cfg, output_dir) {
  contrast <- cfg$groups$contrast
  group_col <- if (assay_name == "pos") "pos_name" else "neg_name"
  selected <- metadata[!is.na(metadata[[group_col]]) & metadata$Groups_new %in% c(contrast$reference, contrast$case), , drop = FALSE]
  sample_names <- selected[[group_col]]
  selected <- selected[match(sample_names, selected[[group_col]]), , drop = FALSE]
  if (length(unique(selected$Groups_new)) != 2L) stop("Limma needs both contrast groups for ", assay_name)
  selected$Groups_new <- factor(selected$Groups_new, levels = c(contrast$reference, contrast$case))
  expr <- log_mat[, sample_names, drop = FALSE]
  design <- stats::model.matrix(~ Groups_new, data = selected)
  fit <- limma::eBayes(limma::lmFit(expr, design))
  result <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")
  result$Compound_ID <- rownames(result)
  result <- dplyr::mutate(result,
    Change = dplyr::case_when(
      adj.P.Val > cfg$analysis$alpha | abs(logFC) < cfg$analysis$limma_logfc_threshold ~ "NotSig",
      logFC >= cfg$analysis$limma_logfc_threshold ~ "Up",
      TRUE ~ "Down"
    ))
  result <- result |>
    dplyr::left_join(feature_meta, by = "Compound_ID")
  write_csv(result, file.path(output_dir, "tables", paste0("limma_", assay_name, ".csv")))
  list(model = fit, table = result, design = design, samples = selected)
}

run_wilcoxon <- function(x, groups, cfg) {
  contrast <- cfg$groups$contrast
  keep <- groups %in% c(contrast$reference, contrast$case)
  x <- x[, keep, drop = FALSE]
  groups <- factor(groups[keep], levels = c(contrast$reference, contrast$case))
  rows <- lapply(seq_len(nrow(x)), function(i) {
    a <- x[i, groups == contrast$reference]
    b <- x[i, groups == contrast$case]
    test <- tryCatch(stats::wilcox.test(b, a, exact = FALSE), error = function(e) NULL)
    data.frame(Compound_ID = rownames(x)[i],
      p_value = if (is.null(test)) NA_real_ else test$p.value,
      reference_median = stats::median(a, na.rm = TRUE),
      case_median = stats::median(b, na.rm = TRUE),
      logFC_median = stats::median(b, na.rm = TRUE) - stats::median(a, na.rm = TRUE),
      stringsAsFactors = FALSE)
  })
  result <- dplyr::bind_rows(rows)
  result$p_adj <- stats::p.adjust(result$p_value, method = cfg$analysis$p_adjust_method %||% "BH")
  result
}

run_combined_oplsda <- function(pos_log, neg_log, pos_meta, neg_meta, metadata, cfg, output_dir) {
  group_names <- unlist(cfg$groups$contrast)
  selected <- metadata[metadata$Groups_new %in% group_names & !is.na(metadata$pos_name) & !is.na(metadata$neg_name), , drop = FALSE]
  selected <- selected[!duplicated(selected$Gut_Plasma_ID), , drop = FALSE]
  selected <- selected[match(intersect(colnames(pos_log), selected$pos_name), selected$pos_name), , drop = FALSE]
  if (length(unique(selected$Groups_new)) != 2L) stop("Combined OPLS-DA requires both contrast groups.")
  pos <- pos_log[, selected$pos_name, drop = FALSE]
  neg <- neg_log[, selected$neg_name, drop = FALSE]
  pos_ids <- rownames(pos)
  neg_ids <- rownames(neg)
  rownames(pos) <- paste0("POS__", pos_ids)
  rownames(neg) <- paste0("NEG__", neg_ids)
  clinical_id <- cfg$columns$clinical_id
  colnames(pos) <- colnames(neg) <- as.character(selected[[clinical_id]])
  x <- t(rbind(pos, neg))
  stats <- run_wilcoxon(x, selected$Groups_new, cfg)
  pos_meta$Compound_ID <- paste0("POS__", pos_meta$Compound_ID)
  neg_meta$Compound_ID <- paste0("NEG__", neg_meta$Compound_ID)
  stats <- dplyr::left_join(stats, dplyr::bind_rows(pos_meta, neg_meta), by = "Compound_ID")
  write_csv(stats, file.path(output_dir, "tables", "wilcoxon_combined.csv"))
  significant <- stats$Compound_ID[!is.na(stats$p_adj) & stats$p_adj <= cfg$analysis$alpha]
  if (!length(significant)) {
    warning("No combined features passed the configured adjusted-p threshold; OPLS-DA skipped.", call. = FALSE)
    return(list(wilcoxon = stats, model = NULL, vip = NULL))
  }
  if (isTRUE(cfg$analysis$oplsda$enabled)) {
    y <- factor(selected$Groups_new, levels = c(cfg$groups$contrast$reference, cfg$groups$contrast$case))
    model <- ropls::opls(t(x[significant, , drop = FALSE]), y,
      predI = cfg$analysis$oplsda$predI, orthoI = cfg$analysis$oplsda$orthoI,
      permI = cfg$analysis$oplsda$permutations, scaleC = "pareto")
    vip <- data.frame(Compound_ID = names(model@vipVn), VIP = unname(model@vipVn))
    vip <- dplyr::left_join(vip, stats, by = "Compound_ID") |>
      dplyr::arrange(dplyr::desc(VIP))
    write_csv(vip, file.path(output_dir, "tables", "oplsda_vip.csv"))
  } else {
    model <- NULL
    vip <- NULL
  }
  list(wilcoxon = stats, model = model, vip = vip)
}

