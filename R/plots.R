plot_volcano <- function(limma_result, cfg, output_dir) {
  data <- limma_result$table
  labels <- data |>
    dplyr::filter(Change != "NotSig") |>
    dplyr::group_by(Change) |>
    dplyr::arrange(dplyr::desc(abs(logFC))) |>
    dplyr::slice_head(n = 5) |>
    dplyr::ungroup()
  name_col <- intersect(c("Name", "Compound_ID"), names(data))[1]
  plot <- ggplot2::ggplot(data, ggplot2::aes(logFC, -log10(P.Value), fill = Change)) +
    ggplot2::geom_point(size = 2.5, shape = 21, color = "white") +
    ggplot2::scale_fill_manual(values = c(Down = "#00468BFF", NotSig = "gray65", Up = "#ED0000FF")) +
    ggplot2::geom_hline(yintercept = -log10(cfg$analysis$alpha), linetype = 2, color = "gray40") +
    ggplot2::theme_classic() + ggplot2::labs(x = "logFC", y = "-log10(P.Value)", title = "Limma differential analysis")
  if (!is.na(name_col) && nrow(labels)) {
    plot <- plot + ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = .data[[name_col]]), max.overlaps = Inf)
  }
  ggplot2::ggsave(file.path(output_dir, "plots", "limma_volcano.tiff"), plot,
    device = "tiff", dpi = cfg$plots$dpi %||% 600,
    width = cfg$plots$width %||% 6, height = cfg$plots$height %||% 6)
  plot
}

