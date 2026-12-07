# Metabolomics processing workflow
# Run from this folder in RStudio a section at a time, or run the full script:
#   Rscript main.R --config config/analysis.yml
# Sections use RStudio's # ---- fold markers, like notebook cells.

options(stringsAsFactors = FALSE)

# ---- 0. Project setup and configuration ---------------------------------
get_main_file <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE))
  frames <- sys.frames()
  ofiles <- vapply(frames, function(x) x$ofile %||% "", character(1))
  ofiles <- ofiles[nzchar(ofiles)]
  if (length(ofiles)) return(normalizePath(tail(ofiles, 1), mustWork = FALSE))
  normalizePath("main.R", mustWork = FALSE)
}

main_file <- get_main_file()
project_root <- dirname(main_file)
if (!dir.exists(file.path(project_root, "R"))) project_root <- getwd()
setwd(project_root)
source(file.path(project_root, "R", "config.R"))
source(file.path(project_root, "R", "io.R"))
source(file.path(project_root, "R", "preprocess.R"))
source(file.path(project_root, "R", "analysis.R"))
source(file.path(project_root, "R", "plots.R"))

args <- commandArgs(trailingOnly = TRUE)
config_arg <- grep("^--config=", args, value = TRUE)
config_path <- if (length(config_arg)) sub("^--config=", "", config_arg[1]) else "config/analysis.yml"
config_path <- resolve_project_path(config_path, project_root)
cfg <- read_analysis_config(config_path)
input_paths <- check_input_files(cfg, project_root)
validate_config_packages(cfg)
output_dir <- resolve_project_path(cfg$output_dir, project_root)
dir.create(file.path(output_dir, "intermediate"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
if (!is.null(cfg$analysis$seed)) set.seed(cfg$analysis$seed)

# ---- 1. Read source tables ----------------------------------------------
clinical <- read_clinical_data(input_paths[["clinical_rdata"]], cfg$inputs$clinical_object)
pos_raw <- read_assay(input_paths[["pos_intensity"]], input_paths[["pos_sample_info"]], "POS", cfg)
neg_raw <- read_assay(input_paths[["neg_intensity"]], input_paths[["neg_sample_info"]], "NEG", cfg)
pos_raw$prefix <- cfg$samples$pos_prefix
neg_raw$prefix <- cfg$samples$neg_prefix
pos_info <- pos_raw$sample_info
neg_info <- neg_raw$sample_info

# ---- 2. Filter QC features, impute and transform ------------------------
pos <- prepare_assay(pos_raw, cfg)
neg <- prepare_assay(neg_raw, cfg)
write_csv(pos$rsd, file.path(output_dir, "tables", "qc_rsd_pos.csv"))
write_csv(neg$rsd, file.path(output_dir, "tables", "qc_rsd_neg.csv"))

# ---- 3. Match clinical groups to POS/NEG sample names -------------------
sample_metadata <- join_sample_metadata(clinical, pos_info, neg_info, cfg)
write_csv(sample_metadata, file.path(output_dir, "tables", "sample_metadata_matched.csv"))

saveRDS(list(sample_metadata = sample_metadata, pos = pos, neg = neg),
        file.path(output_dir, "intermediate", "preprocessed.rds"))

# ---- 4. PCA: POS and NEG -----------------------------------------------
pca_pos <- run_pca(pos$scaled, sample_metadata, "pos", cfg, output_dir)
pca_neg <- run_pca(neg$scaled, sample_metadata, "neg", cfg, output_dir)

# ---- 5. PLS-DA: POS and NEG --------------------------------------------
plsda_pos <- run_plsda(pos$scaled, sample_metadata, "pos", cfg, output_dir)
plsda_neg <- run_plsda(neg$scaled, sample_metadata, "neg", cfg, output_dir)

# ---- 6. Limma differential analysis: POS and NEG ------------------------
limma_pos <- run_limma(pos$log, pos$meta, sample_metadata, "pos", cfg, output_dir)
limma_neg <- run_limma(neg$log, neg$meta, sample_metadata, "neg", cfg, output_dir)
volcano_pos <- plot_volcano(limma_pos, cfg, output_dir)
volcano_neg <- plot_volcano(limma_neg, cfg, output_dir)

# ---- 7. Combined POS + NEG Wilcoxon and optional OPLS-DA ----------------
combined <- run_combined_oplsda(pos$log, neg$log, pos$meta, neg$meta,
                                sample_metadata, cfg, output_dir)

# ---- 8. Intersect VIP and Limma candidates ------------------------------
if (!is.null(combined$vip)) {
  limma_hits <- unique(c(
    paste0("POS__", limma_pos$table$Compound_ID[limma_pos$table$Change != "NotSig"]),
    paste0("NEG__", limma_neg$table$Compound_ID[limma_neg$table$Change != "NotSig"])
  ))
  overlap <- dplyr::filter(combined$vip, VIP > cfg$analysis$oplsda$vip_threshold,
                           Compound_ID %in% limma_hits)
  write_csv(overlap, file.path(output_dir, "tables", "vip_limma_overlap.csv"))
}

# ---- 9. Save run summary -------------------------------------------------
saveRDS(list(config = cfg, sample_metadata = sample_metadata,
             pos = pos, neg = neg, pca_pos = pca_pos$scores, pca_neg = pca_neg$scores,
             limma_pos = limma_pos$table, limma_neg = limma_neg$table,
             combined_wilcoxon = combined$wilcoxon, combined_vip = combined$vip),
        file.path(output_dir, "intermediate", "analysis_summary.rds"))
message("Workflow complete. Results: ", output_dir)

