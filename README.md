# Plasma metabolomics workflow

This project keeps the workflow readable from top to bottom in `main.R`. Its `# ----` sections can be run one at a time in RStudio, similar to notebook cells. Functions used by those sections live in `R/` so repeated POS/NEG operations share one implementation.

## First run

1. Put the clinical `.rdata`, POS/NEG intensity tables, and POS/NEG sample information tables in `data/input/`, or edit their paths in `config/analysis.yml`.
2. Confirm `inputs.clinical_object` names the clinical data frame inside the `.rdata` file.
3. Install CRAN packages `yaml`, `data.table`, `dplyr`, `ggplot2`, and `ggrepel`. Install Bioconductor packages `limma`, `mixOmics`, `FactoMineR`, and `ropls` with `BiocManager` if they are not already available.
4. Open this directory as an RStudio project and run `main.R` from the top. Or run `Rscript main.R --config=config/analysis.yml` from a terminal.

The default config describes the analysis choices visible in the supplied script. Update local input paths before running. Outputs go under `results/`: intermediate RDS objects, CSV tables, and TIFF plots.

## Main sections

1. Read source tables
2. QC feature filtering, imputation, and transformation
3. Match clinical groups to POS/NEG samples
4. POS and NEG PCA
5. POS and NEG PLS-DA
6. POS and NEG Limma differential analysis
7. Combined POS + NEG Wilcoxon and optional OPLS-DA
8. VIP/Limma intersection

The sample alignment is performed by sample names before models are fit. QC samples with no clinical record are labeled from the configured QC pattern. Unmatched non-QC samples stop the workflow instead of being silently assigned to QC.

## Configuration

Edit `config/analysis.yml` for paths, column names, group mapping, QC RSD threshold, imputation, log transformation, model parameters, and plot settings. Keep machine-specific paths out of the shared default config when possible; use a local config file and pass it with `--config=path/to/file.yml`.

## Notes

- The source analysis used multiple different fold-change thresholds and models. This first modular version preserves the principal workflow and uses the configured Limma threshold; confirm the intended contrast and thresholds before interpreting results.
- Feature selection followed by OPLS-DA on the same samples can overstate separation. Treat the model as exploratory unless feature selection and performance evaluation are separated appropriately.
- Do not commit patient data or generated result files. Add local data and results to `.gitignore` before using version control.
