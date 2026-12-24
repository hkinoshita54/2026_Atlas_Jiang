# Mast cells
# 2026-12-24

# Setting up ----
## Make directories
analysis_step <- "080_mast"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/theme_panel.R")

# Clustering ----
seu <- readRDS("out_data/RDSfiles/seu_020_all.RDS")
seu <- subset(seu, subset = celltype1 %in% c("Mast"))

### > only 400 cells > save as it is without checking contamination

saveRDS(seu, file = "out_data/RDSfiles/seu_080_mast.RDS")
