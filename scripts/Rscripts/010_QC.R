# 2026-12-24

# Setting up ----

## Make directories
analysis_step <- "010_QC"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/harmonize_symbols.R")

# load data ----
### SraRunTable downloaded from GEO's Sra run selector
### also refer to TableS1
### load only primary tumor and adjacent non-tumor tissue samples
sra_table <- read.delim(file = "data/SraRunTable.csv", sep = ",") 
sra_table <- dplyr::filter(sra_table, tissue == "stomach") 
sample_name <- pull(sra_table, Sample.Name) %>% sort() %>% unique()
nsample <- length(sample_name)

seu_list <- list()
for (sn in sample_name){
  mtx <- dir(path = "./data/GSE163558_RAW", pattern = paste0(sn, "_.*_matrix\\.mtx\\.gz$"), full.names = TRUE)
  features <- dir(path = "./data/GSE163558_RAW", pattern = paste0(sn, "_.*_features\\.tsv\\.gz$"), full.names = TRUE)
  barcodes <- dir(path = "./data/GSE163558_RAW", pattern = paste0(sn, "_.*_barcodes\\.tsv\\.gz$"), full.names = TRUE)
  cts <- ReadMtx(mtx = mtx, features = features, cells = barcodes)
  seu <- CreateSeuratObject(counts = cts, project = sn, min.cells = 0, min.features = 200)
  seu_list[sn] <- seu
}

seu_raw <- merge(x = seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list))
seu_list <- SplitObject(seu_raw, split.by = "orig.ident")

## DoubletFinder
source("scripts/Rscripts/helpers/DoubletFinder.R")

# Transfer DoubletFinder classifications ----
seu <- seu_raw
seu$doublet_finder <- NA_character_

for (sn in names(seu_list)) {
  cells <- colnames(seu_list[[sn]])
  seu$doublet_finder[cells] <- as.character(seu_list[[sn]]$doublet_finder)
}

# organize metadata ----
str(seu@meta.data)
seu$dataset <- "GSE163558"

## patient
seu$patient <- NA_character_
seu$patient[seu$orig.ident == "GSM5004180"] <- "Jiang1" # Patient 1 in Table S1
seu$patient[seu$orig.ident %in%  c("GSM5004181", "GSM5004183")] <- "Jiang2" # Patient 2 in Table S1
seu$patient[seu$orig.ident == "GSM5004182"] <- "Jiang3" # Patient 4 in Table S1
seu$patient <- factor(seu$patient, levels = c("Jiang1", "Jiang2", "Jiang3"))

## tissue_type
seu$tissue_type <- "T"
seu$tissue_type[seu$orig.ident == "GSM5004183"] <- "N"

## Lauren
seu$Lauren <- "Intestinal"
seu$Lauren <- factor(seu$Lauren, levels = c("Intestinal", "Diffuse"))
seu$sample <- seu$orig.ident
seu$gsm <- seu$orig.ident
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)
str(seu@meta.data)

# QC ----
Idents(seu) <- "orig.ident"
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("QC_vln_unfil.pdf", path = plot_path, width = 75, height = 35, units = "mm")

# Filter ----
seu_unfilt <- seu
table(seu$orig.ident, seu$doublet_finder, useNA = "ifany")
seu <- seu[, is.na(seu$doublet_finder) | seu$doublet_finder == "Singlet"]
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 25)

VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("QC_vln_filt.pdf", path = plot_path, width = 75, height = 35, units = "mm")

# harmonize symbols ----
seu <- JoinLayers(seu)
seu <- harmonize_symbols(seu)
write_csv(seu@misc$symbol_mapping, file.path(res_path, "HGNC_mapping.csv"))
write_csv(seu@misc$symbol_issues, file.path(res_path, "HGNC_issues.csv"))

# Save filtered object ----
saveRDS(seu, "out_data/RDSfiles/seu_010_filt.RDS")

