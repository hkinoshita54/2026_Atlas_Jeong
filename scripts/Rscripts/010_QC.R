# 2026-12-23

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
library(data.table)
library(Matrix)
library(Seurat)
source("scripts/Rscripts/helpers/harmonize_symbols.R")

# load data ----
## SraRunTable downloaded from GEO's Sra run selector
sra_table <- read.delim(file = "data/SraRunTable.csv", sep = ",") 
meta <- sra_table %>% 
  select(gsm = Sample.Name, patient, tissue_type = tissue) %>% 
  distinct() %>% 
  arrange(gsm) %>% 
  mutate(
  layer = recode(tissue_type, "normal gastric tissue" = NA_character_, "superficial layer of gastric cancer" = "S", "deep layer of gastric cancer" = "D"),
  tissue_type = recode(tissue_type,"normal gastric tissue" = "NT","superficial layer of gastric cancer" = "T","deep layer of gastric cancer" = "T"),
  patient = sub("patient", "Jeong", patient)
)
nsample <- nrow(meta)

saveRDS(meta, "out_data/RDSfiles/metadata.RDS")

## Create a list of Seurat object
files_list <- list.files(path = "data/GSE167297_RAW", pattern = "\\.txt\\.gz$", full.names = T) %>% sort()

seu_list <- list()
for (f in files_list) {
  gsm <- sub("_.*$", "", basename(f))
  
  dt <- fread(f)
  genes <- make.unique(dt[[1]])
  mtx <- as.matrix(dt[, -1, with = FALSE])
  rownames(mtx) <- genes
  mtx <- Matrix(mtx, sparse = TRUE)
  
  sample_meta <- meta[meta$gsm == gsm, ]
  
  cell_meta <- data.frame(
    cell_ID = colnames(mtx),
    gsm = gsm
  ) %>%
    left_join(sample_meta, by = "gsm") %>%
    column_to_rownames("cell_ID")
  
  seu <- CreateSeuratObject(
    counts = mtx,
    project = gsm,
    min.cells = 0,
    min.features = 200,
    meta.data = cell_meta
  )
  
  seu_list[[gsm]] <- seu
}

## Sanity check
length(seu_list)
names(seu_list)

sapply(seu_list, ncol)
sapply(seu_list, function(x) unique(x$patient))
sapply(seu_list, function(x) unique(x$tissue_type))
sapply(seu_list, function(x) unique(x$layer))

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
seu$dataset <- "GSE167297"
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
