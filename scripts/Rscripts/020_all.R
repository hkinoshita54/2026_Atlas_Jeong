# all cells
# 2026-12-23
# Setting up ----

## Make directories
analysis_step <- "020_all"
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
seu <- readRDS("out_data/RDSfiles/seu_010_filt.RDS")

seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 4000)
hvg <- VariableFeatures(seu)
cc.genes <- Seurat::cc.genes
seu <- CellCycleScoring(seu, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes, set.ident = FALSE)
seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))
npcs <- 50
seu <- RunPCA(seu, npcs = npcs)
seu <- FindNeighbors(seu, dims = 1:npcs)
seu <- FindClusters(seu, resolution = 1)
seu <- RunUMAP(seu, dims = 1:npcs)

DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 4))
ggsave("cluster.pdf", path = plot_path, width = 50, height = 30, units = "mm")

DimPlot(seu, group.by = "patient", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes() & NoLegend() & labs(title = "Patient") 
ggsave("pt.pdf", path = plot_path, width = 25, height = 30, units = "mm")

DimPlot(seu, group.by = "tissue_type", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes() & labs(title = "Tissue")
ggsave("tissue.pdf", path = plot_path, width = 30, height = 30, units = "mm")

# Check markers ----
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers.csv"))

## Check if there are RBC clusters
features <- c(
  "MKI67", "TOP2A", "MUC5AC", "TFF1", "MUC6", "PGA4", "ATP4B", "CHGA", "TRPM5", "TFF3", "CEACAM5","CEACAM6", "MSLN",
  "JCHAIN", "CD79A", "CD3D", "CD3E", "DCN", "PDGFRA", "COL1A1", "TYROBP","S100A9", "C1QC", "PECAM1", "VWF", "PLVAP", "SOX10", "S100B"
)
purrr::walk(features, \(x) {
  save_fp(x, seu = seu, path = fp_path, pt.size = 2)
})

## violin plots
VlnPlot(seu, features = c("nFeature_RNA"), pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("vln_nFeature.pdf", path = plot_path, width = 150, height = 35, units = "mm")

# Add celltype1 annotation ----
seu <- subset(seu, subset = seurat_clusters %in% c(10), invert = TRUE) # low quality cells
seu$celltype1 <- NA_character_
seu$celltype1[seu$seurat_clusters %in% c(9,13,15,24,26)] <- "Epi"
seu$celltype1[seu$seurat_clusters %in% c(1,2,5,11,17,18)] <- "T_NK"
seu$celltype1[seu$seurat_clusters %in% c(0,8,21)] <- "Bcell"
seu$celltype1[seu$seurat_clusters %in% c(3,7,14)] <- "Plasma"
seu$celltype1[seu$seurat_clusters %in% c(6,16,20,22,23)] <- "Mye"
seu$celltype1[seu$seurat_clusters %in% c(19)] <- "Mast"
seu$celltype1[seu$seurat_clusters %in% c(12)] <- "Fibro"
seu$celltype1[seu$seurat_clusters %in% c(4)] <- "EC"
seu$celltype1[seu$seurat_clusters %in% c(25)] <- "Myo"
seu$celltype1 <- factor(
  seu$celltype1,
  levels = c(
    "Epi", "T_NK", "Bcell", "Plasma", "Mye",
    "Mast", "Fibro", "Myo", "EC", "Glia"
  )
)
DimPlot(seu, group.by = "celltype1", cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes()
ggsave("celltype1.pdf", path = plot_path, width = 35, height = 30, units = "mm")

# save RDS ----
seu[["RNA"]]$scale.data <- NULL
seu[["RNA"]]$data <- NULL
seu$RNA_snn_res.0.5 <- NULL
seu$RNA_snn_res.1 <- NULL
saveRDS(seu, file = "out_data/RDSfiles/seu_020_all.RDS")
