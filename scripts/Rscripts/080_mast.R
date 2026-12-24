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

# # w/ harmony per patient
# seu[["RNA"]] <- split(seu[["RNA"]], f = seu$patient)
# seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 2000)
# hvg <- VariableFeatures(seu)
# seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))
# 
# npcs <- 30
# seu <- RunPCA(seu, npcs = npcs)
# set.seed(123)
# seu <- IntegrateLayers(
#   object = seu, method = HarmonyIntegration,
#   orig.reduction = "pca",
#   new.reduction = "harmony")
# seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
# seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
# seu <- RunUMAP(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
# 
# DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 6) &
#   theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
#   guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 1))
# ggsave("cluster.pdf", path = plot_path, width = 30, height = 30, units = "mm")
# 
# # Check markers ----
# seu <- JoinLayers(seu)
# markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
# markers %>%
#   group_by(cluster) %>%
#   dplyr::filter(avg_log2FC > 1) %>%
#   slice_head(n = 20) %>%
#   ungroup() -> top20
# write_csv(top20, file = file.path(res_path, "top20_markers.csv"))
# 
# ## feature plots
# features <- c(
#   "MS4A2", "KIT", "TPSAB1", "TPSB2",
#   "LIPF", "MUC5AC", "TFF2",  "TYROBP", "FCER1G","CD3D", "CD3E", "JCHAIN", "CD79A", "DCN", "COL1A1"
# )
# purrr::walk(features, \(x) {
#   save_fp(x, seu = seu, path = fp_path, pt.size = 6)
# })
# 
# # remove contamination
# seu <- subset(seu, subset = seurat_clusters %in% c(5), invert = TRUE) # remove obvious contamination
# 
# DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 6) &
#   theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
#   guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 3))
# ggsave("cluster2.pdf", path = plot_path, width = 40, height = 30, units = "mm")
# 
# # save RDS ----
# seu[["RNA"]]$data <- NULL
# seu[["RNA"]]$scale.data <- NULL
# seu$RNA_snn_res.0.5 <- NULL
# saveRDS(seu, file = "out_data/RDSfiles/seu_080_mast.RDS")
