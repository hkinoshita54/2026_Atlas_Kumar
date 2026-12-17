# 2026-11-24
# Primary tumors and paired non-tumor tissues

# Settings ----

## Make directories 
analysis_step <- "020_pri"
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
seu <- readRDS("out_data/RDSfiles/seu_010_raw.RDS")
seu <- subset(seu, subset = tissue_type %in% c("pri_T", "pri_NT"))
seu$tissue_type <- factor(
  seu$tissue_type,
  levels = c("pri_NT", "pri_T"),
  labels = c("N", "T")
)
seu$patient <- droplevels(seu$patient)
levels(seu$patient)

## Clustering w/ Harmony integration
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$patient)
seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 4000)
hvg <- VariableFeatures(seu)

cc.genes <- Seurat::cc.genes
seu <- CellCycleScoring(seu, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes, set.ident = FALSE)
seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))

npcs <- 50
seu <- RunPCA(seu, npcs = npcs)
set.seed(123)
seu <- IntegrateLayers(
  object = seu, method = HarmonyIntegration,
  orig.reduction = "pca", 
  new.reduction = "harmony")
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)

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
seu <- JoinLayers(seu)
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers.csv"))

## Check if there are RBC clusters
features <- c("HBA1", "HBA2", "HBB")
purrr::walk(features, \(x) {
  save_fp(x, seu = seu, path = fp_path, pt.size = 2)
})

# Add celltype1 annotation ----
seu$celltype1 <- ""
seu$celltype1[seu$seurat_clusters %in% c(0,2,8,18,24)] <- "T_NK"
seu$celltype1[seu$seurat_clusters %in% c(10)] <- "Bcell"
seu$celltype1[seu$seurat_clusters %in% c(1,15,17,23)] <- "Plasma"
seu$celltype1[seu$seurat_clusters %in% c(5,11)] <- "Mye"
seu$celltype1[seu$seurat_clusters %in% c(13)] <- "Mast"
seu$celltype1[seu$seurat_clusters %in% c(9,12,19)] <- "Fibro"
seu$celltype1[seu$seurat_clusters %in% c(14)] <- "Myo"
seu$celltype1[seu$seurat_clusters %in% c(6,20)] <- "EC"
seu$celltype1[seu$seurat_clusters %in% c(26)] <- "Glia"
seu$celltype1[seu$seurat_clusters %in% c(3,4,7,16,21,22,25)] <- "Epi"
seu$celltype1 <- factor(seu$celltype1, levels = c("Epi", "T_NK", "Bcell", "Plasma", "Mye", "Mast", "Fibro", "EC", "Myo", "Glia"))
DimPlot(seu, group.by = "celltype1", cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 2)) &
  theme_panel() & NoAxes()
ggsave("celltype1.pdf", path = plot_path, width = 45, height = 30, units = "mm")

# dotplot ----
markers <- c(
  "EPCAM", "KRT8", "KRT19",
  "CD3D", "CD3E", "NKG7",
  "MS4A1", "CD19", "CD79A",
  "MZB1", "JCHAIN", "TNFRSF17",
  "LST1", "TYROBP", "AIF1",
  "TPSAB1", "CPA3", "KIT",
  "DCN", "COL1A1", "PDGFRA",
  "PECAM1", "VWF", "CLDN5",
  "ACTA2", "TAGLN", "RGS5",
  "S100B", "PLP1", "CDH19"
)

DotPlot_fig(seu, features = markers)
ggsave("dotplot.pdf", path = plot_path, width = 90, height = 40, units = "mm")

# save RDS ----
# seu <- DietSeurat(seu)
seu[["RNA"]]$scale.data <- NULL
seu[["RNA"]]$data <- NULL
seu$RNA_snn_res.0.5 <- NULL
# seu$RNA_snn_res.1 <- NULL
saveRDS(seu, file = "out_data/RDSfiles/seu_020_pri.RDS")
