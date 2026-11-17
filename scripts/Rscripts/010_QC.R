# 2026-11-17
# load all the data and do QC

# Make directories ----
analysis_step <- "010_QC"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path))

# load packages ----
library(tidyverse)
library(data.table)
library(Matrix)
library(Seurat)

# helpers ----
ws <- "/Users/hiroto/WORKSPACE"
source(file.path(ws, "common_Rscripts/harmonize_symbols.R"))

# load data ----
# dataset <- "GSE183904"
meta <- readRDS("out_data/RDSfiles/metadata.RDS")
meta <- meta %>% select(gsm, patient, tissue_type, Lauren, TCGA)
files_list <- list.files(path = "data/GSE183904_RAW", pattern = "\\.csv\\.gz$", full.names = T)

seu_list <- list()
for (f in files_list) {
  gsm <- sub("_.*$", "", basename(f))
  
  dt <- fread(f)
  genes <- as.character(dt[[1]])
  if (anyDuplicated(genes)) {
    stop("Duplicated gene symbols detected in ", gsm)
  }
  mtx <- as.matrix(dt[, -1, with = FALSE])
  rownames(mtx) <- genes
  mtx <- Matrix(mtx, sparse = TRUE)
  
  sample_meta <- meta[meta$gsm == gsm, ]
  if (nrow(sample_meta) != 1) {
    stop("Expected exactly one metadata row for ", gsm)
  }
  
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
    min.features = 0,
    meta.data = cell_meta
  )
  
  seu_list[[gsm]] <- seu
}

# DoubletFinder ----
## > doublets were already removed (they say so in the method)

# merge the list ----
seu <- merge(x = seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list), merge.data = FALSE)
seu <- JoinLayers(seu)

# harmonize symbols ----
seu <- harmonize_symbols(seu)
write_csv(seu@misc$symbol_mapping, file.path(res_path, "HGNC_mapping.csv"))
write_csv(seu@misc$symbol_issues, file.path(res_path, "HGNC_issues.csv"))

# organize metadata ----
seu$dataset <- "GSE183904"
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)
str(seu@meta.data)

# QC ----
Idents(seu) <- "orig.ident"
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) # It looks the data are already filtered
ggsave("QC_vln_unfil.png", path = plot_path, width = 15, height = 3, units = "in", dpi = 150)
## > assume the data is already filtered, 

# Save object
saveRDS(seu, file.path("out_data/RDSfiles", "seu_010_raw.RDS"))
