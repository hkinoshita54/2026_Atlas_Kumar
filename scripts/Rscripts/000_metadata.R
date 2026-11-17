# 2026-11-17
# create a harmonized metadata table from multiple tables

# Make directories ----
analysis_step <- "000_metadata"
plot_path <- file.path("plot", analysis_step)
res_path <- file.path("result", analysis_step)
fs::dir_create(c(plot_path, res_path))

# load packages ----
library(tidyverse)
library(openxlsx2)

# load meta data tables ----
pts_sample <- read_xlsx("data/metadata/pts_sample.xlsx") # from GEO GSE183904 web page
names(pts_sample) <- c("patient", "pri_T", "pri_NT", "peri_T", "peri_NT")
pts_sample <- pivot_longer(pts_sample, cols = c("pri_T", "pri_NT", "peri_T", "peri_NT"), names_to = "tissue_type", values_to = "sample_ID")
pts_sample <- filter(pts_sample, sample_ID != "-")
pts_sample$sample_ID <- sub(pattern = ".csv", replacement = "", pts_sample$sample_ID)

GSM_sample <- read_xlsx("data/metadata/GSM_sample.xlsx", col_names = FALSE) # from GEO GSE183904 web page
colnames(GSM_sample) <- c("gsm", "sample_ID", "tissue")

GSM_sample_pts <- inner_join(GSM_sample, pts_sample, by = "sample_ID")

supp_table1 <- read_xlsx("data/metadata/supp_table1.xlsx") # from paper's supplementary data
supp_table1 <- supp_table1[,-1]
names(supp_table1)[1] <- "patient"

metadata <- left_join(GSM_sample_pts, supp_table1, by = "patient")
# metadata$sample_ID <- sub(pattern = "sample", replacement = "", metadata$sample_ID) %>% as.integer()
metadata[metadata=="N.A"] <- NA
metadata$patient = factor(metadata$patient, levels = sort(unique(metadata$patient)))
metadata$tissue_type = factor(metadata$tissue_type, levels = c("pri_T", "pri_NT", "peri_T", "peri_NT"))
metadata$Location = factor(metadata$Location)
metadata$Laurens[metadata$Laurens == "Mixed intestinal and diffuse"] <- "Mixed"
metadata$Laurens = factor(metadata$Laurens, levels = c("Intestinal", "Diffuse", "Mixed", "Metastatic"))
metadata$TCGA = factor(metadata$TCGA, levels = c("MSI", "GS", "CIN"))

metadata$`Stage*`[metadata$`Stage*` %in% c("DM", "Normal")] = NA
metadata$`Stage*` = factor(metadata$`Stage*`, levels = c("I", "II", "III", "IV"))

metadata <- metadata %>% 
  select(
    gsm,
    sample_ID,
    patient,
    tissue_type,
    Lauren = Laurens,
    TCGA,
    Age = `Age `,
    Gender,
    Location,
    Stage = `Stage*`,
  )

saveRDS(metadata, "out_data/RDSfiles/metadata.RDS")

