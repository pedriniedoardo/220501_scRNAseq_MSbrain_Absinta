# AIM ---------------------------------------------------------------------
# build the DESeq2 object of Eliana's bulk RNAseq data (MS vs CTRL samples)
# minimal version of analysis/R_analysis/scr/201_ELiana_bulk_import_ALL_update.R
# run from the analysis_R45_pixi folder, before 209_heatmap_marker_genes_bulk.R

# libraries ---------------------------------------------------------------
library(tidyverse)
library(DESeq2)

# input and output --------------------------------------------------------
# raw counts (matrix provided by Luca Lambroia) and sample metadata
file_counts <- "../../data/eliana_bulkRNAseq/raw_counts_update.rds"
file_lut <- "../../data/eliana_bulkRNAseq/LUT_samples_update.csv"
dir_out <- "../../out/object/analysis_R45_pixi/eliana_bulk"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# expression data ---------------------------------------------------------
raw_counts <- readRDS(file_counts)

# fix the name of the samples
colnames(raw_counts) <- paste0("RNA_",str_extract(colnames(raw_counts),pattern = "MRA[_,-]\\d+"))

# metadata ----------------------------------------------------------------
# according to Eliana sample MS_96 was removed and sample CTR_33 kept, with the gender switched
LUT_samples <- read_csv(file_lut) %>%
  column_to_rownames()

# keep only the samples listed in the metadata, in the same order
mat_exp <- raw_counts[,LUT_samples$`HUGE-ID`]

# model -------------------------------------------------------------------
# treatment cannot be included as it is colinear with disease
gender <- LUT_samples$sex
disease <- factor(LUT_samples$Group,levels = c("CTRL","MS"))

design <- model.matrix(~ gender + disease)
colnames(design)[1] <- c("intercept")

# build the object --------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = mat_exp,
                              colData = LUT_samples,
                              design = design)

saveRDS(dds,file = file.path(dir_out,"201_dds_all_update.rds"))
