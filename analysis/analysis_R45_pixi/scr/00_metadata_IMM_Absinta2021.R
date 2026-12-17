# AIM ---------------------------------------------------------------------
# using the immune (IMM) subset of Absinta 2021:
# 1. plot the UMAP by cluster and the TSPO expression density
# 2. count the number of barcodes per sample per cluster (including the zero counts),
#    add the sample ID from the LUT and save the table as
#    00_meta_summary_IMM_Absinta2021_wzero.tsv

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(Nebulosa)

out_image <- "../../out/image/analysis_R45_pixi/general"
out_table <- "../../out/table/analysis_R45_pixi/general"

GOI <- "TSPO"

# read in the datasets ----------------------------------------------------
# load the boject
data.Absinta <- readRDS("../../data/all20_immune.rds") %>%
  UpdateSeuratObject()

# load the LUT for sample identificartion
LUT <- read_csv("../../data/LUT_WM_Nature2021.csv")

# confirm the identity of the dataset
DimPlot(data.Absinta,reduction = "umap",label = T,group.by = "seurat_clusters")

# confirm the density plot added to the paper
DimPlot(data.Absinta,reduction = "umap",label = T,group.by = "seurat_clusters") | (plot_density(data.Absinta, GOI, reduction = "umap") & scale_color_gradientn(colors = c("blue", "white", "red")))

# wrangling ---------------------------------------------------------------
meta_df <- data.Absinta@meta.data

# make the summary complete
test_02 <- meta_df %>%
  group_by(sample,seurat_clusters) %>%
  summarise(n = n(),.groups = "drop") %>%
  complete(sample,seurat_clusters,fill = list(n = 0)) %>%
  left_join(LUT %>% mutate(sample_seurat = as.character(sample_seurat)),by = c("sample" = "sample_seurat"))

test_02 %>%
  write_tsv(file = file.path(out_table,"00_meta_summary_IMM_Absinta2021_wzero.tsv"))

# alternative methods (not used) ------------------------------------------
# make the summary using the crossing
# df_crossing <- crossing(sample = meta_df$sample %>% unique(),
#                         seurat_clusters = meta_df$seurat_clusters %>% unique())

# test <- df_crossing %>%
#   left_join(
#     meta_df %>%
#       group_by(sample,seurat_clusters) %>%
#       summarise(n = n(),.groups = "drop")
#   ) %>%
#   left_join(LUT %>% mutate(sample_seurat = as.character(sample_seurat)),by = c("sample" = "sample_seurat")) %>%
#   mutate(n = case_when(is.na(n)~0,
#                        T~n))

# use pivot
# meta_df %>%
#   group_by(sample,seurat_clusters) %>%
#   summarise(n = n(),.groups = "drop") %>%
#   left_join(LUT %>% mutate(sample_seurat = as.character(sample_seurat)),by = c("sample" = "sample_seurat")) %>%
#   pivot_wider(names_from = sample_id,values_from = n,id_cols = -sample,values_fill = 0) %>%
#   pivot_longer(names_to = "sample_id",values_to = "n",cols = -seurat_clusters)
