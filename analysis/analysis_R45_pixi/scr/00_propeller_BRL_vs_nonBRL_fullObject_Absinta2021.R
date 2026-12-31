# AIM ---------------------------------------------------------------------
# Test the cell type proportion differences BRL vs non-BRL with propeller (speckle) on the full Absinta 2021 WM object (all20_integrated_clean_metadata.rds).
# Same samples as 00_propeller_BRL_vs_nonBRL_IMM_Absinta2021.R: s2, s6 (BRL) and s9, s11, s13 (non-BRL) of LUT_WM_Nature2021_BRL.csv
# The proportions are the share of each cell_type among all the cells of a sample. cell_type is the manual annotation of the seurat_clusters
# NOTICE:
# - BRL is the first level of the group, so PropRatio = BRL / non-BRL and a positive Tstatistic = higher proportion in BRL
# - only 2 BRL vs 3 non-BRL samples: the test has low power

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(speckle)
library(limma)
library(statmod)
library(cowplot)
library(ComplexHeatmap)
library(circlize)

out_image <- "../../out/image/analysis_R45_pixi/00_propeller_BRL_fullObject"
out_table <- "../../out/table/analysis_R45_pixi/00_propeller_BRL_fullObject"
dir.create(out_image, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table, recursive = TRUE, showWarnings = FALSE)

# parameters --------------------------------------------------------------
# significance threshold on the FDR
fdr_thr <- 0.05

# in the plots, flag (red point) the samples with fewer cells than this
min_cells_flag <- 50

# read in the data --------------------------------------------------------
sobj <- readRDS("../../data/WM_data/WM_data_Absinta_Nature2021/all20_integrated_clean_metadata.rds") %>%
  UpdateSeuratObject()

# LUT with the BRL classification (sample_seurat matches the "sample" metadata column)
LUT <- read_csv("../../data/LUT_WM_Nature2021_BRL.csv") %>%
  mutate(sample_seurat = as.character(sample_seurat))

# manual annotation of the clusters
cluster_annotation_lut <- data.frame(
  cluster_id = as.factor(0:17),
  cell_type = c(
    "Oligo", # 0
    "Oligo", # 1
    "Oligo", # 2
    "Oligo", # 3
    "Ast",   # 4
    "Imm",   # 5
    "Oligo", # 6
    "Neu",   # 7
    "OPC",   # 8
    "Ast",   # 9
    "Imm",   # 10
    "Vas",   # 11
    "Ast",   # 12
    "Vas",   # 13
    "Ast",   # 14
    "Neu",   # 15
    "Lym",   # 16
    "Imm"    # 17
  ),
  stringsAsFactors = FALSE
)

# wrangling ---------------------------------------------------------------
# only the metadata is needed: add the cell type and the class and keep the samples in the LUT
meta <- sobj@meta.data %>%
  rownames_to_column("barcode") %>%
  left_join(cluster_annotation_lut, by = c("seurat_clusters" = "cluster_id")) %>%
  left_join(LUT %>% select(sample_seurat, sample_id, class), by = c("sample" = "sample_seurat")) %>%
  filter(!is.na(class)) %>%
  mutate(group = factor(class, levels = c("BRL", "non-BRL")),
         cluster = factor(cell_type))

rm(sobj)
gc()

# confirm the annotation of the clusters
meta %>%
  count(seurat_clusters, cell_type) %>%
  print()

# the design of the test: samples and class
meta %>%
  count(group, sample_id) %>%
  print()

# propeller ---------------------------------------------------------------
# cluster is the cell type, sample is the biological replicate, group is the class
# the proportions are logit transformed (default) and tested with a moderated t-test
res <- propeller(clusters = meta$cluster,
                 sample = meta$sample_id,
                 group = meta$group) %>%
  rownames_to_column("cluster")

res

res %>%
  write_tsv(file.path(out_table, "00_propeller_BRL_vs_nonBRL_cell_type.tsv"))

# proportions per sample, include the missing cell types as 0
df_summary <- meta %>%
  count(sample_id, group, cluster, name = "n") %>%
  complete(nesting(sample_id, group), cluster, fill = list(n = 0)) %>%
  group_by(sample_id) %>%
  mutate(tot = sum(n),
         prop = n/tot,
         low_cells = tot < min_cells_flag) %>%
  ungroup()

df_summary %>%
  write_tsv(file.path(out_table, "00_propeller_prop_BRL_vs_nonBRL_cell_type.tsv"))

# plots -------------------------------------------------------------------
# in the boxplots non-BRL is on the left, as reference
df_plot <- df_summary %>%
  mutate(group = factor(group, levels = c("non-BRL", "BRL")))

# plot 01: one panel per cell type, the strip reports the p value and the FDR
df_lab <- res %>%
  mutate(label = paste0(cluster, "\np=", signif(P.Value, 2), " FDR=", signif(FDR, 2))) %>%
  arrange(cluster)

p01 <- df_plot %>%
  inner_join(df_lab %>% select(cluster, label), by = "cluster") %>%
  mutate(label = factor(label, levels = df_lab$label)) %>%
  ggplot(aes(x = group, y = prop)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(aes(color = low_cells), position = position_jitter(width = 0.1, height = 0, seed = 1), shape = 1, alpha = 0.7) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"), guide = "none") +
  facet_wrap(~label, scales = "free", ncol = 4) +
  theme_bw() +
  theme(strip.background = element_blank(), axis.text.x = element_text(hjust = 1, angle = 45)) +
  labs(x = NULL, title = "propeller BRL vs non-BRL - cell_type", subtitle = paste0("red = sample with < ", min_cells_flag, " cells"))

ggsave(file.path(out_image, "00_propeller_plot01_cell_type.pdf"), plot = p01, width = 11, height = 2.5 * ceiling(nrow(res) / 4) + 1)

# plot 02: all the cell types in one panel
p02 <- df_plot %>%
  ggplot(aes(x = cluster, y = prop, color = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, jitter.height = 0, dodge.width = 0.75, seed = 1), alpha = 0.7) +
  theme_cowplot() +
  scale_y_sqrt() +
  labs(color = "class", title = "propeller BRL vs non-BRL - cell_type")

ggsave(file.path(out_image, "00_propeller_plot02_cell_type.pdf"), plot = p02, width = 0.5 * nrow(res) + 4, height = 6)

# barplot of the cells and of the proportions per sample
p_count <- df_plot %>%
  ggplot(aes(x = sample_id, y = n, fill = cluster)) +
  geom_col() +
  facet_grid(~group, scales = "free_x", space = "free_x") +
  theme_cowplot() +
  theme(strip.background = element_blank()) +
  labs(x = "sample", y = "n cells")

p_prop <- p_count +
  aes(y = prop) +
  labs(y = "proportion")

ggsave(file.path(out_image, "00_propeller_barplot_cell_type.pdf"), plot = plot_grid(p_count, p_prop, ncol = 2), width = 12, height = 5)

# heatmap of the proportions per sample -----------------------------------
# logit transform as in propeller (clamped to avoid infinite values for the zeros), then z-score per cell type
mat_logit <- df_summary %>%
  mutate(logit_prop = qlogis(pmin(pmax(prop, 1e-4), 1 - 1e-4))) %>%
  group_by(cluster) %>%
  mutate(scale_logit_prop = scale(logit_prop) %>% .[,1]) %>%
  ungroup() %>%
  select(cluster, sample_id, scale_logit_prop) %>%
  pivot_wider(names_from = sample_id, values_from = scale_logit_prop) %>%
  column_to_rownames("cluster") %>%
  as.matrix()

meta_sample <- data.frame(sample_id = colnames(mat_logit)) %>%
  left_join(distinct(meta, sample_id, group), by = "sample_id")

ht <- Heatmap(mat_logit, show_column_names = TRUE, show_row_dend = FALSE,
              name = "scaled_logit_prop",
              column_title = "sample",
              row_title = "cell_type",
              col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
              cluster_columns = FALSE,
              column_split = meta_sample$group,
              top_annotation = HeatmapAnnotation(class = meta_sample$group,
                                                 col = list(class = c("non-BRL" = "blue", "BRL" = "red"))),
              show_row_names = TRUE)

pdf(file.path(out_image, "00_propeller_heatmap_scaled_logit.pdf"), width = 7, height = 6)
draw(ht)
dev.off()
