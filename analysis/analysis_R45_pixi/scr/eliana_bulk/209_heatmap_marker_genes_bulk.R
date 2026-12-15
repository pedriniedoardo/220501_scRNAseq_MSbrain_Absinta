# AIM ---------------------------------------------------------------------
# heatmap of known cell type marker genes on Eliana's bulk RNAseq data
# expression is z-scored within each sample, across the marker genes
# extracted from analysis/R_analysis/scr/209_plot_marker_genes.R
# run from the analysis_R45_pixi folder

# libraries ---------------------------------------------------------------
library(tidyverse)
library(DESeq2)
library(cowplot)

# input and output --------------------------------------------------------
# object built by 201_import_bulk.R
file_dds <- "../../out/object/analysis_R45_pixi/eliana_bulk/201_dds_all_update.rds"
dir_out <- "../../out/image/analysis_R45_pixi/eliana_bulk"
file_out <- file.path(dir_out,"209_heatmap_scale_between_genes_bulk.pdf")
file_out2 <- file.path(dir_out,"209_heatmap_scale_between_genes_bulk_02.pdf")
file_out3 <- file.path(dir_out,"209_heatmap_scale_between_genes_bulk_03.pdf")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# marker genes ------------------------------------------------------------
# the order of the list is the order of the panels in the plot
marker_gene_panel <- list(
  ASTRO = c("GFAP", "AQP4", "ALDH1L1", "S100B", "SLC1A2"),
  B_CELLS = c("MS4A1", "CD79A", "JCHAIN"),
  T_CELLS = c("CD3D", "CD3E", "CD2", "CD8A"),
  ENDOTHELIAL = c("CLDN5", "PECAM1", "VWF", "CDH5", "FLT1"),
  PERICYTE = c("PDGFRB", "RGS5", "ACTA2"),
  IMMUNE = c("AIF1", "CX3CR1", "P2RY12", "TMEM119", "CSF1R"),
  NEURONS = c("RBFOX3", "SYP", "SNAP25", "SYT1", "TUBB3"),
  OLIGO = c("MOG", "MBP", "PLP1", "MAG", "CNP"),
  OPC = c("PDGFRA", "SOX10", "OLIG2", "OLIG1")
)

shortlist_features_df <- enframe(marker_gene_panel,name = "cat",value = "gene") %>%
  unnest(gene) %>%
  mutate(cat = factor(cat,levels = names(marker_gene_panel)))

# normalized counts -------------------------------------------------------
dds <- readRDS(file_dds) %>%
  estimateSizeFactors()

exp_norm <- counts(dds,normalized = TRUE)

exp_norm_long <- exp_norm %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(names_to = "sample_id",values_to = "norm_exp",-gene)

# genes absent from the object are plotted as 0 expression
message("marker genes not found in the data: ",
        paste(setdiff(shortlist_features_df$gene,rownames(exp_norm)),collapse = ", "))

# scale -------------------------------------------------------------------
df_plot <- crossing(gene = shortlist_features_df$gene,
                    sample_id = colnames(exp_norm)) %>%
  left_join(exp_norm_long,by = c("gene","sample_id")) %>%
  mutate(norm_exp = replace_na(norm_exp,0)) %>%
  group_by(sample_id) %>%
  mutate(norm_exp.scaled = scale(norm_exp)[,1]) %>%
  ungroup() %>%
  left_join(shortlist_features_df,by = "gene")

# plot --------------------------------------------------------------------
p <- ggplot(df_plot,aes(x = gene,y = sample_id)) +
  geom_tile(aes(fill = norm_exp.scaled), width = 0.95, height = 0.95, linewidth = 0.2, color = "white") +
  facet_grid(~cat,scales = "free",space = "free") +
  theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1,angle = 90),
        strip.text.x = element_text(angle = 0)) +
  scale_fill_gradientn(colours = viridis::turbo(20), limits = c(-0.5,3), oob = scales::squish,
                       name = 'avg exp scaled\n between genes')

ggsave(file_out,plot = p,width = 14,height = 4)

# plot alterrnatives remove CNP
# squish also the upper limit to 1
p2 <- ggplot(df_plot %>%
               filter(!gene %in% c("CNP")),aes(x = gene,y = sample_id)) +
  geom_tile(aes(fill = norm_exp.scaled), width = 0.95, height = 0.95, linewidth = 0.2, color = "white") +
  facet_grid(~cat,scales = "free",space = "free") +
  theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1,angle = 90),
        strip.text.x = element_text(angle = 0)) +
  scale_fill_gradientn(colours = viridis::turbo(20), limits = c(-0.5,1), oob = scales::squish,
                       name = 'avg exp scaled\n between genes')

ggsave(file_out2,plot = p2,width = 14,height = 4)

# remove also CLDN5
p3 <- ggplot(df_plot %>%
               filter(!gene %in% c("CNP","CLDN5")),aes(x = gene,y = sample_id)) +
  geom_tile(aes(fill = norm_exp.scaled), width = 0.95, height = 0.95, linewidth = 0.2, color = "white") +
  facet_grid(~cat,scales = "free",space = "free") +
  theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1,angle = 90),
        strip.text.x = element_text(angle = 0)) +
  scale_fill_gradientn(colours = viridis::turbo(20), limits = c(-0.5,1), oob = scales::squish,
                       name = 'avg exp scaled\n between genes')

ggsave(file_out3,plot = p3,width = 14,height = 4)

# add other classic endothelial markers -----------------------------------
# chosen among the classic ones for having a high scaled expression in these samples
# the z-score is recomputed because the gene set changes
endo_extra <- c("ENG","MCAM","KDR","ROBO4","ESAM","CLEC14A","TIE1")

marker_gene_panel4 <- marker_gene_panel
marker_gene_panel4$ENDOTHELIAL <- c(marker_gene_panel4$ENDOTHELIAL,endo_extra)

shortlist_features_df4 <- enframe(marker_gene_panel4,name = "cat",value = "gene") %>%
  unnest(gene) %>%
  mutate(cat = factor(cat,levels = names(marker_gene_panel4)))

df_plot4 <- crossing(gene = shortlist_features_df4$gene,
                     sample_id = colnames(exp_norm)) %>%
  left_join(exp_norm_long,by = c("gene","sample_id")) %>%
  mutate(norm_exp = replace_na(norm_exp,0)) %>%
  group_by(sample_id) %>%
  mutate(norm_exp.scaled = scale(norm_exp)[,1]) %>%
  ungroup() %>%
  left_join(shortlist_features_df4,by = "gene")

# same genes removed as in the previous version
p4 <- ggplot(df_plot4 %>%
               filter(!gene %in% c("CNP","CLDN5")),aes(x = gene,y = sample_id)) +
  geom_tile(aes(fill = norm_exp.scaled), width = 0.95, height = 0.95, linewidth = 0.2, color = "white") +
  facet_grid(~cat,scales = "free",space = "free") +
  theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1,angle = 90),
        strip.text.x = element_text(angle = 0)) +
  scale_fill_gradientn(colours = viridis::turbo(20), limits = c(-0.5,1), oob = scales::squish,
                       name = 'avg exp scaled\n between genes')

ggsave(file.path(dir_out,"209_heatmap_scale_between_genes_bulk_04.pdf"),plot = p4,width = 16,height = 4)
