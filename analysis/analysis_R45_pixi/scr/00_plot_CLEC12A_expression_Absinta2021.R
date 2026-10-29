# AIM ---------------------------------------------------------------------
# explore the expression of CLEC12A in the Absinta 2021 dataset
# this is in the whole dataset

# libraries ---------------------------------------------------------------
library(Seurat)
library(SeuratWrappers)
library(tidyverse)
library(scales)
library(ComplexHeatmap)
library(lemon)
library(finalfit)
library(cowplot)
library(patchwork)
library(Nebulosa)
library(cowplot)
library(scCustomize)
library(presto)

# read in the dataset -----------------------------------------------------
data.combined <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/project_edoardo/220501_scRNAseq_MSbrain_Absinta/data/WM_data/WM_data_Absinta_Nature2021/all20_integrated_clean_metadata.rds") %>%
  UpdateSeuratObject()

# add manual annotation 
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
# add the annotation to the metadata
meta_LUT <- data.combined@meta.data %>%
  rownames_to_column() %>%
  left_join(cluster_annotation_lut,by = c("seurat_clusters" = "cluster_id")) %>%
  select(rowname,cell_type) %>%
  column_to_rownames()

# update the meta
data.combined <- AddMetaData(object = data.combined,metadata = meta_LUT)
# DimPlot(data.combined,label = T,raster = F,group.by = "seurat_clusters",reduction = "curated")
# DimPlot(data.combined,label = F,raster = F,group.by = "cell_type",reduction = "curated")

DimPlot(data.combined,label = T,raster = F,group.by = "seurat_clusters",reduction = "curated") | DimPlot(data.combined,label = F,raster = F,group.by = "cell_type",reduction = "curated")

# str_subset(rownames(data.combined),pattern = "HIF")
# define the gene of interest GOI
# GOI <- c("Irf7","Ddx58")
GOI <- c("CLEC12A","CHIT1")

# output settings: file names are built from the GOI
GOI_tag <- paste(GOI,collapse = "_")
out_image <- "../../out/image/analysis_R45_pixi"
out_table <- "../../out/table/analysis_R45_pixi"

table(data.combined@meta.data$cell_type)

# add a broader cell grouping
# data.combined@meta.data$cell_type2 <- data.combined@meta.data %>% 
#   mutate(cell_type2 = case_when(# according to label transfer cluster 12 and 6 are Bipolar cells
#     cell_type %in% c("BP_0","BP_10","BP_11","BP_13","BP_16","BP_17","BP_5","BP_8","12","6")~"BP",
#     T~cell_type)) %>% 
#   pull(cell_type2)

# generate the table for the plots ----------------------------------------
# get the metadata from the other object
meta <- data.combined@meta.data %>%
  rownames_to_column(var = "barcodes")

# extrac the expression value
df_exp <- FetchData(data.combined, vars = GOI,layer = "data",assay = "RNA") %>% 
  rownames_to_column("barcodes") %>% 
  pivot_longer(names_to = "gene",values_to = "exp",-barcodes) %>% 
  # try to min/max normalize the count varaible per gene in order to rescale the difference in terms of expression
  group_by(gene) %>%
  # threshold of positiveness is based on the distriubtion of the expression of the signal in tihs case
  mutate(exp_min_max = ((exp - min(exp))/(max(exp)-min(exp))),
         exp_cat = case_when(exp > 0~"pos",
                             T~"neg")) %>%
  ungroup() %>%
  mutate(exp_fix = exp + rnorm(nrow(.))/100000)

# get the coordinates
UMAP1_df <- data.combined@reductions$curated@cell.embeddings %>%
  data.frame() %>%
  rownames_to_column(var = "barcodes")

# generate the dataset for mapping the data in the umamp
dim(UMAP1_df)
dim(df_exp)
dim(meta)

df_tot <- purrr::reduce(list(meta,UMAP1_df,df_exp),left_join, by="barcodes")
df_tot_avg_clu <- df_tot %>% group_by(seurat_clusters) %>% dplyr::select(curated_1, curated_2) %>% summarize_all(mean)
df_tot_avg_cell <- df_tot %>% group_by(cell_type) %>% dplyr::select(curated_1, curated_2) %>% summarize_all(mean)

dim(df_tot)

head(data.combined@meta.data)
table(data.combined@meta.data$pathology)
table(data.combined@meta.data$sample)

# plot the average expression per sample use the variable cell tyep per donor as grouping
# data.combined$group <- paste0(data.combined$orig.ident,".",data.combined$cell_type2)
data.combined$group_clu <- paste0(data.combined$pathology,"-clu_",data.combined$seurat_clusters,"-S",data.combined$sample)
data.combined$group_cell <- paste0(data.combined$pathology,"-clu_",data.combined$cell_type,"-S",data.combined$sample)
# data.combined$group2 <- paste0(data.combined$orig.ident,".",data.combined$treat,".",data.combined$cell_type2)
Idents(data.combined) <- "group_cell"
DefaultAssay(data.combined) <- "RNA"

average_GOI <- AverageExpression(data.combined,features = GOI,group.by = c("group_cell"),assays = "RNA",layer = "data")

# plot general UMAP -------------------------------------------------------
# build the plot using both info

p_umap_celltype <- DimPlot(data.combined,reduction = "curated",group.by = "cell_type",repel = T,label = T)
p_umap_clusters <- DimPlot(data.combined,reduction = "curated",group.by = "seurat_clusters",repel = T,label = T)
p_umap_celltype | p_umap_clusters
ggsave(paste0(out_image,"/00_UMAP_celltype_clusters_Absinta2021.pdf"),plot = p_umap_celltype | p_umap_clusters,width = 12,height = 5)


# expression distribution -------------------------------------------------
# 
p_hist <- df_exp %>%
  ggplot(aes(x=exp)) +
  geom_histogram() +
  facet_grid(~gene) +
  theme_bw() +
  scale_x_continuous(transform = "log1p") +
  geom_vline(xintercept = 1,col="red",linetype="dotted")
p_hist
ggsave(paste0(out_image,"/00_histogram_expression_",GOI_tag,"_Absinta2021.pdf"),plot = p_hist,width = 3*length(GOI)+1,height = 3)

# library(scales)
# show_col(c("#4662D7FF","#FABA39FF","#7A0403FF"))

# plotting expression -----------------------------------------------------
# by counts
p_feature <- FeaturePlot_scCustom(data.combined, features = GOI,reduction = "curated")
p_feature
ggsave(paste0(out_image,"/00_FeaturePlot_",GOI_tag,"_Absinta2021.pdf"),plot = p_feature,width = 5*length(GOI),height = 4)

p_feature_split <- FeaturePlot_scCustom(data.combined, features = GOI,split.by = "pathology",reduction = "curated")
p_feature_split
ggsave(paste0(out_image,"/00_FeaturePlot_byPathology_",GOI_tag,"_Absinta2021.pdf"),plot = p_feature_split,width = 4*nlevels(factor(data.combined$pathology)),height = 4*length(GOI))

# try nebulosa option
p_density <- Plot_Density_Custom(data.combined, features = GOI,reduction = "curated")
p_density
ggsave(paste0(out_image,"/00_density_plot_",GOI_tag,"_Absinta2021.pdf"),plot = p_density,width = 4*length(GOI),height = 4)


# plot the category. being 0 or non zero per cell
# add the positiveness categories already computed in df_exp to the metadata
df_cat <- df_exp %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  select(barcodes,gene,exp_cat) %>%
  pivot_wider(names_from = gene,values_from = exp_cat,names_glue = "{gene}_cat") %>%
  column_to_rownames("barcodes")
data.combined <- AddMetaData(data.combined,metadata = df_cat)

p_cat_CLEC12A <- DimPlot_scCustom(data.combined,group.by = "CLEC12A_cat",reduction = "curated",colors_use = c("gray","blue"),order = "pos")
p_cat_CHIT1 <- DimPlot_scCustom(data.combined,group.by = "CHIT1_cat",reduction = "curated",colors_use = c("gray","blue"),order = "pos")
p_cat <- p_cat_CLEC12A | p_cat_CHIT1
p_cat
ggsave(paste0(out_image,"/00_UMAP_posneg_",GOI_tag,"_Absinta2021.pdf"),plot = p_cat,width = 5*length(GOI),height = 4)

# try to depict the average expression there is roughly one sample per condition
df_avg <- average_GOI$RNA %>%
  data.frame() %>%
  rownames_to_column("gene") %>%
  # mutate(gene = GOI) %>% 
  pivot_longer(names_to = "group",values_to = "avg_exp",-gene) %>%
  # filter(!str_detect(group,pattern="doublet|unassigned")) %>% 
  mutate(pathology_class = str_extract(group,pattern = c("a.control|b.NAWM|c.chronic.active|d.chronic.inactive|e.core"))) %>% 
  mutate(donor = str_extract(group,pattern = c("S\\d+"))) %>% 
  mutate(seurat_clusters = str_extract(group,pattern = cluster_annotation_lut$cell_type %>% unique() %>% paste0(collapse = "|"))) %>%
  # there seems to be one outlier sample in the dataset with a very high average experssion
  filter(group != "b_NAWM.clu_1.S20")

# save the pseudobulk average expression per group
write_tsv(df_avg,paste0(out_table,"/00_df_avg_",GOI_tag,"_Absinta2021.tsv"))

# plot the average expresison by cell annotation
p_avg_celltype <- df_avg %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=seurat_clusters,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free")+
  scale_y_continuous(trans = "log1p")
p_avg_celltype
ggsave(paste0(out_image,"/00_boxplot_avgExp_celltype_",GOI_tag,"_Absinta2021.pdf"),plot = p_avg_celltype,width = 4*length(GOI),height = 4)

# do the same as above but split by condition
p_avg_pathology <- df_avg %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=pathology_class,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free") +
  scale_y_continuous(trans = "log1p")
p_avg_pathology
ggsave(paste0(out_image,"/00_boxplot_avgExp_pathology_",GOI_tag,"_Absinta2021.pdf"),plot = p_avg_pathology,width = 4*length(GOI),height = 4)

# rank the seurat_clusters category by the average expression per sample (regardelss of the gene)
rank_cell_id <- df_avg %>%
  group_by(seurat_clusters) %>%
  summarise(avg = mean(avg_exp)) %>%
  arrange(desc(avg)) %>%
  pull(seurat_clusters)

# generate the average estimates per cell annotation per gene
summary_exp_cell_id <- df_avg %>%
  group_by(seurat_clusters, gene) %>%
  summarise(avg = mean(avg_exp)) %>%
  mutate(seurat_clusters = factor(seurat_clusters,levels = rank_cell_id))

# plot splitting by treat full
p_avg_full <- df_avg %>%
  mutate(seurat_clusters = factor(seurat_clusters,levels = rank_cell_id)) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=pathology_class,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1,height = 0),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~seurat_clusters,scales = "free") +
  geom_hline(data = summary_exp_cell_id,aes(yintercept = avg),col="red",linetype = "dashed")
p_avg_full
ggsave(paste0(out_image,"/00_boxplot_avgExp_pathology_by_celltype_full_",GOI_tag,"_Absinta2021.pdf"),plot = p_avg_full,width = 14,height = 3*length(GOI)+1)

# plot splitting by treat
p_avg_split <- df_avg %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=pathology_class,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1,height = 0),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(gene~seurat_clusters,scales = "free",ncol = 7)
p_avg_split
ggsave(paste0(out_image,"/00_boxplot_avgExp_pathology_by_celltype_",GOI_tag,"_Absinta2021.pdf"),plot = p_avg_split,width = 14,height = 3*length(GOI)+1)

# marker clusters -------------------------------------------------------
# check if the GOI are in any fo the maker per cluster
# set the ident to the cluster
Idents(data.combined) <- "cell_type"
# DimPlot(data.combined)
df_markers <- FindAllMarkers(data.combined,min.pct = 0.05,logfc.threshold = 0)

# check the stat for the goi
df_markers %>%
  filter(gene %in% GOI)

df_markers %>%
  filter(gene %in% GOI) %>%
  write_tsv(paste0(out_table,"/00_FindAllMarkers_GOI_",GOI_tag,"_Absinta2021.tsv"))

# the full marker table does not depend on the GOI
df_markers %>%
  write_tsv(paste0(out_table,"/00_FindAllMarkers_celltype_Absinta2021.tsv"))
