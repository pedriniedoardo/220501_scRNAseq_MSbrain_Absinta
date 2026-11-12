# AIM ---------------------------------------------------------------------
# proportion of TSPO positive cells per IMM subcluster annotation, in both datasets
# positive = TSPO normalised expression (RNA data slot) > 0, same definition as the TSPO pos vs neg DGE
# - Absinta 2021 (all20_immune.rds): seurat_clusters is the subcluster breakdown (martina knows the annotation of each number)
# - MSbrain: custom annotation cluster_martina from the MG subcluster object

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(Nebulosa)

out_image <- "../../out/image/analysis_R45_pixi/00_TSPO"
out_table <- "../../out/table/analysis_R45_pixi/00_TSPO"

GOI <- "TSPO"

# read in the datasets ----------------------------------------------------
data.Absinta <- readRDS("../../data/all20_immune.rds") %>%
  UpdateSeuratObject()
data.MSbrain <- readRDS("../../out/object/129_MG_subcluster_HarmonySample_martinaCluster.rds")

# confirm the identity of the dataset
DimPlot(data.Absinta,reduction = "umap",label = T,group.by = "seurat_clusters")
DimPlot(data.MSbrain,reduction = "umap",label = T,group.by = "cluster_martina")

# confirm the density plot added to the paper
DimPlot(data.Absinta,reduction = "umap",label = T,group.by = "seurat_clusters") | (plot_density(data.Absinta, GOI, reduction = "umap") & scale_color_gradientn(colors = c("blue", "white", "red")))
DimPlot(data.MSbrain,reduction = "umap",label = T,group.by = "cluster_martina") | (plot_density(data.MSbrain, GOI, reduction = "umap") & scale_color_gradientn(colors = c("blue", "white", "red")))


# helper ------------------------------------------------------------------
get_prop_TSPO_pos <- function(sobj,cluster_var,dataset_id){
  DefaultAssay(sobj) <- "RNA"
  FetchData(sobj,vars = c(GOI,cluster_var),layer = "data") %>%
    rename(subcluster = all_of(cluster_var),exp = all_of(GOI)) %>%
    mutate(subcluster = as.character(subcluster),
           TSPO_cat = case_when(exp > 0~"pos",
                                T~"neg")) %>%
    group_by(subcluster) %>%
    summarise(n_cells = n(),
              n_pos = sum(TSPO_cat == "pos"),
              n_neg = sum(TSPO_cat == "neg"),
              prop_pos = n_pos/n_cells,
              .groups = "drop") %>%
    mutate(dataset = dataset_id,.before = 1)
}

df_prop_TSPO <- bind_rows(
  get_prop_TSPO_pos(data.Absinta,"seurat_clusters","Absinta2021"),
  get_prop_TSPO_pos(data.MSbrain,"cluster_martina","MSbrain")
) %>%
  # numeric order for the Absinta clusters, alphabetical for MSbrain
  arrange(dataset,suppressWarnings(as.numeric(subcluster)),subcluster)

print(df_prop_TSPO %>% arrange(dataset,desc(prop_pos)),n = 100)

df_prop_TSPO %>%
  write_tsv(paste0(out_table,"/00_prop_TSPO_pos_IMM_subcluster_Absinta2021_MSbrain.tsv"))

# plot --------------------------------------------------------------------
p_prop <- df_prop_TSPO %>%
  arrange(dataset,desc(prop_pos)) %>%
  mutate(subcluster = fct_inorder(subcluster)) %>%
  ggplot(aes(x = subcluster,y = prop_pos)) +
  geom_col() +
  geom_text(aes(label = n_cells),vjust = -0.3,size = 2.5) +
  facet_wrap(~dataset,scales = "free_x") +
  scale_y_continuous(limits = c(0,1),expand = expansion(mult = c(0,0.05))) +
  labs(x = "IMM subcluster",y = "proportion TSPO positive cells") +
  theme_bw() +
  theme(axis.text.x = element_text(hjust = 1,angle = 90),
        strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))
ggsave(paste0(out_image,"/00_prop_TSPO_pos_IMM_subcluster_Absinta2021_MSbrain.pdf"),plot = p_prop,width = 10,height = 4)


# subset in the full dataset only the one from Absinta 2021 ---------------
# sample LUT 
dataset_to_sample <- c(
  "s2"  = "1",
  "s6"  = "2",
  "s9"  = "3",
  "s11" = "4",
  "s13" = "5",
  "s14" = "6",
  "s1"  = "7",
  "s3"  = "8",
  "s5"  = "9",
  "s7"  = "10",
  "s10" = "11",
  "s15" = "12",
  "s4"  = "13",
  "s8"  = "14",
  "s17" = "15",
  "s18" = "16",
  "s19" = "17",
  "s20" = "18",
  "s22" = "19",
  "s23" = "20") %>%
  data.frame(sample = .) %>%
  rownames_to_column("dataset")


df_Abisnta2021 <- data.Absinta@meta.data %>%
  rownames_to_column("barcode_id") %>%
  mutate(barcode = str_remove_all(barcode_id,pattern = "-.*$")) %>%
  mutate(test_cluster_Abisnta2021 = seurat_clusters) %>%
  left_join(dataset_to_sample,by = "sample") %>%
  mutate(barcode_final = paste0(dataset,"|",barcode))

df_MSbrain <- data.MSbrain@meta.data %>%
  rownames_to_column("barcode_id") %>%
  mutate(barcode = str_remove_all(barcode_id,pattern = "^s.*_|-.*$")) %>%
  mutate(barcode_start = str_extract(barcode_id,pattern = "^s.*_")) %>%
  mutate(barcode_end = str_extract(barcode_id,pattern = "-.*$")) %>%
  mutate(barcode_final = paste0(dataset,"|",barcode))

test <- full_join(
  df_MSbrain %>%
    select(barcode_final,dataset),
  df_Abisnta2021 %>%
    select(barcode_final,sample),by = "barcode_final")


df <- df_MSbrain %>%
  left_join(df_Abisnta2021 %>% select(barcode_final,test_cluster_Abisnta2021),by = "barcode_final") %>%
  column_to_rownames("barcode_id")

test_sobj <- AddMetaData(data.MSbrain,metadata = df)
cell_absinta2021 <- test_sobj@meta.data %>%
  filter(!is.na(test_cluster_Abisnta2021)) %>%
  rownames()
# subset only the barcodes that have a cluster from before
test_sobj_subset <- subset(test_sobj,cells = cell_absinta2021)

DimPlot(test_sobj_subset,reduction = "umap",label = T,group.by = "test_cluster_Abisnta2021") | (plot_density(test_sobj_subset, GOI, reduction = "umap") & scale_color_gradientn(colors = c("blue", "white", "red")))
