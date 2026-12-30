# AIM ---------------------------------------------------------------------
# using the immune (IMM) subset of Absinta 2021:
# 1. keep only the cells from the samples s2, s6, s9, s11, s13 (LUT_WM_Nature2021_BRL.csv)
# 2. run the single cell level DGE BRL vs non-BRL (s2, s6 = BRL; s9, s11, s13 = non-BRL)
# 3. save the table and a volcano plot
# 4. run a simple ORA (EnrichR) on the up/down genes and a simple GSEA (fgsea) on the genes ranked by signed -log10 p value (sign of the logFC)

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(ggrepel)
library(enrichR)
library(fgsea)
library(msigdbr)
library(scales)
library(patchwork)
library(presto)

out_image <- "../../out/image/analysis_R45_pixi/00_DGE_BRL"
out_table <- "../../out/table/analysis_R45_pixi/00_DGE_BRL"

# |avg_log2FC| cutoff shared by the volcano plot and the ORA gene lists
lfc_cut <- 0.5
dir.create(out_image, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table, recursive = TRUE, showWarnings = FALSE)

# read in the datasets ----------------------------------------------------
data.Absinta <- readRDS("../../data/all20_immune.rds") %>%
  UpdateSeuratObject()

# LUT with the BRL classification (sample_seurat matches the "sample" metadata column)
LUT <- read_csv("../../data/LUT_WM_Nature2021_BRL.csv") %>%
  mutate(sample_seurat = as.character(sample_seurat))

DimPlot(data.Absinta)

# wrangling ---------------------------------------------------------------
# add the class to the metadata
meta_class <- data.Absinta@meta.data %>%
  rownames_to_column("barcode") %>%
  left_join(LUT, by = c("sample" = "sample_seurat")) %>%
  column_to_rownames("barcode")

data.Absinta <- AddMetaData(data.Absinta, metadata = meta_class[, c("sample_id", "class")])

# confirm the sample rapresentation
data.Absinta@meta.data %>%
  group_by(sample,sample_id,class) %>%
  summarise(n = n())

# subset to the samples in the LUT
data.sub <- subset(data.Absinta, subset = !is.na(class))
data.sub$class <- factor(data.sub$class, levels = c("non-BRL", "BRL"))

# number of cells per sample and class
table(data.sub$sample_id, data.sub$class)

# DGE ---------------------------------------------------------------------
DefaultAssay(data.sub) <- "RNA"
Idents(data.sub) <- "class"

# single cell level Wilcoxon test, BRL vs non-BRL (positive logFC = higher in BRL)
df_dge <- FindMarkers(data.sub,
                      ident.1 = "BRL",
                      ident.2 = "non-BRL",
                      # test.use = "wilcox",
                      logfc.threshold = 0,
                      min.pct = 0.1) %>%
  rownames_to_column("gene") %>%
  arrange(p_val_adj)

df_dge %>%
  write_tsv(file = file.path(out_table, "00_DGE_BRL_vs_nonBRL_IMM_Absinta2021.tsv"))

# plot --------------------------------------------------------------------
df_plot <- df_dge %>%
  mutate(sig = case_when(p_val_adj < 0.05 & avg_log2FC > lfc_cut ~ "up BRL",
                         p_val_adj < 0.05 & avg_log2FC < -lfc_cut ~ "up non-BRL",
                         T ~ "ns"),
         log10padj = -log10(p_val_adj + 1e-300))

p1 <- df_plot %>%
  ggplot(aes(x = avg_log2FC, y = log10padj, color = sig)) +
  geom_point(size = 0.8) +
  geom_text_repel(data = df_plot %>% filter(sig != "ns") %>% slice_max(log10padj, n = 20, with_ties = FALSE),
                  aes(label = gene), color = "black", size = 3, max.overlaps = Inf) +
  scale_color_manual(values = c("up BRL" = "red", "up non-BRL" = "blue", "ns" = "grey70")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "avg_log2FC (BRL vs non-BRL)", y = "-log10(adj p value)", color = NULL) +
  theme_bw() +
  theme(strip.background = element_blank())

ggsave(file.path(out_image, "00_volcano_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p1, width = 6, height = 5)

# ORA (EnrichR) -----------------------------------------------------------
# NOTE: exploratory analysis, based on the single cell level DGE. enrichr() is run without a custom background,
# so the reference is genome wide rather than the genes tested in the DGE: the p values are likely optimistic
dbs_db <- c("KEGG_2026","MSigDB_Hallmark_2020","Reactome_Pathways_2024")

list_genes <- list(
  UP = df_dge %>% filter(p_val_adj < 0.05 & avg_log2FC > lfc_cut) %>% pull(gene),
  DOWN = df_dge %>% filter(p_val_adj < 0.05 & avg_log2FC < -lfc_cut) %>% pull(gene)
)

list_enrichr <- lapply(list_genes, function(genes){
  out_enrich <- enrichr(genes, dbs_db)

  # filter out the annotations without an output
  filter_out <- lapply(out_enrich, function(x){dim(x)[1]}) %>%
    unlist()

  out_enrich[filter_out > 0] %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "direction")

list_enrichr %>%
  write_tsv(file.path(out_table, "00_enrichR_BRL_vs_nonBRL_IMM_Absinta2021.tsv"))

# top 10 terms per database and direction
p2 <- list_enrichr %>%
  group_by(direction, annotation) %>%
  arrange(P.value) %>%
  dplyr::slice(1:10) %>%
  ungroup() %>%
  mutate(Term = str_sub(Term, start = 1, end = 30)) %>%
  mutate(Term = fct_reorder(Term, Combined.Score, .desc = F)) %>%
  ggplot(aes(y = Term, x = Combined.Score, size = Odds.Ratio, col = Adjusted.P.value)) +
  geom_point() +
  facet_wrap(annotation ~ direction, scales = "free",ncol = 2) +
  theme_bw() +
  scale_color_gradientn(colors = c("red", "blue"),
                        values = rescale(c(0, 1)),
                        limits = c(0, 0.2)) +
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))

ggsave(file.path(out_image, "00_enrichR_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p2, width = 14, height = 14)

# focus on some specific terms
list_enrichr %>%
  filter(str_detect(Term,pattern = "FERROPTOSIS|Interferon Gamma Response"))

# plot the DEGs genes belonging to the term of interest
test01b <- list_enrichr %>%
  tibble() %>%
  filter((Term %in% c("FERROPTOSIS") & direction == "DOWN")|
           (Term %in% c("Interferon Gamma Response") & direction == "UP")) %>%
  separate_rows(Genes, sep = ";")

list_GOI <- test01b %>%
  split(f = .$Term) %>%
  map(function(x){
    x %>%
      pull(Genes)
  })

# plot the GOI
# DotPlot(data.sub,features = list_GOI)

# same plot, one row per sample and no scaling: the color is log1p of the mean expression
test <- DotPlot(data.sub, features = list_GOI, group.by = "sample_id", scale = FALSE)$data %>%
  group_by(features.plot) %>%
  mutate(z_scale = scale(avg.exp)[,1]) %>%
  ungroup() %>%
  left_join(distinct(LUT, sample_id, class), by = c("id" = "sample_id")) %>%
  mutate(class = factor(class, levels = c("non-BRL", "BRL")))

# full ggplot version: color is the z score (across samples) of the average expression per sample
p4 <- test %>%
  ggplot(aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, col = z_scale)) +
  scale_size(range = c(0, 6)) +
  facet_grid(class ~ feature.groups, scales = "free", space = "free") +
  cowplot::theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1, vjust = 0.5, angle = 90),
        strip.text.y = element_text(angle = 0)) +
  scale_color_gradientn("z-score",
                        colours = c("blue", "white", "red"),
                        values  = rescale(c(-1.5, 0, 1.5)),
                        oob     = scales::squish,
                        limits  = c(-1.5, 1.5),breaks = breaks_pretty(n = 3)) +
  labs(x = "Marker Genes", y = "sample", col = "z-score", size = "% expressed")

ggsave(file.path(out_image, "00_dotplot_GOI_persample_zscore_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p4, width = 4 + 0.25 * nrow(distinct(test, features.plot)), height = 4)

# custom signature plots
gene_sets_custom <- list(
  `Foamy microglia` = c("TREM2", "GPNMB", "CD68", "C3", "C1QB", "ABCA1", "MAFB", "LPL"),
  `IFNg response` = c("JAK2", "IL10RA", "CD86", "PELI1", "PARP14", "LCP2"),
  `B cell signaling` = c("SYK", "BTK", "PIK3R1", "CD81", "VAV1"),
  `Iron-handling` = c("HMOX1", "SLC40A1", "FTH1","FTL", "HAMP", "CD163"),
  Hypoxia = c("VEGFA", "HIF1A", "TSPO", "HSPA8")
)

# rownames(data.sub) %>% str_subset(pattern = "LPC2|SIK")

test2 <- DotPlot(data.sub, features = gene_sets_custom, group.by = "sample_id", scale = FALSE)$data %>%
  group_by(features.plot) %>%
  mutate(z_scale = scale(avg.exp)[,1]) %>%
  ungroup() %>%
  left_join(distinct(LUT, sample_id, class), by = c("id" = "sample_id")) %>%
  mutate(class = factor(class, levels = c("non-BRL", "BRL")))

# full ggplot version: color is the z score (across samples) of the average expression per sample
p5 <- test2 %>%
  ggplot(aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, col = z_scale)) +
  scale_size(range = c(0, 6)) +
  facet_grid(class ~ feature.groups, scales = "free", space = "free") +
  cowplot::theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1, vjust = 0.5, angle = 90),
        strip.text.y = element_text(angle = 0)) +
  scale_color_gradientn("z-score",
                        colours = c("blue", "white", "red"),
                        values  = rescale(c(-1.5, 0, 1.5)),
                        oob     = scales::squish,
                        limits  = c(-1.5, 1.5),breaks = breaks_pretty(n = 3)) +
  labs(x = "Marker Genes", y = "sample", col = "z-score", size = "% expressed")

ggsave(file.path(out_image, "00_dotplot_customGOI_persample_zscore_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p5, width = 4 + 0.25 * nrow(distinct(test2, features.plot)), height = 4)

# check the goi in the list
df_plot %>%
  filter(gene %in% c(gene_sets_custom %>% unlist()))

# GSEA (fgsea) ------------------------------------------------------------
# rank the genes by the signed -log10 p value (positive = higher in BRL)
df_rank <- df_dge %>%
  mutate(negative_log10pvalue = -log10(p_val)) %>%
  # change the inf (p value underflow) to a big number
  mutate(negative_log10pvalue = ifelse(is.infinite(negative_log10pvalue), 1000, negative_log10pvalue)) %>%
  mutate(signed_rank_stats = sign(avg_log2FC) * negative_log10pvalue)

ranks <- setNames(df_rank$signed_rank_stats, df_rank$gene)

# check all the annotation
msigdbr::msigdbr_collections()

# define the annotations to test
list_annotation <- tibble(annotation = c("KEGG_MEDICUS", "CP", "REACTOME", "GOBP"),
                          collection = c("C2", "C2", "C2", "C5"),
                          subcollection = c("CP:KEGG_MEDICUS", "CP", "CP:REACTOME", "GO:BP")) %>%
  split(f = .$annotation)

list_gene_sets_01 <- lapply(list_annotation, function(x){
  msigdbr(species = "Homo sapiens", collection = x$collection, subcollection = x$subcollection)
})

list_gene_sets_02 <- list("HALLMARK" = msigdbr(species = "Homo sapiens", collection = "H"))

list_gene_sets <- c(list_gene_sets_01, list_gene_sets_02)

# format in order to be accepted by GSEA
list_pathways <- lapply(list_gene_sets, function(x){
  split(x = x$gene_symbol, f = x$gs_name)
})

# loop the process in the pathway list
list_GSEA <- pmap(list(names(list_pathways), list_pathways), function(name_anno, pathways){
  # track the progress
  print(name_anno)

  # add a seed to fix the GSEA result
  set.seed(123)

  df_tables_GSEA_all <- fgsea(pathways, ranks, minSize = 10, maxSize = 500) %>%
    # the leadingEdge column is a list, collapse it to save the table
    mutate(leadingEdge = unlist(lapply(leadingEdge, function(x){paste0(x, collapse = "|")}))) %>%
    arrange(padj, -abs(NES)) %>%
    mutate(annotation = name_anno)

  # save the whole table
  df_tables_GSEA_all %>%
    write_tsv(file.path(out_table, paste0("00_GSEA_", name_anno, "_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.tsv")))

  # collapse the redundant pathways
  collapsedPathways <- collapsePathways(df_tables_GSEA_all, pathways, ranks)

  df_tables_GSEA_all_non_redundant <- df_tables_GSEA_all %>%
    filter(pathway %in% collapsedPathways$mainPathways) %>%
    arrange(padj, -abs(NES))

  df_tables_GSEA_all_non_redundant %>%
    write_tsv(file.path(out_table, paste0("00_GSEA_", name_anno, "_nonredundant_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.tsv")))

  # volcano like plot of the non redundant terms
  p_nr <- df_tables_GSEA_all_non_redundant %>%
    # shorten the label of the pathway
    mutate(pathway2 = str_remove(pathway, pattern = paste0(name_anno, "_")) %>%
             str_sub(start = 1, end = 35)) %>%
    ggplot(aes(y = -log(padj), x = NES, label = pathway2)) +
    geom_point(aes(size = size), alpha = 0.2) +
    theme_bw() +
    theme(strip.background = element_blank()) +
    geom_text_repel(size = 2, box.padding = 0.5, segment.alpha = 0.6, max.overlaps = 10) +
    geom_hline(yintercept = -log(0.05), col = "gray", linetype = "dashed") +
    ggtitle(paste0("GSEA ", name_anno, " non redundant (positive NES = higher in BRL)"))

  ggsave(file.path(out_image, paste0("00_GSEA_", name_anno, "_nonredundant_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.pdf")),
         plot = p_nr, width = 8, height = 7)

  return(df_tables_GSEA_all)
})

# merge all the annotations in one table
list_GSEA %>%
  bind_rows() %>%
  write_tsv(file.path(out_table, "00_GSEA_all_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.tsv"))

# top 10 terms per annotation by |NES|
list_plot <- lapply(list_GSEA, function(df){
  anno <- unique(df$annotation)

  df %>%
    slice_max(abs(NES), n = 10, with_ties = FALSE) %>%
    mutate(Term = str_remove_all(pathway, pattern = paste0(anno, "_")) %>% str_sub(start = 1, end = 50)) %>%
    mutate(Term = fct_reorder(Term, NES, .desc = F)) %>%
    mutate(direction = factor(sign(NES), levels = c(1, -1), labels = c("up BRL", "up non-BRL"))) %>%
    ggplot(aes(x = NES, y = Term)) +
    geom_point(aes(size = -log(padj), col = direction)) +
    theme_bw() +
    geom_vline(xintercept = 0, col = "gray", linetype = "dashed") +
    scale_color_manual(values = c("up BRL" = "red", "up non-BRL" = "blue")) +
    ggtitle(paste0("GSEA ", anno, " signed NegLogPval ranking"))
})

wrap_plots(list_plot, nrow = 1)
ggsave(file.path(out_image, "00_GSEA_top10_all_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       width = 40, height = 6)

# plot GOI for GSEA -------------------------------------------------------
# plot the leading edge genes of the terms of interest (NES > 0 = higher in BRL)
test02b <- list_GSEA %>%
  bind_rows() %>%
  filter(pathway %in% c("GOBP_FERROPTOSIS", "HALLMARK_INTERFERON_GAMMA_RESPONSE","SIG_BCR_SIGNALING_PATHWAY")) %>%
  # add the statistics to the facet label
  mutate(Term = paste0(str_remove(pathway, "^(GOBP|HALLMARK|SIG)_") %>% str_replace("INTERFERON_GAMMA_RESPONSE", "IFNG_RESPONSE"), "\nNES = ", round(NES, 2), "\npadj = ", signif(padj, 2))) %>%
  separate_rows(leadingEdge, sep = "\\|")

list_GOI_GSEA <- split(test02b$leadingEdge, test02b$Term)

test_GSEA <- DotPlot(data.sub, features = list_GOI_GSEA, group.by = "sample_id", scale = FALSE)$data %>%
  group_by(features.plot) %>%
  mutate(z_scale = scale(avg.exp)[,1]) %>%
  ungroup() %>%
  left_join(distinct(LUT, sample_id, class), by = c("id" = "sample_id")) %>%
  mutate(class = factor(class, levels = c("non-BRL", "BRL")))

p6 <- test_GSEA %>%
  ggplot(aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, col = z_scale)) +
  scale_size(range = c(0, 6)) +
  facet_grid(class ~ feature.groups, scales = "free", space = "free") +
  cowplot::theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(hjust = 1, vjust = 0.5, angle = 90),
        strip.text.y = element_text(angle = 0)) +
  scale_color_gradientn("z-score",
                        colours = c("blue", "white", "red"),
                        values  = rescale(c(-1.5, 0, 1.5)),
                        oob     = scales::squish,
                        limits  = c(-1.5, 1.5), breaks = breaks_pretty(n = 3)) +
  labs(x = "Leading edge genes", y = "sample", size = "% expressed")

ggsave(file.path(out_image, "00_dotplot_leadingEdge_GSEA_persample_zscore_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p6, width = 4 + 0.25 * nrow(distinct(test_GSEA, features.plot)), height = 4)

# NES (GSEA) vs Combined.Score (ORA) --------------------------------------
# run the GSEA on the same Enrichr libraries used for the ORA, so term names and gene sets are identical
dbs_cor <- c("KEGG_2026", "MSigDB_Hallmark_2020", "Reactome_Pathways_2024")

df_GSEA_enrichr <- lapply(setNames(dbs_cor, dbs_cor), function(db){
  pathways <- gmtPathways(paste0("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=", db))

  set.seed(123)
  fgsea(pathways, ranks, minSize = 10, maxSize = 500) %>%
    mutate(leadingEdge = unlist(lapply(leadingEdge, function(x){paste0(x, collapse = "|")})))
}) %>%
  bind_rows(.id = "annotation")

df_GSEA_enrichr %>%
  write_tsv(file.path(out_table, "00_GSEA_enrichrLibraries_rankSigLogPval_BRL_vs_nonBRL_IMM_Absinta2021.tsv"))

# the Combined.Score is unsigned: give it a sign based on the direction (positive = higher in BRL)
# a term can be found in both UP and DOWN, keep the direction with the lowest p value
df_ORA_signed <- list_enrichr %>%
  group_by(annotation, Term) %>%
  slice_min(P.value, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(signed_score = ifelse(direction == "UP", 1, -1) * Combined.Score)

df_cor <- df_GSEA_enrichr %>%
  inner_join(df_ORA_signed, by = c("annotation", "pathway" = "Term")) %>%
  mutate(significant = case_when(padj < 0.05 & Adjusted.P.value < 0.05 ~ "both",
                                 padj < 0.05 ~ "GSEA only",
                                 Adjusted.P.value < 0.05 ~ "ORA only",
                                 T ~ "none"),
         # compress the long tail of the Combined.Score keeping the sign
         signed_log_score = sign(signed_score) * log10(abs(signed_score) + 1))

df_cor %>%
  write_tsv(file.path(out_table, "00_GSEA_vs_ORA_BRL_vs_nonBRL_IMM_Absinta2021.tsv"))

df_cor %>%
  filter(annotation == "MSigDB_Hallmark_2020") %>%
  filter(significant == "ORA only") %>%
  select(pathway,NES,padj,leadingEdge,Combined.Score,signed_score,significant,Adjusted.P.value,signed_log_score,Genes) %>%
  filter(pathway == "Protein Secretion")

df_stat <- df_cor %>%
  group_by(annotation) %>%
  summarise(rho = cor(NES, signed_score, method = "spearman"), n = n()) %>%
  mutate(label = paste0("Spearman rho = ", round(rho, 2), "\nn = ", n))

p7 <- df_cor %>%
  ggplot(aes(x = NES, y = signed_log_score)) +
  geom_hline(yintercept = 0, col = "gray", linetype = "dashed") +
  geom_vline(xintercept = 0, col = "gray", linetype = "dashed") +
  geom_point(aes(col = significant), alpha = 0.6) +
  geom_text_repel(data = df_cor %>% group_by(annotation) %>% slice_max(abs(signed_log_score), n = 8),
                  aes(label = str_sub(pathway, 1, 30)), size = 2.5, max.overlaps = Inf, seed = 123) +
  geom_text(data = df_stat, aes(x = -Inf, y = Inf, label = label), hjust = -0.1, vjust = 1.2, size = 3) +
  facet_wrap(~ annotation) +
  scale_color_manual(values = c("both" = "red", "GSEA only" = "orange", "ORA only" = "blue", "none" = "grey70")) +
  theme_bw() +
  theme(strip.background = element_blank()) +
  labs(x = "GSEA NES (positive = higher in BRL)", y = "ORA signed log10(Combined.Score + 1)", col = "adj p < 0.05")

ggsave(file.path(out_image, "00_scatter_GSEA_NES_vs_ORA_CombinedScore_BRL_vs_nonBRL_IMM_Absinta2021.pdf"),
       plot = p7, width = 14, height = 5)
