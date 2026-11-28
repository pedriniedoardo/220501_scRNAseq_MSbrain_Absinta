# AIM ---------------------------------------------------------------------
# Task for the rebuttal of the paper from Aletta
# extension of R_analysis/scr/custom/05_Aletta_rebuttal_correlation.R (FTH1/GPNMB) and 05_Aletta_rebuttal_correlation02.R (FTL/GPNMB):
# correlate ALL the genes in the dataset with the GOIs across MG cells, pooling all samples regardless of source (disease, pathology, patient).
# Expression is averaged per sample, correlated with Spearman, tested for significance (BH-adjusted across all the genes tested), and the significant genes are summarized as a table, a scatter plot and a heatmap.
# run from the root of the analysis_R45_pixi project

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

# settings ----------------------------------------------------------------
# one element per original script
list_GOI <- list(c("FTH1","GPNMB"),
                 c("FTL","GPNMB"))

# number of genes labelled in the scatter (per GOI and direction)
n_label <- 15
# number of genes shown in the heatmap (per GOI, ranked by absolute rho among the significant ones)
n_heatmap <- 40

out_image <- "../../out/image/analysis_R45_pixi/00_correlation_allGenes"
out_table <- "../../out/table/analysis_R45_pixi/00_correlation_allGenes"

# read in the dataset -----------------------------------------------------
# read in the full dataset from WM MG only (Martina's Nature dataset)
data.combined <- readRDS("../../data/all20_immune.rds") %>%
  UpdateSeuratObject()
DimPlot(data.combined,label = T)

# wrangling ---------------------------------------------------------------
# Aletta is interested in only the MG subset, therefore remove the clusters that are not MG
data.combined$is_MG <- !(data.combined$seurat_clusters %in% c(10,9,7,4))
data.combined_filter <- subset(data.combined, subset = is_MG == T)
DimPlot(data.combined_filter,label = T)

# aggregate the expression for all the genes per sample
data.combined_filter$group <- paste0(data.combined_filter$sample,"|",
                                     data.combined_filter$disease,"|",
                                     data.combined_filter$pathology,"|",
                                     data.combined_filter$patient,"|")

DefaultAssay(data.combined_filter) <- "RNA"
average_RNA <- AverageExpression(data.combined_filter,assays = "RNA",group.by = "group") %>%
  .$RNA %>%
  as.matrix()

# save also how many cells are contribution to the average
df_group_n <- data.combined_filter@meta.data %>%
  group_by(group) %>%
  summarise(n = n())
write_tsv(df_group_n,file.path(out_table,"00_group_cellCounts.tsv"))

# remove potentailly problematic genes: same filter as the original scripts, keep the genes detected in at least one sample
average_RNA_filter <- average_RNA[rowMeans(average_RNA) > 0,]
# a gene with the same value in all the samples has no defined correlation
average_RNA_filter <- average_RNA_filter[apply(average_RNA_filter,1,function(x) length(unique(x)) > 1),]

message("samples: ",ncol(average_RNA_filter),"; genes retained: ",nrow(average_RNA_filter)," of ",nrow(average_RNA))

# number of samples in which each gene is detected, useful to judge the sparse genes
df_detect <- tibble(Gene = rownames(average_RNA_filter),
                    n_samples_detected = rowSums(average_RNA_filter > 0))

# save the pseudobulk matrix
average_RNA_filter %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  write_tsv(file.path(out_table,"00_pseudobulk_average_allGenes.tsv.gz"))

# analysis per pair of GOI ------------------------------------------------
# the results are named after the pair
# GOI <- list_GOI[[1]]
list_res <- list_GOI %>%
  purrr::set_names(purrr::map_chr(.,paste,collapse = "_")) %>%
  purrr::map(function(GOI){
  pair_tag <- paste(GOI,collapse = "_")
  stopifnot(all(GOI %in% rownames(average_RNA_filter)))

  # significance testing --------------------------------------------------
  # test each gene against each GOI (Spearman rho + p-value), then FDR-correct across all the genes, separately per GOI
  # as in the original scripts, both the GOI of the pair are excluded from the tested genes
  test_genes <- setdiff(rownames(average_RNA_filter),GOI)
  
  # goi <- GOI[1]
  df_pval <- purrr::map_dfr(GOI,function(goi){
    y <- average_RNA_filter[goi,]
    purrr::map_dfr(test_genes,function(gene){
      test <- suppressWarnings(
        # exact = FALSE (t approximation): differently from the original scripts, since the default approximation returns p = 0
        # for some strong correlations at this sample size, which is not reliable when correcting across all the genes
        cor.test(average_RNA_filter[gene,],y,method = "spearman",exact = FALSE)
      )
      tibble(Gene = gene,
             target = goi,
             rho = unname(test$estimate),
             pvalue = test$p.value)
    })
  }) %>%
    group_by(target) %>%
    mutate(padj = p.adjust(pvalue,method = "BH")) %>%
    ungroup() %>%
    left_join(df_detect,by = "Gene")

  # save the full stats table for reporting
  df_pval %>%
    arrange(target,padj,desc(abs(rho))) %>%
    write_tsv(file.path(out_table,paste0("00_stats_allGenes_",pair_tag,".tsv")))

  # wrangle to wide format (rho/padj per GOI), one row per gene
  # keep only the genes significant for at least one of the two GOI
  df_wide <- df_pval %>%
    pivot_wider(id_cols = c(Gene,n_samples_detected),names_from = target,values_from = c(rho,pvalue,padj)) %>%
    mutate(sig = case_when(
      .data[[paste0("padj_",GOI[1])]] < 0.05 & .data[[paste0("padj_",GOI[2])]] < 0.05 ~ "both",
      .data[[paste0("padj_",GOI[1])]] < 0.05 ~ paste(GOI[1],"only"),
      .data[[paste0("padj_",GOI[2])]] < 0.05 ~ paste(GOI[2],"only"),
      TRUE ~ "ns"
    ))
    # filter(sig != "ns")

  write_tsv(df_wide,file.path(out_table,paste0("00_stats_significant_wide_",pair_tag,".tsv")))
  print(count(df_wide,sig))

  # scatter plot ----------------------------------------------------------
  # rho columns for the two GOI, GOI[2] on x and GOI[1] on y as in the original scripts
  df_scatter <- df_wide %>%
    mutate(x = .data[[paste0("rho_",GOI[2])]],
           y = .data[[paste0("rho_",GOI[1])]])

  # genes to label: for each GOI, the top significant genes by positive and negative rho
  df_label <- df_pval %>%
    filter(padj < 0.05) %>%
    group_by(target,direction = sign(rho)) %>%
    slice_max(abs(rho),n = n_label,with_ties = FALSE) %>%
    ungroup() %>%
    distinct(Gene) %>%
    inner_join(df_scatter,by = "Gene")

  # all the genes, coloured by the GOI they are significant for; the ns genes are faded in the background
  sig_levels <- c("both",paste(GOI[1],"only"),paste(GOI[2],"only"),"ns")

  # plot the ns genes first, so that they do not cover the significant ones
  p_scatter <- ggplot(arrange(df_scatter,sig != "ns"),aes(x = x,y = y)) +
    geom_hline(yintercept = 0,linetype = "dashed") +
    geom_vline(xintercept = 0,linetype = "dashed") +
    geom_point(aes(col = sig,alpha = sig),size = 1) +
    ggrepel::geom_text_repel(data = df_label,aes(label = Gene),bg.r = 0.15,bg.color = "white",size = 2.5,max.overlaps = Inf) +
    scale_color_manual(values = setNames(c("firebrick","darkorange","steelblue","grey60"),sig_levels)) +
    scale_alpha_manual(values = setNames(c(0.8,0.8,0.8,0.1),sig_levels)) +
    coord_fixed(xlim = c(-1,1),ylim = c(-1,1)) +
    theme_minimal() +
    labs(x = paste("rho vs",GOI[2]),y = paste("rho vs",GOI[1]),col = "padj < 0.05",alpha = "padj < 0.05",
         title = paste(GOI[1],"vs",GOI[2],"correlation across all the genes"),
         subtitle = "Spearman rho (pseudobulk per sample, MG cells, all sources pooled)\nBH across all tested genes")

  ggsave(plot = p_scatter,filename = file.path(out_image,paste0("00_scatter_allGenes_",pair_tag,".pdf")),width = 10,height = 8)

  # heatmap of the top correlated genes -----------------------------------
  top_genes <- df_pval %>%
    filter(padj < 0.05) %>%
    group_by(target) %>%
    slice_max(abs(rho),n = n_heatmap,with_ties = FALSE) %>%
    pull(Gene) %>%
    unique()

  if(length(top_genes) == 0){
    message("no significant genes for ",pair_tag,", heatmap skipped")
    return(list(stats = df_pval,wide = df_wide,scatter = p_scatter,heatmap = NULL))
  }

  heatmap_genes <- c(GOI,top_genes)
  corr_mat <- cor(t(average_RNA_filter[heatmap_genes,]),method = "spearman")

  # highlight the two GOI labels in red
  label_col <- ifelse(rownames(corr_mat) %in% GOI,"red","black")

  ht <- Heatmap(corr_mat,
                name = "Spearman rho",
                row_names_gp = gpar(col = label_col,fontsize = 7),
                column_names_gp = gpar(col = label_col,fontsize = 7))

  pdf(file.path(out_image,paste0("00_heatmap_topGenes_",pair_tag,".pdf")),width = 17,height = 14)
  draw(ht)
  dev.off()

  list(stats = df_pval,wide = df_wide,scatter = p_scatter,heatmap = ht)
})
