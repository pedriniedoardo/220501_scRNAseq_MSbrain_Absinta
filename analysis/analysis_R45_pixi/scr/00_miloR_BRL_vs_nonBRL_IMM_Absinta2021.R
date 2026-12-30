# AIM ---------------------------------------------------------------------
# Differential abundance analysis BRL vs non-BRL with miloR (https://github.com/MarioniLab/miloR) on the immune (IMM) subset of Absinta 2021 (all20_immune.rds).
# Same filtering as 00_DGE_BRL_vs_nonBRL_IMM_Absinta2021.R: only the cells from the samples s2, s6 (BRL) and s9, s11, s13 (non-BRL) of LUT_WM_Nature2021_BRL.csv
# 1. subset the object and recompute the SNN graph on the subset (harmony embedding)
# 2. build the Milo object, define the neighbourhoods and count the cells per neighbourhood and sample
# 3. test the differential abundance with the design ~ class (non-BRL is the reference, positive logFC = enriched in BRL)
# 4. annotate the neighbourhoods with seurat_clusters and plot the DA per cluster
# NOTICE:
# - the graph is recomputed after the subset: the one stored in the full object also links the cells to the neighbours from the excluded samples
# - the graph is binarized (miloR only uses the topology), see https://github.com/MarioniLab/miloR/issues/351#issuecomment-2462720639
# - the SCE is built by hand with the logcounts and the reductions (no as.SingleCellExperiment), to keep the RAM low
# - only 2 BRL vs 3 non-BRL samples, and s13 has very few cells: the test has low power, check the cells per sample and class

# setup -------------------------------------------------------------------
# miloR and scater are not in the renv library yet, install them once
# BiocManager::install(c("miloR", "scater"))
# renv::snapshot()

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(patchwork)
library(miloR)
library(SingleCellExperiment)
# plotUMAP is from scater, not miloR
library(scater)
library(ggbeeswarm)

out_image <- "../../out/image/analysis_R45_pixi/00_miloR_BRL"
out_table <- "../../out/table/analysis_R45_pixi/00_miloR_BRL"
out_object <- "../../out/object/analysis_R45_pixi/00_miloR_BRL"
dir.create(out_image, recursive = TRUE, showWarnings = FALSE)
dir.create(out_table, recursive = TRUE, showWarnings = FALSE)
dir.create(out_object, recursive = TRUE, showWarnings = FALSE)

# parameters --------------------------------------------------------------
# k of the graph and number of harmony dimensions used to compute it
# NOTICE: with k_graph = 30 the neighbourhoods are larger than recommended (median 151 cells, target 50-100).
# In a test of the sizes only, k_graph = 20 gives a median of 96 cells (289 neighbourhoods, 99.7% of the cells covered), keeping d_graph = 30.
# Changing k_graph changes the neighbourhoods, so all the DA results have to be recomputed
k_graph <- 20
d_graph <- 30

# proportion of cells sampled as index of the neighbourhoods (few cells in the subset, so higher than the 0.1 default)
prop_nhood <- 0.2

# significance threshold on the spatial FDR
fdr_thr <- 0.05

# minimum fraction of cells with the same label to assign the label to a neighbourhood
frac_thr <- 0.7

# read in the data --------------------------------------------------------
sobj <- readRDS("../../data/all20_immune.rds") %>%
  UpdateSeuratObject()

# LUT with the BRL classification (sample_seurat matches the "sample" metadata column)
LUT <- read_csv("../../data/LUT_WM_Nature2021_BRL.csv") %>%
  mutate(sample_seurat = as.character(sample_seurat))

# wrangling ---------------------------------------------------------------
# add the class to the metadata
meta_class <- sobj@meta.data %>%
  rownames_to_column("barcode") %>%
  left_join(LUT, by = c("sample" = "sample_seurat")) %>%
  column_to_rownames("barcode")

sobj <- AddMetaData(sobj, metadata = meta_class[, c("sample_id", "class")])

# subset to the samples in the LUT
sobj <- subset(sobj, subset = !is.na(class))

# the design of the test: samples and class
sobj@meta.data %>%
  group_by(class, sample_id) %>%
  summarise(n = n(), .groups = "drop") %>%
  as.data.frame() %>%
  print()

# graph -------------------------------------------------------------------
# SNN graph on the harmony embedding of the subset, it is the KNN graph on which the neighbourhoods are defined
sobj <- FindNeighbors(sobj, reduction = "harmony", dims = 1:d_graph, k.param = k_graph,
                      graph.name = c("harmony_nn", "harmony_snn"))

graph_obj <- sobj@graphs$harmony_snn

# convert it to a plain sparse matrix and binarize it: every edge gets weight 1
graph_obj_fix <- as(graph_obj, "dgCMatrix")
graph_obj_fix@x <- rep(1, length(graph_obj_fix@x))

# convert the adjacency matrix to the igraph object used by miloR, k is the k used to build the graph
graph_milo <- buildFromAdjacency(graph_obj_fix, k = k_graph, is.binary = TRUE)

# milo object -------------------------------------------------------------
# lightweight SCE built by hand:
# - logcounts: log-normalized RNA data, needed if the neighbourhood markers (findNhoodMarkers) are computed later
# - colData: all the metadata of the Seurat object (class, sample_id, seurat_clusters)
# - reducedDims: names in upper case, as in as.SingleCellExperiment. HARMONY is used by makeNhoods, UMAP by the plots
sce <- SingleCellExperiment(assays = list(logcounts = GetAssayData(sobj, assay = "RNA", layer = "data")),
                            colData = sobj@meta.data,
                            reducedDims = list(PCA = Embeddings(sobj, "pca"),
                                               HARMONY = Embeddings(sobj, "harmony"),
                                               UMAP = Embeddings(sobj, "umap")))

# Milo extends the SingleCellExperiment class with the slots for the graph and the neighbourhoods
milo <- Milo(sce)

# add the graph computed in Seurat to the object, instead of recomputing it with buildGraph
miloR::graph(milo) <- miloR::graph(graph_milo)

# free the RAM
rm(sobj, sce, graph_obj, graph_obj_fix, graph_milo)
gc()

# confirm the embedding and the metadata are correctly loaded
plotUMAP(milo, colour_by = "seurat_clusters")
colData(milo)

# neighbourhoods ----------------------------------------------------------
# sample the index cells of the neighbourhoods (refined = TRUE, recommended) in the harmony embedding. The random sampling is seeded to be reproducible
set.seed(123)
milo <- makeNhoods(milo, prop = prop_nhood, k = k_graph, d = d_graph, refined = TRUE, reduced_dims = "HARMONY")

# empirically the distribution of the size should peak between 50 and 100 cells. Otherwise rerun makeNhoods increasing k and/or prop
p_size <- plotNhoodSizeHist(milo)
p_size

ggsave(file.path(out_image, "00_miloR_nhoodSizeHist.pdf"), plot = p_size, width = 6, height = 4)

# count the cells per neighbourhood and sample ----------------------------
# the result is a matrix neighbourhoods x samples with the number of cells of each sample (sample_id) in each neighbourhood
milo <- countCells(milo, meta.data = data.frame(colData(milo)), samples = "sample_id")
head(nhoodCounts(milo))

# differential abundance testing ------------------------------------------
# design: one row per sample, in the order of the columns of the count matrix. non-BRL is the reference (first level)
design_milo <- data.frame(colData(milo))[, c("sample_id", "class")] %>%
  distinct() %>%
  mutate(class = factor(class, levels = c("non-BRL", "BRL")))
rownames(design_milo) <- design_milo$sample_id
design_milo <- design_milo[colnames(nhoodCounts(milo)), , drop = FALSE]
design_milo

# NB GLM (edgeR) on the neighbourhood counts, one test per neighbourhood, p values corrected with the spatial FDR ("graph-overlap" weights)
# the output has one row per neighbourhood: logFC (BRL vs non-BRL), PValue, FDR and SpatialFDR
da_results <- testNhoods(milo, design = ~ class, design.df = design_milo, fdr.weighting = "graph-overlap")

da_results %>%
  arrange(SpatialFDR) %>%
  head()

# diagnostic plots: uncorrected p values and volcano
p_pval <- ggplot(da_results, aes(PValue)) +
  geom_histogram(bins = 50) +
  theme_bw()

p_volcano <- ggplot(da_results, aes(logFC, -log10(SpatialFDR))) +
  geom_point(shape = 1, alpha = 0.5) +
  geom_hline(yintercept = -log10(fdr_thr), linetype = "dashed", col = "gray") +
  theme_bw() +
  theme(strip.background = element_blank())

ggsave(file.path(out_image, "00_miloR_diagnostic_pvalue_volcano.pdf"), plot = p_pval | p_volcano, width = 12, height = 5)

# neighbourhood graph on the UMAP -----------------------------------------
milo <- buildNhoodGraph(milo)

# UMAP of the single cells, colored by class, to compare with the neighbourhood graph
p_umap <- plotUMAP(milo, colour_by = "class")

# blue = enriched in non-BRL, red = enriched in BRL
p_nhood <- plotNhoodGraphDA(milo, da_results, layout = "UMAP", alpha = fdr_thr) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, na.value = "grey50", name = "logFC\nBRL vs non-BRL")

ggsave(file.path(out_image, "00_miloR_nhoodGraphDA_UMAP.pdf"), plot = p_umap + p_nhood, width = 16, height = 7)

p_nhood2 <- plotNhoodGraphDA(milo, da_results, layout = "UMAP", alpha = 1) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, na.value = "grey50", name = "logFC\nBRL vs non-BRL",limits = c(-3,3),oob = scales::squish)

ggsave(file.path(out_image, "00_miloR_nhoodGraphDA_UMAP2.pdf"), plot = p_umap + p_nhood2, width = 16, height = 7)

# annotation of the neighbourhoods ----------------------------------------
# 1. annotateNhoods assigns to each neighbourhood the most abundant cluster among its cells, and saves the fraction of cells with that label (seurat_clusters_fraction)
# 2. neighbourhoods with a fraction below frac_thr are labelled "Mixed"
# 3. table of the DA results and count of the significant neighbourhoods per cluster, split in enriched in BRL (logFC > 0) and in non-BRL (logFC < 0)
# 4. beeswarm plot of the logFC of the neighbourhoods per cluster (ordered by the median logFC, significant neighbourhoods in red), next to the histogram of the label fraction
da_results_clust <- annotateNhoods(milo, da_results, coldata_col = "seurat_clusters")

# distribution of the fraction of cells with the label in each neighbourhood
p_frac <- ggplot(da_results_clust, aes(seurat_clusters_fraction)) +
  geom_histogram(bins = 50) +
  theme_bw()

# neighbourhoods with a mix of labels
da_results_clust <- da_results_clust %>%
  mutate(seurat_clusters = ifelse(seurat_clusters_fraction < frac_thr, "Mixed", as.character(seurat_clusters)))

da_results_clust %>%
  write_tsv(file.path(out_table, "00_miloR_DA_BRL_vs_nonBRL_seurat_clusters.tsv"))

# number of significant neighbourhoods per cluster
da_results_clust %>%
  group_by(seurat_clusters) %>%
  summarise(n_nhood = n(),
            n_up = sum(SpatialFDR < fdr_thr & logFC > 0),
            n_down = sum(SpatialFDR < fdr_thr & logFC < 0),
            .groups = "drop") %>%
  write_tsv(file.path(out_table, "00_miloR_DA_summary_BRL_vs_nonBRL_seurat_clusters.tsv"))

# beeswarm of the logFC per cluster, ordered by the median logFC
order_clust <- da_results_clust %>%
  group_by(seurat_clusters) %>%
  summarise(med = median(logFC), .groups = "drop") %>%
  arrange(med) %>%
  pull(seurat_clusters)

p_bee <- da_results_clust %>%
  mutate(seurat_clusters = factor(seurat_clusters, levels = order_clust),
         color = ifelse(SpatialFDR < fdr_thr, "sig", "n.s.")) %>%
  arrange(color) %>%
  ggplot(aes(x = logFC, y = seurat_clusters, color = color)) +
  geom_quasirandom(alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", col = "gray") +
  scale_color_manual(values = c("n.s." = "gray", "sig" = "red")) +
  theme_bw() +
  labs(title = "miloR DA BRL vs non-BRL - seurat_clusters", subtitle = paste0("SpatialFDR < ", fdr_thr, ", positive logFC = enriched in BRL"), y = NULL)

ggsave(file.path(out_image, "00_miloR_beeswarm_seurat_clusters.pdf"), plot = p_bee | p_frac, width = 14, height = 6)

# save --------------------------------------------------------------------
# full DA table (one row per neighbourhood, unannotated) and the milo object to re-do the plots without recomputing the neighbourhoods
da_results %>%
  write_tsv(file.path(out_table, "00_miloR_DA_BRL_vs_nonBRL.tsv"))

saveRDS(milo, file.path(out_object, "00_miloR_object_BRL_vs_nonBRL.rds"))
