library(reticulate)
library(Seurat)
library(anndata)
library(scuttle)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(SingleR)
library(scater)

anndata <- import("anndata")



# load scRNA-seq reference
# RNA <- anndata$read_h5ad("/maiziezhou_lab/yunfei/Projects/merfish_mouse_spinalcord/bindSC/input_MERFISH_spinal_cord/GSE103892_filtered_ref_raw.h5ad")
# RNA <- anndata$read_h5ad("/maiziezhou_lab/yunfei/Projects/merfish_mouse_spinalcord/bindSC/input_MERFISH_spinal_cord/GSM3017261_150000_CNS_nuclei_raw.h5ad")
RNA <- anndata$read_h5ad("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/label_transfer_SingleR/GSM3017261_nuclei_p11_resolved_s2panel_e_f.h5ad")

# Extract the count matrix
counts <- as.matrix(RNA$X)

# Extract cell metadata
cell_metadata <- as.data.frame(RNA$obs)

# Extract gene metadata (optional)
gene_metadata <- as.data.frame(RNA$var)

# Ensure the row names are set correctly
rownames(cell_metadata) <- rownames(RNA$obs)
rownames(gene_metadata) <- rownames(RNA$var)

# Transpose the counts matrix to have genes in rows and cells in columns
counts <- t(as.matrix(RNA$X))

# Create the Seurat object with the transposed counts matrix
RNAseurat <- CreateSeuratObject(counts = counts, meta.data = cell_metadata)
RNAseurat_norm <- NormalizeData(RNAseurat, normalization.method = "LogNormalize", scale.factor = 10000)

########################################

## load MERFISH data
# ST <- anndata$read_h5ad("/maiziezhou_lab/yunfei/Projects/merfish_mouse_spinalcord/bindSC/input_MERFISH_spinal_cord/MERFISH_second_round_raw.h5ad")
ST <- anndata$read_h5ad("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/temp/MERFISH_spinal_cord_resolved_0718.h5ad")

# Extract the count matrix
counts <- as.matrix(ST$X)

# Extract cell metadata
cell_metadata <- as.data.frame(ST$obs)

# Extract gene metadata (optional)
gene_metadata <- as.data.frame(ST$var)

# Ensure the row names are set correctly
rownames(cell_metadata) <- rownames(ST$obs)
rownames(gene_metadata) <- rownames(ST$var)

# Transpose the counts matrix to have genes in rows and cells in columns
counts <- t(as.matrix(ST$X))

# Create the Seurat object with the transposed counts matrix
STseurat <- CreateSeuratObject(counts = counts, meta.data = cell_metadata)
STseurat_norm <- NormalizeData(STseurat, normalization.method = "LogNormalize", scale.factor = 10000)


ref_data <- as.SingleCellExperiment(RNAseurat_norm)
# # ref_data <- SingleCellExperiment(assays = list(counts = as.matrix(sc_expression)), rowData = rownames(sc_expression), 
# #                                 colData = DataFrame(Type=sc_meta$WGCNAcluster, row.names = colnames(sc_expression)))  
# ref_data <- logNormCounts(ref_data)

merfish_data <- as.SingleCellExperiment(STseurat_norm)
# # merfish_data <- SingleCellExperiment(assays = list(counts = t(adata$X)), colData = rownames(adata$obs), 
# #                                      rowData = rownames(adata$var))
# merfish_data <- logNormCounts(merfish_data)
pred_clust <- SingleR(test = merfish_data, ref = ref_data, labels = RNAseurat_norm[[]][, "spinal_cluster_assignment"], de.method = 'wilcox', de.n=10) #

write.csv(pred_clust, file = "/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/label_transfer_SingleR/de10/MERFISH_snRNAP11Spine_transferred_label_0718.csv", row.names = TRUE)

############################ plot heatmap
# htmp <- plotScoreHeatmap(pred_clust)

# library(gridExtra)
# library(ggplot2)

# # Extract the grob from htmp[[4]]
# g <- gridExtra::arrangeGrob(htmp[[4]])

# # Save it using ggsave
# ggsave("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/SingleR_label_transfer/MERFISH_snRNAP11Spine_heatmap.pdf", g, width = 20, height = 8)


# delta_dist <- plotDeltaDistribution(pred_clust, ncol = 4, dots.on.top = FALSE)


# ########################### visualize the heatmaps of the marker genes for each label
# # Initialize list to store plots
# collected <- list()
# all.markers <- metadata(pred_clust)$de.genes

# # Set up labels in the main data object
# merfish_data$labels <- pred_clust$labels

# # Loop over each unique label
# for (lab in unique(pred_clust$labels)) {
#     # Generate heatmap plot
#     p <- plotHeatmap(
#         merfish_data, 
#         silent = TRUE, 
#         order_columns_by = "labels", 
#         main = lab, 
#         features = unique(unlist(all.markers[[lab]]))
#     )[[4]]
    
#     # Add plot to list
#     collected[[lab]] <- p
    
#     # Save each plot as a PNG file
#     ggsave(filename=paste0("/maiziezhou_lab/yunfei/Projects/merfish_mouse_spinalcord/SingleR/markers_heatmap_", lab, ".pdf"), plot = p, width = 15, height = 8)
# }

# # do.call(gridExtra::grid.arrange, collected)

# library("ArchR")
# plotMarkerHeatmap(pred_clust, merfish_data, label="17 Gamma motor neurons")
