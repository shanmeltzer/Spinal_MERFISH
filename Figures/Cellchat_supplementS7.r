# load packages
library(Seurat)
library(SeuratData)
library(ggplot2)
library(cowplot)
library(patchwork)
library(dplyr)
library(SeuratWrappers)
library(CellChat)
library(viridis)
library(zellkonverter)
library(anndata)
library(Matrix)
library(stringr)
sce <- readH5AD("/maiziezhou_lab2/yuling/spinal/cellchat/SNI_merged_0917.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
unique_Section <- unique(seurat_obj@meta.data$Section.ID)
# data preprocess 
#keepSNI <- str_detect(unique_Section, "^[^_]+_SNI(?:_[^_]+)*_L_L$")
#batchToKeep <- unique_Section[keepSNI]
#total_data_1 <- subset(seurat_obj, 
                       #subset = Section.ID %in% batchToKeep)
fix_layer <- function(obj, assay = "originalexp", layer = c("counts","data")) {
  for (L in layer) {
    # Get layer (Seurat v5 uses `layer=`, older uses `slot=`)
    X <- tryCatch(
      GetAssayData(obj, assay = assay, layer = L),
      error = function(e) GetAssayData(obj, assay = assay, slot = L)
    )
    
    if (inherits(X, "dgCMatrix")) {
      bad <- !is.finite(X@x)        # NA | NaN | +/-Inf among stored entries
      if (any(bad)) {
        X@x[bad] <- 0
        X <- drop0(X)               # remove explicit zeros
      }
    } else {
      X[!is.finite(X)] <- 0
    }
    
    # Write back
    obj <- tryCatch(
      SetAssayData(obj, assay = assay, layer = L, new.data = X),
      error = function(e) SetAssayData(obj, assay = assay, slot = L, new.data = X)
    )
  }
  obj
}
#### 
seurat_obj <- fix_layer(seurat_obj, assay = "originalexp")
anyNA(tryCatch(GetAssayData(seurat_obj, assay="originalexp", layer="counts"),
               error=function(e) GetAssayData(seurat_obj, assay="originalexp", slot="counts")))
anyNA(tryCatch(GetAssayData(seurat_obj, assay="originalexp", layer="data"),
               error=function(e) GetAssayData(seurat_obj, assay="originalexp", slot="data")))
seurat_obj[["RNA"]] <- seurat_obj[["originalexp"]] 
DefaultAssay(seurat_obj) <- "RNA"
dh_ids <- grep("^DH", unique(seurat_obj$voting), value = TRUE)

seurat_DH <- subset(seurat_obj, subset = voting %in% dh_ids)

#seurat_obj$Section_pair <- sub("_[LR]$", "", seurat_obj$Section.ID)
#unique_pairs <- unique(seurat_obj$Section_pair)
keepSNI <- str_detect(unique_Section, "^[^_]+_SNI(?:_[^_]+)*_L_L$")
batchToKeep <- unique_Section[keepSNI]
total_data_1 <- subset(seurat_obj, 
                       subset = Section.ID %in% batchToKeep)
SNI_pairs <- unique(total_data_1@meta.data$Section.ID)
#sham_pairs <- unique_pairs[grepl("Sham", unique_pairs)]
keepSham <- str_detect(unique_Section, "^[^_]+_Sham(?:_[^_]+)*_L_L$")
batchToKeep <- unique_Section[keepSham]
total_data_2 <- subset(seurat_obj, 
                       subset = Section.ID %in% batchToKeep)
sham_pairs <- unique(total_data_2@meta.data$Section.ID)
############ --------------- Sham 
library(Matrix)
Idents(total_data_2) <- "Section.ID"
for (k in 1:length(sham_pairs)){
    per_section <- subset(total_data_2, 
                          subset = Section.ID == sham_pairs[k])
    per_section[["RNA"]] <- per_section[["originalexp"]]
    Idents(per_section) <- "voting"
    DefaultAssay(per_section) <- "RNA"              
    data.input1 = Seurat::GetAssayData(per_section, slot = "data", assay = "RNA")
    colnames(data.input1) <- paste0("A", k, "_", colnames(data.input1))
    meta1 = data.frame(labels = Idents(per_section), samples = paste0("A", k))
    rownames(meta1) <- colnames(data.input1)
    data.input1 <- normalizeData(data.input1)
    #meta1$labels <- factor(meta1$labels, levels = levels(Idents(per_section)))
    spatial.locs1 <- per_section@meta.data[, c('center_x', 'center_y')]
    rownames(spatial.locs1) <- colnames(data.input1)
    # scale factor 
    conversion.factor = 1
    spot.size = 10 # use the typical human cell size
    spatial.factors1 = data.frame(ratio = conversion.factor, tol = spot.size/2)
    if (k == 1){
      meta <- meta1
      spatial.factors <- spatial.factors1
      spatial.locs <- spatial.locs1
      data.input <- data.input1
    }
    else{
      meta <- rbind(meta, meta1)
      spatial.factors <- rbind(spatial.factors, spatial.factors1)
      spatial.locs <- rbind(spatial.locs, spatial.locs1)
      data.input <- cbind(data.input, data.input1)
    }
}  
rownames(spatial.factors) <- paste0("A", 1:length(sham_pairs))
seurat_sham <- subset(seurat_obj, 
                          subset = Section.ID %in% sham_pairs)
Idents(seurat_sham) <- "voting"                    
meta$labels <- factor(meta$labels, levels = levels(Idents(seurat_sham)))
meta$samples <- factor(meta$samples, paste0("A", 1:length(sham_pairs)))
cellchat_Sham <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = spatial.locs, spatial.factors = spatial.factors)
###############  
#  SNI 
Idents(total_data_1) <- "Section.ID"
#SNI_pairs <- unique_pairs[grepl("SNI", unique_pairs)]
for (k in 1:length(SNI_pairs)){
    per_section <- subset(total_data_1, 
                          subset = Section.ID == SNI_pairs[k])
    per_section[["RNA"]] <- per_section[["originalexp"]]
    Idents(per_section) <- "voting"
    DefaultAssay(per_section) <- "RNA"              
    data.input1 = Seurat::GetAssayData(per_section, slot = "data", assay = "RNA")
    colnames(data.input1) <- paste0("A", k, "_", colnames(data.input1))
    meta1 = data.frame(labels = Idents(per_section), samples = paste0("A", k))
    rownames(meta1) <- colnames(data.input1)
    data.input1 <- normalizeData(data.input1)
    #meta1$labels <- factor(meta1$labels, levels = levels(Idents(per_section)))
    spatial.locs1 <- per_section@meta.data[, c('center_x', 'center_y')]
    rownames(spatial.locs1) <- colnames(data.input1)
    # scale factor 
    conversion.factor = 1
    spot.size = 10 # use the typical human cell size
    spatial.factors1 = data.frame(ratio = conversion.factor, tol = spot.size/2)
    if (k == 1){
      meta <- meta1
      spatial.factors <- spatial.factors1
      spatial.locs <- spatial.locs1
      data.input <- data.input1
    }
    else{
      meta <- rbind(meta, meta1)
      spatial.factors <- rbind(spatial.factors, spatial.factors1)
      spatial.locs <- rbind(spatial.locs, spatial.locs1)
      data.input <- cbind(data.input, data.input1)
    }
}  
rownames(spatial.factors) <- paste0("A", 1:length(SNI_pairs))
seurat_SNI <- subset(seurat_obj, 
                          subset = Section.ID %in% SNI_pairs)
Idents(seurat_SNI) <- "voting"                    
meta$labels <- factor(meta$labels, levels = levels(Idents(seurat_SNI)))
meta$samples <- factor(meta$samples, paste0("A", 1:length(SNI_pairs)))
cellchat_SNI <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = spatial.locs, spatial.factors = spatial.factors)
######----------------------------------------------- preprocess
CellChatDB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB) # use all CellChatDB except for "Non protein"
cellchat_Sham@DB <- CellChatDB.use
cellchat_Sham <- subsetData(cellchat_Sham)
library(future)
# 0) Clean slate: stop lingering workers
plan(sequential)
# 1) Raise the max size of globals that can be sent to workers (e.g., 16 GB)
options(future.globals.maxSize = 16 * 1024^3)
cellchat_Sham <- identifyOverExpressedGenes(cellchat_Sham, do.fast = FALSE)
cellchat_Sham <- identifyOverExpressedInteractions(cellchat_Sham)
cellchat_Sham <- computeCommunProb(cellchat_Sham, type = "truncatedMean", trim = 0.1, 
                              distance.use = FALSE, interaction.range = 250, scale.distance = NULL,
                              contact.dependent = TRUE, contact.range = 50)
cellchat_Sham <- computeCommunProbPathway(cellchat_Sham)
cellchat_Sham <- aggregateNet(cellchat_Sham)
df.net <- subsetCommunication(cellchat_Sham)
write.csv(df.net, "/maiziezhou_lab2/yuling/spinal/cellchat/SNI/df_Sham_net.csv", row.names = FALSE)
############### --------------------  Repeat for SNI
cellchat_SNI@DB <- CellChatDB.use
cellchat_SNI <- subsetData(cellchat_SNI)
cellchat_SNI <- identifyOverExpressedGenes(cellchat_SNI, do.fast = FALSE)
cellchat_SNI <- identifyOverExpressedInteractions(cellchat_SNI)
cellchat_SNI <- computeCommunProb(cellchat_SNI, type = "truncatedMean", trim = 0.1, 
                              distance.use = FALSE, interaction.range = 250, scale.distance = NULL,
                              contact.dependent = TRUE, contact.range = 50)
cellchat_SNI <- computeCommunProbPathway(cellchat_SNI)
cellchat_SNI <- aggregateNet(cellchat_SNI)
df.net <- subsetCommunication(cellchat_SNI)   
write.csv(df.net, "/maiziezhou_lab2/yuling/spinal/cellchat/SNI/df_SNI_net.csv", row.names = FALSE) 
object.list <- list(Sham = cellchat_Sham, SNI = cellchat_SNI)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE, font.size = 14,signaling = c('PACAP','TAC','GALANIN','GPR','OPIOID','NPY', 'NPFF','NTS','CCK','NMU'))
gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE, font.size = 14,signaling = c('PACAP','TAC','GALANIN','GPR','OPIOID','NPY', 'NPFF', 'NTS','CCK', 'NMU'))
p <- (gg1 + gg2) &
  theme(
    axis.text.y = element_text(colour = "#F8766D"),
    text = element_text(size = 16),
    axis.text = element_text(size = 15),
    axis.title = element_text(size = 17),
    plot.title = element_text(size = 18),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16)
  )
ggsave(
  filename = "/maiziezhou_lab2/yuling/spinal/cellchat/SNI/ConditionEnriched_1218.pdf",
  plot     = p,
  width    = 10,   # 
  height   = 7,
  device   = cairo_pdf    
)
dh_ids <- grep("^DH", unique(seurat_obj$voting), value = TRUE)
object.list <- lapply(object.list, function(cc){
  netAnalysis_computeCentrality(cc, slot.name = "netP")
})
pathways.show <- c('NMU')
weight.max <- getMaxWeight(object.list, slot.name = c('netP'), attribute = pathways.show)
pdf("/maiziezhou_lab2/yuling/spinal/cellchat/SNI/cellchat_pathway_NMU_DH_1218.pdf",
    width = 21, height = 10)  # 
par(mfrow = c(1,2), xpd = TRUE)
for (i in 1:length(object.list)){
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], sources.use = dh_ids,remove.isolate = TRUE,pt.title = 18,
  targets.use = dh_ids, small.gap = 1, vertex.label.cex = 1.5, edge.width.max = 23, signaling.name = paste(pathways.show, names(object.list)[i]))
}
dev.off()