library(Seurat)
library(SeuratData)
library(ggplot2)
library(cowplot)
library(patchwork)
library(dplyr)
library(SeuratWrappers)
library(NICHES)
library(viridis)
library(zellkonverter)
library(anndata)

library(readxl)
library(stringr)
sce <- readH5AD("/Users/yuling_zhu/Downloads/MERFISH_spinal_cord_resolved_0505.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
unique_Section <- unique(seurat_obj@meta.data$Section.ID)
selected_0503 <- grep("^0503", unique_Section, value = TRUE)
# select sections for analysis
selected_0503_clean <- setdiff(selected_0503, "0503_nan_nan")
total_data <-subset(seurat_obj, 
                    subset = Section.ID %in% selected_0503_clean)
total <- SCTransform(total_data, assay = "originalexp", verbose = FALSE)
names(total@assays)[names(total@assays) == "originalexp"] <- "RNA"
Idents(total) <- total$MERFISH.cell.type.annotation
total <- ScaleData(total)
total <- FindVariableFeatures(total)
total <- RunPCA(total)
ElbowPlot(total,ndims=50)
total <- RunUMAP(total,dims = 1:40)
# subset data to only include 5 groups
sub_total <- subset(total,idents = c('DH-ex-Reln/Nmur2', 'DH-ex-Reln/Npff', 'DH-ex-Gpr83', 'DH-in-Pdyn/Gal','DH-in-Pdyn'))
lrpair <- read.csv("/Users/yuling_zhu/Downloads/merged_lrpairs_mouse.csv")
custom_LR_database <- lrpair[, c("ligand", "receptor")]

sub_total <- SeuratWrappers::RunALRA(sub_total)
scc <- RunNICHES(sub_total,
                 assay = "alra",
                 species = 'mouse',
                 LR.database = "custom",
                 custom_LR_database = custom_LR_database,
                 cell_types = 'MERFISH.cell.type.annotation',
                 CellToCell = T)
niche <- scc[['CellToCell']]
niche <- ScaleData(niche, assay = "CellToCell")
mark <- FindAllMarkers(niche, 
                       min.pct = 0.25,
                       only.pos = TRUE,
                       test.use = "roc",
                       assay = "CellToCell")
GOI_niche <- mark %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset <- subset(niche, idents = unique(GOI_niche$cluster))
DoHeatmap(niche_subset,features = unique(GOI_niche$gene),size = 6)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue"))+
  theme(  
    axis.text.y = element_text(size = 16)
  )