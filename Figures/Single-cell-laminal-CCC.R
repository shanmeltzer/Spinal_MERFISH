
# ----------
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
sce <- readH5AD("/Users/yuling_zhu/Downloads/MERFISH_spinal_cord_yuling_0718.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
unique_Section <- unique(seurat_obj@meta.data$Section.ID)
selected_0503 <- grep("^0503", unique_Section, value = TRUE)
# select sections for analysis
selected_0503_clean <- setdiff(selected_0503, "0503_nan_nan")
total_data <-subset(seurat_obj, 
                    subset = Section.ID %in% selected_0503_clean)
# normalize
names(total@assays)[names(total@assays) == "originalexp"] <- "RNA"
total <- NormalizeData(total_data)
Idents(total) <- total$MERFISH.cell.type.annotation
total <- FindVariableFeatures(total)
total <- RunPCA(total)
ElbowPlot(total,ndims=50)
total <- RunUMAP(total,dims = 1:40)
#-------------------------------------------- # select group for analysis 
sub_total <- subset(total,idents = c('DH-ex-Reln/Nmur2', 'DH-ex-Reln/Npff', 'DH-ex-Gpr83', 'DH-in-Pdyn/Gal','DH-in-Pdyn','DH-ex-Grpr'))
# gene expression imputation 
sub_total <- SeuratWrappers::RunALRA(sub_total)
scc <- RunNICHES(sub_total,
                 assay = "alra",
                 species = 'mouse',
                 LR.database = "omnipath",
                 #position.x = 'center_x',
                 #position.y = 'center_y',
                 k = NULL, 
                 rad.set= 50,
                 cell_types = 'MERFISH.cell.type.annotation',
                 #custom_LR_database = custom_LR_database,
                 CellToCell = T)
niche <- scc[['CellToCell']]
niche <- ScaleData(niche, assay = "CellToCell")
unique_cellTocell_group1 <- unique(niche@meta.data$VectorType)
mark <- FindAllMarkers(niche, 
                       min.pct = 0.25,
                       only.pos = TRUE,
                       test.use = "roc",
                       assay = "CellToCell")
GOI_niche <- mark %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset <- subset(niche, idents = unique(GOI_niche$cluster))
#------------
df <- read_excel("/Users/yuling_zhu/Downloads/ligand-receptor_0819_updated.xlsx", sheet = "lamina I")
pairs <- df %>%
  filter(toupper(trimws(`wet lab validation`)) == "Y") %>%
  pull(`ligand-receptor`)
# 
library(dplyr)
library(stringr)
# filter lr pairs by wet lab experiment validation 
norm <- function(x) {
  x %>% str_trim() %>% str_replace_all("\\p{Pd}+", "-") %>% str_to_upper()
}
pairs_norm <- norm(pairs)

GOI_hit <- GOI_niche %>%
  mutate(gene = as.character(gene)) %>%    
  filter(norm(gene) %in% pairs_norm)
DoHeatmap(niche_subset,features = unique(GOI_hit$gene),size = 6)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue")
  )+
  theme(  
    axis.text.y = element_text(size = 18),
    legend.position = "none"
  )
