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
library(readxl)
sce <- readH5AD("/maiziezhou_lab2/yuling/MERFISH_spinal_cord_resolved_0718.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
unique_Section <- unique(seurat_obj@meta.data$Section.ID)
selected_0503 <- grep("^0503", unique_Section, value = TRUE)
# select 18 sections
selected_0503_clean <- setdiff(selected_0503, "0503_nan_nan")
total_data <- subset(seurat_obj, 
                    subset = Section.ID %in% selected_0503_clean)
seu_obj <- list()
non_Neuron <- c('astrocyte-1', 'astrocyte-2', 'endothelial', 'pericyte', 'microglia', 'oligodendrocyte precursor cell', 
                'oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2', 'oligodendrocyte-1', 'oligodendrocyte-2')
path_xlsx <- "/maiziezhou_lab2/yuling/MouseSpinal/20250910_Validated_Interactions_Meltzer.xlsx"
    # load wet lab experiment validated lr pairs 
lrpair <- read_excel(path_xlsx, col_types = "text") |>
  as.data.frame(stringsAsFactors = FALSE, check.names = FALSE)
custom_LR_database <- lrpair[, c("source_genesymbol", "target_genesymbol","interaction")]
     
for (i in selected_0503_clean){
    per_section <- subset(seurat_obj, 
                        subset = Section.ID == i)
    # set cell type as idents 
    Idents(per_section) <- as.vector(as.matrix(per_section[['MERFISH.cell.type.annotation']]))
    per_section <- SCTransform(per_section, assay = "originalexp", verbose = FALSE)
    names(per_section@assays)[names(per_section@assays) == "originalexp"] <- "RNA"
    per_section <- RunPCA(per_section, assay = "SCT", verbose = FALSE)
    per_section <- FindNeighbors(per_section, reduction = "pca", dims = 1:30)
    per_section <- FindClusters(per_section, verbose = FALSE)
    per_section <- RunUMAP(per_section, reduction = "pca", dims = 1:30)
    per_section@meta.data$x <- per_section@meta.data$center_x
    per_section@meta.data$y <- per_section@meta.data$center_y
    DefaultAssay(per_section) <- "RNA"
    per_section <- NormalizeData(per_section)
    per_section <- SeuratWrappers::RunALRA(per_section)
  NICHES_output <- RunNICHES(object = per_section,
                             LR.database = "omnipath",
                             species = "mouse",
                             assay = "alra",
                             position.x = 'x',
                             position.y = 'y',
                             k = NULL, 
                             rad.set= 100,
                             cell_types = "MERFISH.cell.type.annotation",
                             min.cells.per.ident = 0,
                             min.cells.per.gene = NULL,
                             meta.data.to.map = c('orig.ident','MERFISH.cell.type.annotation'),
                             CellToCellSpatial  = T)
  niche <- NICHES_output[['CellToCellSpatial']]
  Idents(niche) <- as.vector(as.matrix(niche[['VectorType']]))
  seu_obj[[i]] <- niche
}
laminal_1 <- c('DH-ex-Reln/Nmur2', 'DH-ex-Reln/Npff', 'DH-ex-Gpr83', 'DH-in-Pdyn/Gal','DH-in-Pdyn','DH-ex-Grpr')
combined <- merge(seu_obj[[1]], y = seu_obj[2:18],
                  add.cell.ids = names(seu_obj))
combined <- JoinLayers(combined, assay = "CellToCellSpatial")
combined <- ScaleData(combined, assay = "CellToCellSpatial")
unique_cellTocell <- unique(combined@meta.data$MERFISH.cell.type.annotation.Joint)
Idents(combined) <- combined@meta.data$MERFISH.cell.type.annotation.Joint
################################################################## laminal 1 - non Neuron
selected_groups <- c('DH-ex-Reln/Nmur2', 'DH-ex-Reln/Npff', 'DH-ex-Gpr83', 'DH-in-Pdyn/Gal','DH-in-Pdyn','DH-ex-Grpr',
                  'astrocyte-1', 'astrocyte-2', 'endothelial', 'pericyte', 'microglia', 'oligodendrocyte precursor cell', 
                'oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2', 'oligodendrocyte-1', 'oligodendrocyte-2')
laminal1_pairs <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% selected_groups)
  })
]
##### extract groups of interactions happen only within laminal 1
laminal1_p <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% laminal_1)
  })
]
############### extract groups of interactions happen only within non neuron
nonNeuron_pairs <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% non_Neuron)
  })
]
group1_pairs_without_laminal1_pairs <- setdiff(laminal1_pairs, laminal1_p)
group1_pairs_without_NonNeuron <- setdiff(group1_pairs_without_laminal1_pairs, nonNeuron_pairs)
combined_subset <- subset(combined, idents = group1_pairs_without_NonNeuron)
mark <- FindAllMarkers(combined_subset, 
                       min.pct = 0.25,
                       only.pos = TRUE,
                       test.use = "roc",
                       assay = "CellToCellSpatial")
GOI_niche_1 <- mark %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset_1 <- subset(combined_subset, idents = unique(GOI_niche_1$cluster))  
 
################## select lr pairs validated by wet lab expreiment
norm <- function(x) {
  x %>% str_trim() %>% str_replace_all("\\p{Pd}+", "-") %>% str_to_upper()
}
pairs_norm <- norm(custom_LR_database$interaction)
GOI_hit_1 <- GOI_niche_1 %>%
  mutate(gene = as.character(gene)) %>%   #  
  filter(norm(gene) %in% pairs_norm)

################# filter by score 
library(dplyr)

GOI_second_1 <- GOI_hit_1 %>%
  mutate(new_value = (pct.1 - pct.2) * myAUC * avg_log2FC) %>%   #  
  group_by(gene) %>%                                            #  
  mutate(new_value_mean = mean(new_value)) %>%                  #  
  ungroup()

df_sorted_1 <- GOI_second_1 %>%
  arrange(desc(new_value_mean)) 

df_filtered <- GOI_second_1 %>%
  filter(new_value_mean >= 1)
#
df_rows <- unique(GOI_second_1$gene)
df_cols <- unique(GOI_second_1$cluster)


rows_to_keep <- unique(df_filtered$gene)
cols_to_keep <- unique(df_filtered$cluster)

r_keep <- df_rows %in% rows_to_keep
c_keep <- df_cols %in% cols_to_keep
true_indices <- which(r_keep)
true_indices

rows <- which(r_keep == TRUE)
cols <- which(c_keep == TRUE)
order_lr <-unique(GOI_second_1$gene)
order_clu <- unique(GOI_second_1$cluster)

lr_keep <- order_lr[rows]
clu_keep <- order_clu[cols]
laminal6_subset <- subset(niche_subset_1, idents = clu_keep)
GOI_keep <- GOI_second_1 %>%
  filter(gene %in% lr_keep) 

p <- DoHeatmap(laminal6_subset, features = unique(GOI_keep$gene),size = 15)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue"),
                       limits = c(-2, 2.5))+
  scale_y_discrete(position = "right") +  
  theme(  
    axis.text.y = element_text(size = 42),
    plot.margin = margin(t = 6, r = 295, b = 40, l = 12),
    legend.position = "none",
  )    
ggsave("/maiziezhou_lab2/yuling/MouseSpinal/Group1_laminal_nonNeuron__final_1.png", plot = p, width = 143, height = 23, dpi = 120, limitsize = FALSE)  
###------------------------------------ laminal 2 - non Neuron
selected_groups_2 <- c('DH-ex-Sox5', 'DH-ex-Reln', 'DH-ex-Nmu/Tac2', 'DH-ex-Grp', 'DH-ex-Sox5/Tac1', 'DH-in-Rorb','DH-ex-Grpr',
                  'astrocyte-1', 'astrocyte-2', 'endothelial', 'pericyte', 'microglia', 'oligodendrocyte precursor cell', 
                'oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2', 'oligodendrocyte-1', 'oligodendrocyte-2')
laminal_2 <- c('DH-ex-Sox5', 'DH-ex-Reln', 'DH-ex-Nmu/Tac2', 'DH-ex-Grp', 'DH-ex-Sox5/Tac1', 'DH-in-Rorb','DH-ex-Grpr')
laminal2_pairs <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% selected_groups_2)
  })
]    
laminal2_p <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% laminal_2)
  })
]
group2_pairs_without_laminal2_pairs <- setdiff(laminal2_pairs, laminal2_p)
group2_pairs_without_NonNeuron <- setdiff(group2_pairs_without_laminal2_pairs, nonNeuron_pairs)
###### subset groups with interactions in different categories -- laminal 2 & non Neuron
combined_subset2 <- subset(combined, idents = group2_pairs_without_NonNeuron)
mark2 <- FindAllMarkers(combined_subset2, 
                       min.pct = 0.25,
                       only.pos = TRUE,
                       test.use = "roc",
                       assay = "CellToCellSpatial")
GOI_niche2 <- mark2 %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset2 <- subset(combined_subset2, idents = unique(GOI_niche2$cluster))  


############################# select lr pairs validated by wet lab expreiment
norm <- function(x) {
  x %>% str_trim() %>% str_replace_all("\\p{Pd}+", "-") %>% str_to_upper()
}
pairs_norm <- norm(custom_LR_database$interaction)
GOI_hit_2 <- GOI_niche2 %>%
  mutate(gene = as.character(gene)) %>%   #  
  filter(norm(gene) %in% pairs_norm)

GOI_second_2 <- GOI_hit_2 %>%
  mutate(new_value = (pct.1 - pct.2) * myAUC * avg_log2FC) %>%   #  
  group_by(gene) %>%                                            #  
  mutate(new_value_mean = mean(new_value)) %>%                  #  
  ungroup()

df_sorted_2 <- GOI_second_2 %>%
  arrange(desc(new_value_mean)) 

library(dplyr)
df_filtered <- GOI_second_2 %>%
  filter(new_value_mean >= 0.99)
#
df_rows <- unique(GOI_second_2$gene)
df_cols <- unique(GOI_second_2$cluster)

rows_to_keep <- unique(df_filtered$gene)
cols_to_keep <- unique(df_filtered$cluster)

r_keep <- df_rows %in% rows_to_keep
c_keep <- df_cols %in% cols_to_keep
true_indices <- which(r_keep)
true_indices

rows <- which(r_keep == TRUE)
cols <- which(c_keep == TRUE)
######----------------select rows to keep
order_lr <-unique(GOI_second_2$gene)
order_clu <- unique(GOI_second_2$cluster)

lr_keep <- order_lr[rows]
clu_keep <- order_clu[cols]
laminal2_subset <- subset(niche_subset2, idents = clu_keep)
GOI_keep <- GOI_second_2 %>%
  filter(gene %in% lr_keep) 

p1 <- DoHeatmap(laminal2_subset,features = unique(GOI_keep$gene),size = 14)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue"),
                       limits = c(-2, 2.5))+
  scale_y_discrete(position = "right") +  
  theme(  
    axis.text.y = element_text(size = 34),
    plot.margin = margin(t = 6, r = 220, b = 40, l = 12),
    legend.position = "none",
  )   
ggsave("/maiziezhou_lab2/yuling/MouseSpinal/Group2_laminal_nonNeuron__final_1.png", plot = p1, width = 140, height = 20, dpi = 130, limitsize = FALSE)  
###----------------------------------------- laminal 3 - Non Neuron
selected_groups_3 <- c('DH-ex-Cpne4', 'DH-ex-Tac2', 'DH-ex-Prkcg/Cck', 
                                       'DH-ex-Prkcg/Nts','DH-ex-Prkcg/Rxfp1', 'DH-ex-Rreb1',
                                       'DH-ex-Maf/Cck', 'DH-ex-Maf/Slc17a8', 'DH-ex-Maf/Cpne4',
                                       'DH-in-Rorb', 'DH-in-Npy', 'DH-in-Npy2r','DH-in-Kcnip2','DH-in-Cdh3', 'DH-in-Klhl14',
                  'astrocyte-1', 'astrocyte-2', 'endothelial', 'pericyte', 'microglia', 'oligodendrocyte precursor cell', 
                'oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2', 'oligodendrocyte-1', 'oligodendrocyte-2')
laminal_3 <- c('DH-ex-Cpne4', 'DH-ex-Tac2', 'DH-ex-Prkcg/Cck', 
                                       'DH-ex-Prkcg/Nts','DH-ex-Prkcg/Rxfp1', 'DH-ex-Rreb1',
                                       'DH-ex-Maf/Cck', 'DH-ex-Maf/Slc17a8', 'DH-ex-Maf/Cpne4',
                                       'DH-in-Rorb', 'DH-in-Npy', 'DH-in-Npy2r','DH-in-Kcnip2','DH-in-Cdh3', 'DH-in-Klhl14')
laminal3_pairs <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% selected_groups_3)
  })
]    
laminal3_p <- unique_cellTocell[
  sapply(strsplit(unique_cellTocell, " - "), function(x) {
    all(x %in% laminal_3)
  })
]
group3_pairs_without_laminal3_pairs <- setdiff(laminal3_pairs, laminal3_p)
group3_pairs_without_NonNeuron <- setdiff(group3_pairs_without_laminal3_pairs, nonNeuron_pairs)
# subset groups with interactions in different categories -- laminal 3 & non Neuron
combined_subset3 <- subset(combined, idents = group3_pairs_without_NonNeuron)
mark3 <- FindAllMarkers(combined_subset3, 
                       min.pct = 0.25,
                       only.pos = TRUE,
                       test.use = "roc",
                       assay = "CellToCellSpatial")
GOI_niche3 <- mark3 %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset3 <- subset(combined_subset3, idents = unique(GOI_niche3$cluster))  
#################################################### filter
norm <- function(x) {
  x %>% str_trim() %>% str_replace_all("\\p{Pd}+", "-") %>% str_to_upper()
}
pairs_norm <- norm(custom_LR_database$interaction)
GOI_hit_3 <- GOI_niche3 %>%
  mutate(gene = as.character(gene)) %>%   #  
  filter(norm(gene) %in% pairs_norm)
#  filter by score
GOI_second_3 <- GOI_hit_3 %>%
  mutate(new_value = (pct.1 - pct.2) * myAUC * avg_log2FC) %>%   #  
  group_by(gene) %>%                                            #  
  mutate(new_value_mean = mean(new_value)) %>%                  #  
  ungroup()

df_sorted_3 <- GOI_second_3 %>%
  arrange(desc(new_value_mean)) 

library(dplyr)
df_filtered <- GOI_second_3 %>%
  filter(new_value_mean >= 1)
#
df_rows <- unique(GOI_second_3$gene)
df_cols <- unique(GOI_second_3$cluster)

rows_to_keep <- unique(df_filtered$gene)
cols_to_keep <- unique(df_filtered$cluster)

r_keep <- df_rows %in% rows_to_keep
c_keep <- df_cols %in% cols_to_keep
true_indices <- which(r_keep)
true_indices

rows <- which(r_keep == TRUE)
cols <- which(c_keep == TRUE)
######----------------select rows to keep
order_lr <-unique(GOI_second_3$gene)
order_clu <- unique(GOI_second_3$cluster)

lr_keep <- order_lr[rows]
clu_keep <- order_clu[cols]
laminal3_subset <- subset(niche_subset3, idents = clu_keep)
GOI_keep <- GOI_second_3 %>%
  filter(gene %in% lr_keep) 
########
p1 <- DoHeatmap(laminal3_subset ,features = unique(GOI_keep$gene),size = 11)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue"),
                       limits = c(-2, 2.5))+
   scale_y_discrete(position = "right") +             
  theme(  
    axis.text.y = element_text(size = 33),
    plot.margin = margin(t = 6, r = 80, b = 40, l = 12),
    legend.position = "none",
  )   
ggsave("/maiziezhou_lab2/yuling/MouseSpinal/Group3_laminal_nonNeuron__final.png", plot = p1, width = 190, height = 20, dpi = 120, limitsize = FALSE)  
###-----------------
