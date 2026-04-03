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
sce <- readH5AD("/Users/yuling_zhu/Downloads/MERFISH_spinal_cord_0220.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
unique_Section <- unique(seurat_obj@meta.data$Section.ID)
selected_0503 <- grep("^0503", unique_Section, value = TRUE)
selected_0503_clean <- setdiff(selected_0503, "0503_nan_nan")
total_data <-subset(seurat_obj, 
                    subset = Section.ID %in% selected_0503_clean)
total <- SCTransform(total_data, assay = "originalexp", verbose = FALSE)
names(total@assays)[names(total@assays) == "originalexp"] <- "RNA"
Idents(total) <- total$MERFISH.cell.type.annotation
total <- FindVariableFeatures(total)
total <- RunPCA(total)
ElbowPlot(total,ndims=50)
total <- RunUMAP(total,dims = 1:40)

# 取出以 "DH" 开头的所有 unique cell type annotation
dh_types <- unique(total$MERFISH.cell.type.annotation[grep("^D", total$MERFISH.cell.type.annotation)])

M_types <- unique(total$MERFISH.cell.type.annotation[grep("^M", total$MERFISH.cell.type.annotation)])
MV_types <- unique(total$MERFISH.cell.type.annotation[grep("^MV", total$MERFISH.cell.type.annotation)])
#
me <- setdiff(M_types, MV_types)
#########################################################
# Dorsal and V
MV_types_chr <- as.character(MV_types)
dh_types_chr <- as.character(dh_types)
all_types <- union(MV_types_chr, dh_types_chr)
# V and Intermedia
all_types <- M_types
sub_total <- subset(total,idents = all_types)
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
unique_cellTocell_group5 <- unique(niche@meta.data$VectorType)
meta <- niche@meta.data
meta$MERFISH.cell.type.annotation.Sending   <- as.character(meta$MERFISH.cell.type.annotation.Sending)
meta$MERFISH.cell.type.annotation.Receiving <- as.character(meta$MERFISH.cell.type.annotation.Receiving)
#dh_types_chr <- as.character(dh_types)
me_chr <- as.character(me)
MV_types_chr <- as.character(MV_types)
##########
# 分别判断发送端/接收端属于 DH 还是 MV
####################
send_is_DH <- meta$MERFISH.cell.type.annotation.Sending %in% dh_types_chr
send_is_MV <- meta$MERFISH.cell.type.annotation.Sending %in% MV_types_chr
##########
recv_is_DH <- meta$MERFISH.cell.type.annotation.Receiving %in% dh_types_chr
recv_is_MV <- meta$MERFISH.cell.type.annotation.Receiving %in% MV_types_chr
# --------------------------------------------------------------------------
send_is_DH <- meta$MERFISH.cell.type.annotation.Sending %in% me_chr
send_is_MV <- meta$MERFISH.cell.type.annotation.Sending %in% MV_types_chr
recv_is_DH <- meta$MERFISH.cell.type.annotation.Receiving %in% me_chr
recv_is_MV <- meta$MERFISH.cell.type.annotation.Receiving %in% MV_types_chr

keep_idx_cross <- (send_is_DH & recv_is_MV) | (send_is_MV & recv_is_DH)
scc_cross <- subset(niche, cells = rownames(meta)[keep_idx_cross])
unique_cellTocell_group <- unique(scc_cross@meta.data$VectorType)

mark_5 <- FindAllMarkers(scc_cross, 
                         min.pct = 0.25,
                         only.pos = TRUE,
                         test.use = "roc",
                         assay = "CellToCell")
GOI_niche_5 <- mark_5 %>% group_by(cluster) %>% top_n(5,myAUC)
niche_subset_5<- subset(scc_cross, idents = unique(GOI_niche_5$cluster))
df <- read_excel("/Users/yuling_zhu/Downloads/ligand-receptor_0819_updated.xlsx", sheet = "lamina I&III")
pairs <- df %>%
  filter(toupper(trimws(`wet lab validation`)) == "Y") %>%
  pull(`ligand-receptor`)
# 
library(dplyr)
library(stringr)
# 统一去空格、把各种 dash 变成 "-", 并忽略大小写
norm <- function(x) {
  x %>% str_trim() %>% str_replace_all("\\p{Pd}+", "-") %>% str_to_upper()
}
pairs_norm <- norm(pairs)
##########
library(dplyr)
GOI_hit_5 <- GOI_niche_5 %>%
  mutate(gene = as.character(gene)) %>%   # 避免因 factor 造成不匹配
  filter(norm(gene) %in% pairs_norm)
GOI_second_5 <- GOI_hit_5 %>%
  mutate(new_value = (pct.1 - pct.2) * myAUC * avg_log2FC) %>%   # 先计算每行
  group_by(gene) %>%                                            # 按 gene 分组
  mutate(new_value_mean = mean(new_value)) %>%                  # 每个 gene 取平均
  ungroup()

df_sorted_5 <- GOI_second_5 %>%
  arrange(desc(new_value_mean)) 
library(dplyr)
df_filtered <- GOI_second_5 %>%
  filter(new_value_mean > 1.0)
# 1.0 for DH_MV
df_rows <- unique(GOI_second_5$gene)
df_cols <- unique(GOI_second_5$cluster)

rows_to_keep <- unique(df_filtered$gene)
cols_to_keep <- unique(df_filtered$cluster)

r_keep <- df_rows %in% rows_to_keep
c_keep <- df_cols %in% cols_to_keep

true_indices <- which(r_keep)
true_indices

rows <- which(r_keep == TRUE)
cols <- which(c_keep == TRUE)
######----------------select rows to keep
order_lr <-unique(GOI_second_5$gene)
order_clu <- unique(GOI_second_5$cluster)

lr_keep <- order_lr[rows]
clu_keep <- order_clu[cols]
laminal5_subset <- subset(niche_subset_5, idents = clu_keep)
GOI_keep <- GOI_second_5 %>%
  filter(gene %in% lr_keep) 
p <- DoHeatmap(laminal5_subset,features = unique(GOI_keep$gene),size = 6)+ 
  scale_fill_gradientn(colors = c("white","#F3EDFB","blue"),
                       limits = c(-2, 2.7))+
  scale_y_discrete(position = "right") + 
  theme(  
    axis.text.y = element_text(size = 19),
    legend.position = "none"
  )
#####################################
GOI_hit_5 <- GOI_niche_5 %>%
  mutate(gene = as.character(gene)) %>%   # 避免因 factor 造成不匹配
  filter(norm(gene) %in% pairs_norm)
DoHeatmap(niche_subset_5,features = unique(GOI_hit_5$gene),size = 6)+ 
  scale_fill_gradientn(colors = c("white","#E7DCF7","blue")
  )+
  scale_y_discrete(position = "right") + 
  theme(  
    axis.text.y = element_text(size = 18),
    legend.position = "none"
  )
