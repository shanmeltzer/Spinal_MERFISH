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
library(Seurat)
library(readxl)
library(stringr)
#
sce <- readH5AD("/Users/yuling_zhu/Downloads/MERFISH_spinal_cord_resolved_0505.h5ad")
seurat_obj <- as.Seurat(sce, counts = "X", data = "X") 
target_types <- c("alpha motoneuron", "beta motoneuron", "gamma motoneuron",
                  "cholinergic interneuron", "visceral motoneuron")
section_ids <- c(
  "0328_F2_T", "0328_F1_C", "0328_F1_S", "0328_M3_C", "0328_M3_L", "0328_M1_C",
  "0328_M1_T", "0328_M1_L", "0328_M1_S", "0328_M2_C", "0328_M2_T", "0328_M2_L",
  "0415_F2_C", "0415_F2_T", "0415_F2_L", "0415_F2_S", "0415_M1_C", "0415_M2_C",
  "0415_M2_T", "0415_M3_L", "0415_M3_T", "0415_F1_L", "0415_M2_L", "0415_F1_S",
  "0422_F2_L", "0422_F2_C", "0422_F1_C", "0422_M3_C", "0422_M3_T", "0422_M3_S",
  "0422_F1_T", "0422_M1_C", "0422_M2_C", "0422_M2_T", "0422_M2_L", "0503_F5_S",
  "0503_F4_C", "0503_F3_S", "0503_F3_T", "0503_F3_C", "0503_M4_L", "0503_M4_S",
  "0503_M4_T", "0503_M4_C", "0610_F3_T", "0610_F4_T", "0610_M4_T", "0503_M5_S",
  "0503_M5_T", "0503_M5_C", "0610_M5_T", "0610_M5_S", "0613_F5_C", "0613_F4_C",
  "0613_F4_T", "0613_F4_S", "0613_F3_C", "0613_F3_T", "0613_F3_L", "0613_F3_S",
  "0613_M5_S", "0613_M5_T", "0613_M5_C", "0613_M4_S", "0613_M4_L", "0613_M4_T",
  "0613_M4_C", "0503_F3_L", "0610_F4_L", "0613_F4_L"
)
# ######### when computing a subtype not in this group, please run this part again. 
######## For example, when you compute VH-in-Chat (inhibitory), but you are currently computing cholinergic which doesn't include VH-in-Chat
df_list_c_f = list()
df_list_t_f = list()
df_list_l_f = list()
df_list_s_f = list()
df_list_c_m = list()
df_list_t_m = list()
df_list_l_m = list()
df_list_s_m = list()
section_c_female = list()
section_c_male = list()
section_t_female = list()
section_t_male = list()
section_l_female = list()
section_l_male = list()
section_s_female = list()
section_s_male = list()
# neuron cells
neuron_list_c_f = list()
neuron_list_t_f = list()
neuron_list_l_f = list()
neuron_list_s_f = list()
neuron_list_c_m = list()
neuron_list_t_m = list()
neuron_list_l_m = list()
neuron_list_s_m = list()
# total cells 
cell_list_c_f = list()
cell_list_t_f = list()
cell_list_l_f = list()
cell_list_s_f = list()
cell_list_c_m = list()
cell_list_t_m = list()
cell_list_l_m = list()
cell_list_s_m = list()
###################################################################################### 
for (i in section_ids){
  parts <- str_split(i, "_", simplify = TRUE)
  starts_with_f <- substr(parts[2], 1, 1) == "F"
  ####################### ------------------------------------- female 
  if (starts_with_f){
    starts_with_t <- substr(parts[3], 1, 1) == "T"
    starts_with_c <- substr(parts[3], 1, 1) == "C"
    starts_with_l <- substr(parts[3], 1, 1) == "L"
    if (starts_with_t){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      # Exciratory 
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      # If computing subtypes in cholinergic ------------------------------------------------
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
       
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_t_f <- append(neuron_list_t_f, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_t_f <- append(cell_list_t_f, list(dim(per_section)[2]))
      section_t_female <- append(section_t_female, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_t_f <- append(df_list_t_f, list(prop))
    }
    ######################################     Axial --- C
    else if (starts_with_c){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      # subtype in cholinergic ------
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
     
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_c_f <- append(neuron_list_c_f, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_c_f <- append(cell_list_c_f, list(dim(per_section)[2]))
      section_c_female <- append(section_c_female, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_c_f <- append(df_list_c_f, list(prop))
    }
    ### #######              Axial -- L
    
    else if (starts_with_l){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
      
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_l_f <- append(neuron_list_l_f, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_l_f <- append(cell_list_l_f, list(dim(per_section)[2]))
      section_l_female <- append(section_l_female, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_l_f <- append(df_list_l_f, list(prop))
    }
    else{
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
       
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_s_f <- append(neuron_list_s_f, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_s_f <- append(cell_list_s_f, list(dim(per_section)[2]))
      section_s_female <- append(section_s_female, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_s_f <- append(df_list_s_f, list(prop))
    }
  }
  else{
    starts_with_t <- substr(parts[3], 1, 1) == "T"
    starts_with_c <- substr(parts[3], 1, 1) == "C"
    starts_with_l <- substr(parts[3], 1, 1) == "L"
    if (starts_with_t){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
      
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_t_m <- append(neuron_list_t_m, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_t_m <- append(cell_list_t_m, list(dim(per_section)[2]))
      section_t_male <- append(section_t_male, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_t_m <- append(df_list_t_m, list(prop))
    }
    
    else if (starts_with_c){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
       
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_c_m <- append(neuron_list_c_m, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_c_m <- append(cell_list_c_m, list(dim(per_section)[2]))
      section_c_male <- append(section_c_male, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_c_m <- append(df_list_c_m, list(prop))
    }
    ### 
    
    else if (starts_with_l){
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
      
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_l_m <- append(neuron_list_l_m, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_l_m <- append(cell_list_l_m, list(dim(per_section)[2]))
      section_l_male <- append(section_l_male, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_l_m <- append(df_list_l_m, list(prop))
    }
    else{
      per_section <- subset(seurat_obj, 
                            subset = Section.ID == i
      )
      inhibitory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "inhibitory")
      cell_count = as.data.frame(table(inhibitory_section$MERFISH.cell.type.annotation))
      #excitatory_section <- subset(per_section, subset = Excitatory_vs_Inhibitory == "excitatory")
      #cell_count = as.data.frame(table(excitatory_section$MERFISH.cell.type.annotation))
      #cholinergic_section <- subset(per_section, subset = MERFISH.cell.type.annotation %in% target_types)
      #cell_count = as.data.frame(table(cholinergic_section$MERFISH.cell.type.annotation))
      
      # select neurons
      seurat_neuron <- per_section[, per_section@meta.data %>%
                                     mutate(
                                       has_two_dashes = str_count(MERFISH.cell.type.annotation, "-") == 2,
                                       contains_neuron = str_detect(MERFISH.cell.type.annotation, regex("neuron", ignore_case = TRUE))
                                     ) %>%
                                     mutate(keep = has_two_dashes | contains_neuron) %>%
                                     pull(keep)
      ]
      # total neuron
      neuron_list_s_m <- append(neuron_list_s_m, list(dim(seurat_neuron)[2]))
      # total cell
      cell_list_s_m <- append(cell_list_s_m, list(dim(per_section)[2]))
      section_s_male <- append(section_s_male, list(i))
      prop <- cell_count/dim(seurat_neuron)[2] * 100
      #prop$sub <- paste0(cell_count$Freq, "/", dim(per_section)[2])
      prop$Var1 <- cell_count$Var1
      df_list_s_m <- append(df_list_s_m, list(prop))
    }
  }
}
### axial -- C
# please change the name df$Var1 == , you can compute the subtype that you want
neurod2_freqs_c_m <- sapply(df_list_c_m, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
neurod2_freqs_c_f <- sapply(df_list_c_f, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
####### axial -- T
neurod2_freqs_t_m <- sapply(df_list_t_m, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
neurod2_freqs_t_f <- sapply(df_list_t_f, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
########################### axial -- L
neurod2_freqs_l_m <- sapply(df_list_l_m, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
neurod2_freqs_l_f <- sapply(df_list_l_f, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
############################### axial -- S
neurod2_freqs_s_m <- sapply(df_list_s_m, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})
neurod2_freqs_s_f <- sapply(df_list_s_f, function(df) {
  value <- df$Freq[df$Var1 == "DH-in-Pdyn"]
  if (length(value) == 0) return(0) else return(value)
})

pad_to_equal_length <- function(...) {
  vecs <- list(...)
  max_len <- max(sapply(vecs, length))
  lapply(vecs, function(v) {
    length(v) <- max_len   
    return(v)
  })
}

list_padded <- pad_to_equal_length(
  neurod2_freqs_c_m,
  neurod2_freqs_t_m,
  neurod2_freqs_l_m,
  neurod2_freqs_s_m
)
list_padded_section <- pad_to_equal_length(
  unlist(section_c_male),
  unlist(section_t_male),
  unlist(section_l_male),
  unlist(section_s_male)
)
neurod2_freqs_c_m <- list_padded[[1]]
neurod2_freqs_t_m <- list_padded[[2]]
neurod2_freqs_l_m <- list_padded[[3]]
neurod2_freqs_s_m <- list_padded[[4]]
#
section_c_male <- list_padded_section[[1]]
section_t_male <- list_padded_section[[2]]
section_l_male <- list_padded_section[[3]]
section_s_male <- list_padded_section[[4]]
#########------------------------------------ female
list_padded_f <- pad_to_equal_length(
  neurod2_freqs_c_f,
  neurod2_freqs_t_f,
  neurod2_freqs_l_f,
  neurod2_freqs_s_f
)
list_padded_section_f <- pad_to_equal_length(
  unlist(section_c_female),
  unlist(section_t_female),
  unlist(section_l_female),
  unlist(section_s_female)
)
neurod2_freqs_c_f <- list_padded_f[[1]]
neurod2_freqs_t_f <- list_padded_f[[2]]
neurod2_freqs_l_f <- list_padded_f[[3]]
neurod2_freqs_s_f <- list_padded_f[[4]]
section_c_female <- list_padded_section_f[[1]]
section_t_female <- list_padded_section_f[[2]]
section_l_female <- list_padded_section_f[[3]]
section_s_female <- list_padded_section_f[[4]]
df_female <- tibble(
  freq = c(neurod2_freqs_c_f, neurod2_freqs_t_f, neurod2_freqs_l_f, neurod2_freqs_s_f),
  group = rep(c("C", "T", "L", "S"), 
              each = length(neurod2_freqs_l_f)),
  section = c(section_c_female, section_t_female, section_l_female, section_s_female),
   
)
df_male <- tibble(
  freq = c(neurod2_freqs_c_m, neurod2_freqs_t_m, neurod2_freqs_l_m, neurod2_freqs_s_m),
  group = rep(c("C", "T", "L", "S"), 
              each = length(neurod2_freqs_l_m)),
  section = c(section_c_male, section_t_male, section_l_male, section_s_male),
)
df_female1 <- df_female %>%
  mutate(
    spinal_level = case_when(
      str_starts(group, "C") ~ "Cervical",
      str_starts(group, "T") ~ "Thoracic",
      str_starts(group, "L") ~ "Lumbar",
      str_starts(group, "S") ~ "Sacral",
      TRUE ~ "Unknown"
    ),
    sex = 'Female'
  ) %>%
  select(freq, spinal_level, sex) %>%
  filter(sex != "Unknown", spinal_level != "Unknown", freq != 'NA')
df_male1 <- df_male %>%
  mutate(
    spinal_level = case_when(
      str_starts(group, "C") ~ "Cervical",
      str_starts(group, "T") ~ "Thoracic",
      str_starts(group, "L") ~ "Lumbar",
      str_starts(group, "S") ~ "Sacral",
      TRUE ~ "Unknown"
    ),
    sex = 'Female'
  ) %>%
  select(freq, spinal_level, sex) %>%
  filter(sex != "Unknown", spinal_level != "Unknown", freq != 'NA')
######################################################################## welch 
group1 <- df_male1$freq[df_male1$spinal_level == "Cervical"]  #  
group2 <- df_female1$freq[df_female1$spinal_level == "Cervical"]  #
#wilcox.test(group1, group2)
t.test(group1, group2, var.equal = FALSE)
#
group1 <- df_male1$freq[df_male1$spinal_level == "Thoracic"]  #  
group2 <- df_female1$freq[df_female1$spinal_level == "Thoracic"]  #
t.test(group1, group2, var.equal = FALSE)
# 
group1 <- df_male1$freq[df_male1$spinal_level == "Lumbar"]  #  
group2 <- df_female1$freq[df_female1$spinal_level == "Lumbar"]  #
t.test(group1, group2, var.equal = FALSE)
#
group1 <- df_male1$freq[df_male1$spinal_level == "Sacral"]  #  
group2 <- df_female1$freq[df_female1$spinal_level == "Sacral"]  #
t.test(group1, group2, var.equal = FALSE)