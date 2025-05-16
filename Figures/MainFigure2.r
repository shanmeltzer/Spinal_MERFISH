library(ggplot2)
library(dplyr)
library(readr)
library(forcats)

# Read in CSV
df <- read_csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/benbrown/test/combined_results.csv")


# Define inhibitory and excitatory groups
inhib_to_plot <- c(
  "MV-in-Sema5b", "DH-in-Cdh3", "DH-in-Klhl14", "MV-in-Gabra1", "MV-in-Gm26673",
  "DH-in-Rorb", "MV-in-Esrrb", "DH-in-Npy2r", "M-in-Tfap2b", "DH-in-Pdyn/Gal",
  "MV-in-Chrna2", "DH-in-Pdyn", "DH-in-Npy", "DH-in-Kcnip2", "VH-in-Chat"
)

excit_to_plot <- c(
  "MV-ex-Syt2", "DH-ex-Grp", "DH-ex-Maf/Cpne4", "DH-ex-Maf/Cck", "DM-ex-Zfhx3",
  "M-ex-Vsx2", "MV-ex-Shox2", "M-ex-Vsx2/Shox2", "DH-ex-Gpr83", "DH-ex-Reln/Nmur2",
  "DH-ex-Reln/Npff", "DH-ex-Sox5", "DH-ex-Nmu/Tac2", "DH-ex-Reln", "DH-ex-Prkcg/Nts",
  "DH-ex-Prkcg/Rxfp1", "DH-ex-Sox5/Tac1", "DH-ex-Cpne4", "DH-ex-Tac2", "DH-ex-Prkcg/Cck",
  "DH-ex-Maf/Slc17a8", "DH-ex-Rreb1", "M-ex-Neurod2"
)


# Inhibitory Plot
df_inhib <- df %>%
  filter(`MERFISH cell type annotation` %in% inhib_to_plot) %>%
  filter(!is.na(depth_from_north_norm), 
         depth_from_north_norm >= 0, 
         depth_from_north_norm <= 1) %>%
  mutate(`MERFISH cell type annotation` = fct_reorder(`MERFISH cell type annotation`,
                                                       depth_from_north_norm,
                                                       .fun = mean,
                                                       .na_rm = TRUE))

p_inhib <- ggplot(df_inhib, aes(x = `MERFISH cell type annotation`, y = depth_from_north_norm,
                                fill = `MERFISH cell type annotation`, color = `MERFISH cell type annotation`)) +
  geom_violin(draw_quantiles = TRUE, scale = "width") +
  theme_bw(base_size = 18) +
  scale_y_reverse(limits = c(1, 0)) +
  theme(legend.position = "none",
        axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.margin = margin(10, 30, 10, 30)
        ) +
  xlab("") +
  ylab("Cortical depth")

ggsave("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/Main2_Inhibitory_depth.pdf",
       plot = p_inhib, width = 12, height = 3)

# Excitatory Plot
df_excit <- df %>%
  filter(`MERFISH cell type annotation` %in% excit_to_plot) %>%
  filter(!is.na(depth_from_north_norm),
         depth_from_north_norm >= 0,
         depth_from_north_norm <= 1) %>%
  mutate(`MERFISH cell type annotation` = fct_reorder(`MERFISH cell type annotation`,
                                                       depth_from_north_norm,
                                                       .fun = mean,
                                                       .na_rm = TRUE))

p_excit <- ggplot(df_excit, aes(x = `MERFISH cell type annotation`, y = depth_from_north_norm,
                     fill = `MERFISH cell type annotation`, color = `MERFISH cell type annotation`)) +
  geom_violin(draw_quantiles = TRUE, scale = "width") +
  theme_bw(base_size = 18) +
  scale_y_reverse(limits = c(1, 0)) +
  theme(legend.position = "none",
        axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.margin = margin(10, 30, 10, 35)  # top, right, bottom, left
        ) +
  xlab("") +
  ylab("Cortical depth")

ggsave("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/Main2_Excitatory_depth.pdf",
        plot = p_excit, width = 12, height = 3)





# Combine your neuron types vector
neurons_to_plot <- c(
  'MV-in-Sema5b',
  'MV-ex-Syt2',
  'DH-ex-Grp',
  'DH-ex-Maf/Cpne4',
  'DH-ex-Maf/Cck',
  'DH-in-Cdh3',
  'DH-in-Klhl14',
  'MV-in-Gabra1',
  'DM-ex-Zfhx3',
  'MV-in-Gm26673',
  'DH-in-Rorb',
  'M-ex-Vsx2',
  'MV-in-Esrrb',
  'DH-in-Npy2r',
  'M-in-Tfap2b',
  'MV-ex-Shox2',
  'DH-in-Pdyn/Gal',
  'MV-in-Chrna2',
  'M-ex-Vsx2/Shox2',
  'DH-ex-Gpr83',
  'DH-in-Pdyn',
  'DH-ex-Reln/Nmur2',
  'DH-ex-Reln/Npff',
  'DH-in-Npy',
  'DH-ex-Sox5',
  'DH-ex-Nmu/Tac2',
  'DH-ex-Reln',
  'DH-ex-Prkcg/Nts',
  'DH-ex-Prkcg/Rxfp1',
  'DH-ex-Sox5/Tac1',
  'DH-ex-Cpne4',
  'DH-in-Kcnip2',
  'DH-ex-Tac2',
  'DH-ex-Prkcg/Cck',
  'DH-ex-Maf/Slc17a8',
  'DH-ex-Rreb1',
  'M-ex-Neurod2',
  'VH-in-Chat'
)

# Filter your dataframe for only those neurons and clean data
# Filter and sort
df_neurons <- df %>%
  filter(`MERFISH cell type annotation` %in% neurons_to_plot) %>%
  filter(!is.na(depth_from_north_norm), 
         depth_from_north_norm >= 0, 
         depth_from_north_norm <= 1) %>%
  mutate(`MERFISH cell type annotation` = fct_reorder(`MERFISH cell type annotation`, 
                                                       depth_from_north_norm, 
                                                       .fun = mean, 
                                                       .na_rm = TRUE))

# Plot
p_neurons <- ggplot(df_neurons, aes(x = `MERFISH cell type annotation`, 
                                   y = depth_from_north_norm,
                                   fill = `MERFISH cell type annotation`, 
                                   color = `MERFISH cell type annotation`)) +
  geom_violin(draw_quantiles = TRUE, scale = "width") +
  theme_bw(base_size = 18) +
  scale_y_reverse(limits = c(1, 0)) +
  theme(legend.position = "none",
        axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.margin = margin(10, 30, 10, 50)
        ) +
  xlab("") +
  ylab("Cortical depth")

# Save the plot
ggsave("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/Main2_All_Neurons_depth.pdf",
       plot = p_neurons, width = 14, height = 4)