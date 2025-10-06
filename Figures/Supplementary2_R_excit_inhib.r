library(pheatmap)
library(grid)
library(gridExtra)

# Step 1: Read the confusion matrix from CSV
# conf_mat <- read.csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/confusionmat_mainct_excit.csv", row.names = 1)
conf_mat <- read.csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/confusionmat_excit.csv", row.names = 1)
# conf_mat <- read.csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/confusionmat_mainct_inhib.csv", row.names = 1)

# Step 2: Convert to matrix
conf_mat <- as.matrix(conf_mat)
colnames(conf_mat) <- gsub("\\.", "-", colnames(conf_mat))

# Step 3: Open PDF device
pdf("Suppl2-e0718.pdf", width = 9, height = 9)
# pdf("Suppl2-f.pdf", width = 9, height = 9)

# Step 4: Create heatmap as grob (graphical object)
p <- pheatmap(conf_mat,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              color = colorRampPalette(c("white", "gray97", "red", "red3", "darkred"))(30),
              border_color = NA,
              display_numbers = FALSE,
              fontsize_number = 10,
              fontsize_row = 18,
              fontsize_col = 18,
              silent = TRUE)  # Do not draw yet

# Step 5: Create title and axis labels as grobs
title <- textGrob("Excitatory neurons", gp = gpar(fontsize = 24))
# title <- textGrob("Inhibitory neurons", gp = gpar(fontsize = 24))
xlab <- textGrob("MERFISH clusters", gp = gpar(fontsize = 20))
ylab <- textGrob("scRNA-seq clusters", rot = 270, gp = gpar(fontsize = 20))

# Step 6: Arrange all together using grid.arrange
grid.arrange(
  title,
  arrangeGrob(rectGrob(gp = gpar(col = NA)), p$gtable, heights = c(0.02, 1)),
  bottom = xlab,
  right = ylab,
  heights = unit(c(1.2, 10), "null")
)

# Step 7: Close PDF
dev.off()