# library(pheatmap)
# library(grid)

# # Step 1: Read the confusion matrix from CSV
# conf_mat <- read.csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/confusionmat_mainct.csv", row.names = 1)  # Replace with actual path

# # Step 2: Convert to a numeric matrix (if necessary)
# conf_mat <- as.matrix(conf_mat)

# # Step 3: Save the heatmap as a PDF file
# pdf("Suppl2-d.pdf", width = 8, height = 8) 

# # Step 4: Plot the heatmap
# heatmap_plot <- pheatmap(conf_mat, 
#                          cluster_rows = FALSE, 
#                          cluster_cols = FALSE,
#                          color = colorRampPalette(c("white", "gray97", "gray97", "red", "red3", "darkred"))(30), 
#                          border_color = NA,
#                          display_numbers = FALSE,  
#                          fontsize_number = 10,     
#                          fontsize_row = 18,        
#                          fontsize_col = 18)        


# grid::grid.text("Major cell types", x = 0.5, y = 0.98, gp = gpar(fontsize = 22, fontface = "bold"))
# grid::grid.text("MERFISH clusters", x = 0.5, y = 0.02, gp = gpar(fontsize = 18))
# grid::grid.text("scRNA-seq clusters", x = 0.02, y = 0.5, rot = 90, gp = gpar(fontsize = 18))


# # Step 4: Save the heatmap as a PDF file
# # pdf("Suppl2-d.pdf", width = 8, height = 8)  # Use pdf() instead of png(), set width/height in inches
# # print(heatmap_plot)  # Print plot to PDF
# dev.off()  # Close the PDF device


library(pheatmap)
library(grid)
library(gridExtra)

# Step 1: Read the confusion matrix from CSV
conf_mat <- read.csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/confusionmat_mainct.csv", row.names = 1)

# Step 2: Convert to matrix
conf_mat <- as.matrix(conf_mat)
colnames(conf_mat)[colnames(conf_mat) == "Oligo.lineage"] <- "Oligo lineage"


# Step 3: Open PDF device
pdf("Suppl2-d.pdf", width = 9, height = 9)

# Step 4: Create heatmap as grob (graphical object)
p <- pheatmap(conf_mat,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              color = colorRampPalette(c("white", "gray97", "gray97", "red", "red3", "darkred"))(30),
              border_color = NA,
              display_numbers = FALSE,
              fontsize_number = 10,
              fontsize_row = 18,
              fontsize_col = 18,
              silent = TRUE)  # Do not draw yet

# Step 5: Create title and axis labels as grobs
title <- textGrob("Major cell types", gp = gpar(fontsize = 24))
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