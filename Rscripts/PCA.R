
# set working directory to source file location

# create folders if they are not yet present
folders <- c("Input", "Output", "Figures")

for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    message("Created folder: ", folder)
  }
}


library(DESeq2)


# load dds obj
dds <- readRDS("Output/dds.rds")

# do a VST (variance stabilizing transformation)
vsd <- vst(dds, blind = TRUE)

# Quick PCA check across your 4 groups
pca_plot <- plotPCA(vsd, intgroup = "Group")

# export as png
ggsave(
  filename = "Figures/PCA_vst.png",
  plot = pca_plot,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)
