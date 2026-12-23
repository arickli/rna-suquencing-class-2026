
# set working directory to source file location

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
