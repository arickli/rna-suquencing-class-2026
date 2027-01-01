
# this is not directly relevant in the report but it was used to look at the data and can be seen as supplementary information


# set working directory to source file location

# create folders if they are not yet present
folders <- c("Input", "Output", "Figures")

for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    message("Created folder: ", folder)
  }
}


# analysis
library(tidyverse)
library(dplyr)
library(magrittr)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)


# Load the DESeq2 results list
dds <- readRDS("Output/dds.rds")
res_list <- readRDS("Output/deseq2_res_list.rds")

# Restore individual variables
res_wt_case_vs_ctrl        <- res_list$wt_case_vs_ctrl
res_dko_case_vs_ctrl       <- res_list$dko_case_vs_ctrl
res_dko_case_vs_wt_case    <- res_list$dko_case_vs_wt_case
res_dko_control_vs_wt_ctrl <- res_list$dko_control_vs_wt_ctrl
res_interaction            <- res_list$res_interaction

# look at the summary 
summary(res_interaction)


# MA plot
plotMA(res_interaction, alpha = 0.05, ylim = c(-5, 5), main = "res_interaction")


# volcano plots
make_volcano <- function(res_obj, title_text, padj_cut = 0.05, lfc_cut = 1) {
  df <- as.data.frame(res_obj) |>
    dplyr::filter(!is.na(padj), !is.na(log2FoldChange)) |>
    dplyr::mutate(
      neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
      status = dplyr::case_when(
        padj < padj_cut & log2FoldChange >= lfc_cut  ~ "Up",
        padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
        TRUE                                         ~ "NS"
      )
    )
  
  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
    geom_point(alpha = 0.65, size = 1.3) +
    scale_color_manual(
      values = c(Up = "#d73027", Down = "#4575b4", NS = "grey75"),
      name = "Regulation"
    ) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey40") +
    labs(
      title = title_text,
      x = expression(log[2] ~ "Fold Change"),
      y = expression(-log[10] ~ "(adjusted p-value)")
    ) +
    theme_minimal(base_size = 11)
}

volcano_res_interaction <- make_volcano(res_interaction, "res_interaction")
volcano_res_interaction


# do a VST (variance stabilizing transformation)
vsd <- vst(dds, blind = TRUE)

# Top 20 highest mean normalized count genes (no[cite: 2]!)
select <- order(rowMeans(counts(dds, normalized = TRUE)), decreasing = TRUE)[1:20]

# Sample annotation aligned to colnames(dds)
df <- as.data.frame(colData(dds)[, "Group", drop = FALSE])
rownames(df) <- colnames(dds)



pheatmap(
  assay(vsd)[select, ],
  cluster_rows = FALSE,
  show_rownames = TRUE,
  cluster_cols = FALSE,
  annotation_col = df,
  main = "Heatmap: VST (vsd) - Top 20 Genes"
)




# Calculate Euclidean sample-to-sample distances on VST-transformed counts
sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)

# Set matching row and column names so pheatmap aligns annotation_col cleanly
sample_labels <- paste(vsd$Group, vsd$Sample_ID, sep = " - ")
rownames(sampleDistMatrix) <- sample_labels
colnames(sampleDistMatrix) <- sample_labels

# Annotation band for Group
annotation_df <- data.frame(
  Group = vsd$Group,
  row.names = sample_labels
)

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pheatmap(
  sampleDistMatrix,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  annotation_col = annotation_df,
  show_colnames = FALSE,
  col = colors,
  main = "Sample-to-Sample Distances (VST)"
)






# Save the plots
# 1. MA plot (base R graphics: open a device, plot, close the device)
png(
  filename = file.path("Figures", "MA_plot_res_interaction.png"),
  width = 6, height = 4, units = "in", res = 300
)
plotMA(res_interaction, alpha = 0.05, ylim = c(-5, 5), main = "res_interaction")
dev.off()

# 2. Volcano plot (ggplot object)
ggsave(
  filename = file.path("Figures", "volcano_res_interaction.png"),
  plot = volcano_res_interaction,
  width = 6, height = 4, dpi = 300, bg = "white"
)

# 3. Heatmap of top 20 genes (pheatmap)
ph_top20 <- pheatmap(
  assay(vsd)[select, ],
  cluster_rows = FALSE,
  show_rownames = TRUE,
  cluster_cols = FALSE,
  annotation_col = df,
  main = "Heatmap: VST (vsd) - Top 20 Genes",
  silent = TRUE
)
ggsave(
  filename = file.path("Figures", "heatmap_top20_vst.png"),
  plot = ph_top20$gtable,
  width = 8, height = 6, dpi = 300, bg = "white"
)

# 4. Sample-to-sample distance heatmap (pheatmap)
ph_dist <- pheatmap(
  sampleDistMatrix,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  annotation_col = annotation_df,
  show_colnames = FALSE,
  col = colors,
  main = "Sample-to-Sample Distances (VST)",
  silent = TRUE
)
ggsave(
  filename = file.path("Figures", "sample_distances_vst.png"),
  plot = ph_dist$gtable,
  width = 11, height = 6, dpi = 300, bg = "white"
)




