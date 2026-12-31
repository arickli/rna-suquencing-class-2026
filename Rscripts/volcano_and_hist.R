# ==========================================================
# Figures:
#   1. Volcano plot (interaction term) with bridge and defence genes labelled

# Run from the project folder that contains Input/, Output/ and Figures/.
# Requires the objects written by the DE, ORA and GSEA scripts.
# ==========================================================

library(tidyverse)
library(ggrepel)
library(patchwork)
library(clusterProfiler)
library(org.Mm.eg.db)

dir.create("Figures", showWarnings = FALSE)

# ---- Load saved objects ----
res_list        <- readRDS("Output/deseq2_res_list.rds")
res_interaction <- res_list$res_interaction
ego             <- readRDS("Output/ego_results_BP.rds")$res_interaction
gse             <- readRDS("Output/gse_gseGO_res_interaction_gseGO.rds")

defence_genes <- c("Nos2", "Gbp2", "Gbp2b", "Gbp3", "Gbp5", "Gbp6", "Gbp7",
                   "Gbp8", "Igtp", "Irgm1", "Irgm2")

defence_genes <- c(
  "Nos2",
  # Guanylate-binding proteins (GBPs)
  "Gbp1", "Gbp2", "Gbp2b", "Gbp3", "Gbp4", "Gbp5",
  "Gbp6", "Gbp7", "Gbp8", "Gbp9", "Gbp10", "Gbp11",
  # Immunity-related GTPases (IRGs)
  "Igtp", "Irgm1", "Irgm2", "Irgm3",
  "Irgm4", "Irgm5", "Irgm6", "Irgm7",
  "Irga6", "Irga8", "Irga9", "Irga10",
  "Irgb6", "Irgb10", "Irgb3", "Irgb2",
  "Irgc1"
)


# Convert Ensembl IDs to gene symbols
gene_annotation <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = unique(sub("\\..*$", "", rownames(res_interaction))),
  keytype = "ENSEMBL",
  columns = "SYMBOL"
) |>
  filter(!is.na(SYMBOL)) |>
  distinct(ENSEMBL, .keep_all = TRUE)

volcano_df <- as.data.frame(res_interaction) |>
  rownames_to_column("ensembl_version") |>
  filter(!is.na(padj), !is.na(log2FoldChange)) |>
  mutate(ensembl = sub("\\..*$", "", ensembl_version)) |>
  left_join(gene_annotation, by = c("ensembl" = "ENSEMBL")) |>
  rename(symbol = SYMBOL)

volcano_df <- volcano_df |>
  mutate(
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    status = case_when(
      padj < 0.05 & log2FoldChange >=  1 ~ "Up",
      padj < 0.05 & log2FoldChange <= -1 ~ "Down",
      TRUE                               ~ "NS"
    ),
    status = factor(status, levels = c("NS", "Down", "Up")),
    is_defence = symbol %in% defence_genes
  )

# Report any defence genes that are missing from the plotted data
missing_defence <- setdiff(defence_genes, volcano_df$symbol)
if (length(missing_defence) > 0) {
  message("Defence genes not found in the data: ",
          paste(missing_defence, collapse = ", "))
}

defence_df <- filter(volcano_df, is_defence)

print(filter(volcano_df, symbol %in% defence_genes) |>
        select(symbol, log2FoldChange, padj, status))

set.seed(1)  # fixes label placement so the figure is reproducible

p_volcano_ud <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(colour = status), size = 1.3, alpha = 0.65) +
  
  # All defence genes: black rings, regardless of significance
  geom_point(
    data = defence_df,
    colour = "black",
    shape = 21,
    fill = NA,
    size = 3.2,
    stroke = 1.1
  ) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  
  # Label all defence genes, including non-significant ones
  geom_text_repel(
    data = defence_df,
    aes(label = symbol),
    colour = "black",
    fontface = "bold",
    size = 2.9,
    max.overlaps = Inf,
    point.padding = 0.2,     # keeps labels clear of the rings
    box.padding = 0.5,
    force = 3,               # pushes overlapping labels further apart
    force_pull = 0.5,
    segment.colour = "grey15",
    segment.size = 0.7,
    min.segment.length = 0
  ) +
  
  scale_colour_manual(
    values = c(Up = "#d73027", Down = "#4575b4", NS = "grey75"),
    name = "Regulation"
  ) +
  
  labs(
    title = "Volcano plot: interaction term",
    subtitle = "Black rings and labels: all defence genes.",
    x = expression(log[2] ~ "fold change (DKO Case − DKO Control) − (WT Case − WT Control)"),
    y = expression(-log[10] ~ "(adjusted p-value)")
  ) +
  
  theme_classic(base_size = 11) +
  theme(legend.position = "top")

p_volcano_ud

ggsave(
  "Figures/volcano_defence_labelled_updown.png",
  p_volcano_ud,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)




# hist 

library(DESeq2)
library(AnnotationDbi)
library(tidyverse)
library(scales)

genes_of_interest <- c("Irgm1", "Gbp5", "Gbp2", "Gbp2b")

group_levels <- c("Blood_WT_Control", "Blood_WT_Case",
                  "Blood_DKO_Control", "Blood_DKO_Case")

group_colours <- c(
  "Blood_WT_Control"  = "#F8A09A",
  "Blood_WT_Case"     = "#A3C94E",
  "Blood_DKO_Control" = "#4FD6D6",
  "Blood_DKO_Case"    = "#D4A0FA"
)

# 1. Size-factor-normalised counts from the DESeq2 object
norm_counts <- counts(dds, normalized = TRUE)

# 2. Map Ensembl IDs to gene symbols
symbols <- mapIds(org.Mm.eg.db,
                  keys      = rownames(norm_counts),
                  keytype   = "ENSEMBL",
                  column    = "SYMBOL",
                  multiVals = "first")

# 3. Sample-to-group lookup
sample_info <- tibble(
  sample = colnames(dds),
  group  = as.character(dds$Group)
)

# 4. Long format for the four genes
plot_df <- as_tibble(norm_counts, rownames = "ensembl") %>%
  mutate(gene = unname(symbols[ensembl])) %>%
  dplyr::filter(gene %in% genes_of_interest) %>%
  dplyr::select(gene, everything(), -ensembl) %>%
  pivot_longer(-gene, names_to = "sample", values_to = "norm_count") %>%
  left_join(sample_info, by = "sample") %>%
  mutate(
    gene  = factor(gene, levels = genes_of_interest),
    group = factor(group, levels = group_levels)
  )

# Sanity checks: every gene should be found, with 15 samples each
setdiff(genes_of_interest, as.character(plot_df$gene))  # should be character(0)
table(plot_df$gene)                                     # should be 15 per gene

# 5. Plot
p <- ggplot(plot_df, aes(x = group, y = norm_count + 1, fill = group)) +
  geom_boxplot(outlier.shape = NA, colour = "grey20",
               linewidth = 0.6, width = 0.6) +
  geom_jitter(width = 0.08, height = 0, size = 3, colour = "black") +
  facet_wrap(~ gene, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = group_colours, guide = "none") +
  scale_y_log10(labels = label_number(accuracy = 1, big.mark = "")) +
  labs(
    x        = NULL,
    y        = "Normalized Counts + 1 (log10 scale)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x   = element_text(angle = 45, hjust = 1),
    strip.text    = element_text(size = 14),
    plot.subtitle = element_text(size = 12),
    legend.position = "none"
  )

print(p)

ggsave("Figures/defence_genes_boxplot.png", p, width = 13, height = 6, dpi = 300)





# horizontally
p <- ggplot(plot_df, aes(x = group, y = norm_count + 1, fill = group)) +
  geom_boxplot(outlier.shape = NA, colour = "grey20",
               linewidth = 0.6, width = 0.6) +
  geom_jitter(width = 0.08, height = 0, size = 3, colour = "black") +
  facet_wrap(~ gene, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = group_colours, guide = "none") +
  scale_y_log10(labels = label_number(accuracy = 1, big.mark = "")) +
  labs(
    x        = NULL,
    y        = "Normalized Counts + 1 (log10 scale)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1),
    strip.text      = element_text(size = 14),
    plot.subtitle   = element_text(size = 12),
    legend.position = "none"
  )

print(p)

ggsave("Figures/defence_genes_boxplot_horizontal.png", p, width = 5, height = 18, dpi = 300)
