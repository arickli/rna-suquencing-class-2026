# ==========================================================
# Figures:
#   1. Volcano plot (interaction term) with bridge and defence genes labelled
#   2. ORA vs GSEA side-by-side comparison
#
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

# Bridge genes = genes shared by two or more of the four cnetplot terms
# (written by the ORA script)
bridge_tbl <- read.delim("Output/cnetplot_selected_bridge_genes.tsv",
                         stringsAsFactors = FALSE)

defence_genes <- c("Nos2", "Gbp2", "Gbp2b", "Gbp3", "Gbp5", "Gbp6", "Gbp7",
                   "Gbp8", "Igtp", "Irgm1", "Irgm2")
bridge_genes  <- unique(bridge_tbl$gene)

# Defence genes should be a subset of bridge genes; report any that are not
not_in_bridge <- setdiff(defence_genes, bridge_genes)
if (length(not_in_bridge) > 0) {
  message("Defence genes not in the bridge set: ",
          paste(not_in_bridge, collapse = ", "))
}

defence_genes <- defence_genes[!(defence_genes %in% not_in_bridge)]

# ==========================================================
# 1. VOLCANO PLOT: bridge and defence genes labelled
# ==========================================================

volcano_df <- as.data.frame(res_interaction) |>
  rownames_to_column("ensembl_version") |>
  filter(!is.na(padj), !is.na(log2FoldChange)) |>
  mutate(ensembl = sub("\\..*$", "", ensembl_version))

# Map Ensembl IDs to gene symbols (bridge and defence sets use symbols)
ids <- unique(volcano_df$ensembl)
sym <- AnnotationDbi::mapIds(org.Mm.eg.db, keys = ids, column = "SYMBOL",
                             keytype = "ENSEMBL", multiVals = "first")
volcano_df$symbol <- unname(sym[volcano_df$ensembl])

volcano_df <- volcano_df |>
  mutate(
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    category = case_when(
      symbol %in% defence_genes ~ "Defence gene",
      symbol %in% bridge_genes  ~ "Bridge gene",
      TRUE                      ~ "Other"
    ),
    category = factor(category, levels = c("Other", "Bridge gene", "Defence gene"))
  ) |>
  arrange(category)   # draw highlighted genes last, so they sit on top

bridge_lab  <- filter(volcano_df, category == "Bridge gene")
defence_lab <- filter(volcano_df, category == "Defence gene")

p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(colour = category), size = 1.6, alpha = 0.7) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_text_repel(
    data = bridge_lab, aes(label = symbol),
    colour = "#5E3C99", size = 2.4,
    max.overlaps = 25, box.padding = 0.25,
    segment.colour = "grey60", min.segment.length = 0
  ) +
  geom_text_repel(
    data = defence_lab, aes(label = symbol),
    colour = "#E67E22", fontface = "bold", size = 2.9,
    max.overlaps = Inf, box.padding = 0.3,
    segment.colour = "grey60", min.segment.length = 0
  ) +
  scale_colour_manual(
    values = c("Other"        = "grey80",
               "Bridge gene"  = "#5E3C99",
               "Defence gene" = "#E67E22"),
    name = NULL
  ) +
  labs(
    title    = "Volcano plot: interaction term",
    subtitle = "Bridge genes (purple) and defence genes (orange) labelled",
    x = expression(log[2] ~ "fold change (interaction)"),
    y = expression(-log[10] ~ "(adjusted p-value)")
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")

ggsave("Figures/volcano_bridge_defence_labelled.png", p_volcano,
       width = 8, height = 7, dpi = 300, bg = "white")







volcano_df <- volcano_df |>
  mutate(
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    status = case_when(
      padj < 0.05 & log2FoldChange >=  1 ~ "Up",
      padj < 0.05 & log2FoldChange <= -1 ~ "Down",
      TRUE                               ~ "NS"
    ),
    status = factor(status, levels = c("NS", "Down", "Up")),
    is_defence_bridge = symbol %in% defence_genes & symbol %in% bridge_genes,
    is_defence_other  = symbol %in% defence_genes & !(symbol %in% bridge_genes)
  ) |>
  arrange(is_defence_bridge | is_defence_other)   # highlighted genes drawn last

defence_bridge_lab <- filter(volcano_df, is_defence_bridge)
defence_other_lab  <- filter(volcano_df, is_defence_other)

# Check that Nos2 and Gbp8 are actually in the plotted data
print(filter(volcano_df, symbol %in% c("Nos2", "Gbp8")) |>
        select(symbol, log2FoldChange, padj, status))

p_volcano_ud <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(colour = status), size = 1.3, alpha = 0.65) +
  # Defence genes in the bridge set: black ring
  geom_point(data = defence_bridge_lab, colour = "black", shape = 21,
             size = 2.8, stroke = 0.7) +
  # Defence genes outside the bridge set (Nos2, Gbp8): teal ring
  geom_point(data = defence_other_lab, colour = "purple", shape = 21,
             size = 3.2, stroke = 1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_text_repel(
    data = defence_bridge_lab, aes(label = symbol),
    colour = "black", fontface = "bold", size = 2.9,
    max.overlaps = Inf, box.padding = 0.3,
    segment.colour = "grey40", min.segment.length = 0
  ) +
  geom_text_repel(
    data = defence_other_lab, aes(label = symbol),
    colour = "purple", fontface = "bold", size = 2.9,
    max.overlaps = Inf, box.padding = 0.3,
    segment.colour = "grey40", min.segment.length = 0
  ) +
  scale_colour_manual(
    values = c(Up = "#d73027", Down = "#4575b4", NS = "grey75"),
    name = "Regulation"
  ) +
  labs(
    title    = "Volcano plot: interaction term",
    subtitle = "Black rings: defence genes in bridge set. Purple rings: defence genes outside bridge set.",
    x = expression(log[2] ~ "fold change (DKO Case − DKO Control) − (WT Case − WT Control)"),
    y = expression(-log[10] ~ "(adjusted p-value)")
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")

ggsave("Figures/volcano_defence_labelled_updown.png", p_volcano_ud,
       width = 8, height = 7, dpi = 300, bg = "white")

