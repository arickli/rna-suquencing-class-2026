
# set working directory to source file location

# create folders if they are not yet present
folders <- c("Input", "Output", "Figures")

for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    message("Created folder: ", folder)
  }
}



library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(ggplot2)
library(DOSE)
library(enrichplot)



# Load the DESeq2 results list
dds <- readRDS("Output/dds.rds")
res_list <- readRDS("Output/deseq2_res_list.rds")

# Restore individual variables
res_wt_case_vs_ctrl        <- res_list$wt_case_vs_ctrl
res_dko_case_vs_ctrl       <- res_list$dko_case_vs_ctrl
res_dko_case_vs_wt_case    <- res_list$dko_case_vs_wt_case
res_dko_control_vs_wt_ctrl <- res_list$dko_control_vs_wt_ctrl
res_interaction            <- res_list$res_interaction





# 1. Define the universe (all measured/filtered genes in DESeq2)
universe_ids <- unique(sub("\\..*$", "", rownames(dds)))

# 2. put in a list as it is designed to run for multiple contrasts
res_list <- list(
  res_interaction       = res_interaction
)

# Helper function to extract DE Ensembl IDs (padj < 0.05)
get_de_genes <- function(res_obj, padj_cutoff = 0.05) {
  res_df <- as.data.frame(res_obj)
  de_ids <- rownames(res_df)[!is.na(res_df$padj) & res_df$padj < padj_cutoff]
  unique(sub("\\..*$", "", de_ids))
}

# 3. Run enrichGO for all comparisons (here its only one but the function was first designed to run for multiple contrast)
ego_results <- lapply(res_list, function(res_obj) {
  de_genes <- get_de_genes(res_obj, padj_cutoff = 0.05)
  
  # Skip if a comparison has 0 DE genes to avoid errors
  if (length(de_genes) == 0) {
    message("No DE genes found for this contrast; returning NULL.")
    return(NULL)
  }
  
  enrichGO(
    gene          = de_genes,
    universe      = universe_ids,
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENSEMBL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE # Converts geneID column from Ensembl to gene symbols for easier reading
  )
})


# save the enrichGO analysis as a .rds file
saveRDS(ego_results, file = "Output/ego_results_BP.rds")

# save all non-null GO tables as TSV files
for (nm in names(ego_results)) {
  if (!is.null(ego_results[[nm]])) {
    write.table(
      as.data.frame(ego_results[[nm]]),
      file = paste0("Output/enrichGO_BP_", nm, ".tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
}



### Analysis
# load results
dds <- readRDS("Output/dds.rds")
res_list <- readRDS("Output/deseq2_res_list.rds")
ego_results <- readRDS("Output/ego_results_BP.rds")

# Folder for ORA and GO figures
ora_dir <- file.path("Figures", "ORA")
if (!dir.exists(ora_dir)) {
  dir.create(ora_dir, recursive = TRUE)
  message("Created folder: ", ora_dir)
}

# Save a plot as a PNG in Figures/ORA
save_fig <- function(plot_obj, filename, width = 10, height = 7, folder = ora_dir) {
  ggsave(
    filename = file.path(folder, filename),
    plot     = plot_obj,
    width    = width,
    height   = height,
    units    = "in",
    dpi      = 300,
    bg       = "white"
  )
}

# Shrink the text layers of an enrichment map or tree plot
shrink_text <- function(p, size) {
  for (i in seq_along(p$layers)) {
    if (grepl("Text|Label", class(p$layers[[i]]$geom)[1])) {
      p$layers[[i]]$aes_params$size <- size
    }
  }
  p
}

# ---- Enrichment results ----
ego     <- ego_results$res_interaction
ego_sim <- pairwise_termsim(ego)

# ---- Named log2FoldChange vector (gene symbols) for cnetplot ----
res_df  <- as.data.frame(res_interaction)
ens_ids <- sub("\\..*$", "", rownames(res_df))

sym_map <- mapIds(
  org.Mm.eg.db,
  keys      = unique(ens_ids),
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

fc_vec <- res_df$log2FoldChange
names(fc_vec) <- sym_map[ens_ids]
fc_vec <- fc_vec[!is.na(names(fc_vec)) & !is.na(fc_vec)]
fc_vec <- fc_vec[!duplicated(names(fc_vec))]

# ---- Plots and saving ----

# 1. Barplot
p_bar <- barplot(ego, showCategory = 10) +
  ggtitle("GO Barplot")
save_fig(p_bar, "GO_barplot_res_interaction_BP.png", width = 10, height = 6)

# 2. Dotplot
p_dot <- dotplot(ego, showCategory = 10) +
  ggtitle("GO Dotplot")
save_fig(p_dot, "GO_dotplot_res_interaction_BP.png", width = 10, height = 6)

# 3. Gene-concept network
p_cnet <- cnetplot(
  ego,
  showCategory = 5,
  foldChange   = fc_vec,
  circular     = FALSE,
  colorEdge    = TRUE
) + ggtitle("GO Gene-Concept Network: WT Case vs. WT Control")
save_fig(p_cnet, "cnetplot_wt_case_vs_ctrl_BP.png", width = 12, height = 9)

# 4. Enrichment map
set.seed(42)
p_emap <- emapplot(
  ego_sim,
  showCategory = 15,
  color        = "p.adjust",
  layout       = "nicely"
) +
  ggtitle("GO Enrichment Map: res_interaction") +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0.5),
    legend.position = "right"
  )
p_emap <- shrink_text(p_emap, size = 3.5)
save_fig(p_emap, "GO_emapplot_res_interaction_15_BP.png", width = 10, height = 8)

# 5. Tree plot
p_tree <- treeplot(
  ego_sim,
  showCategory      = 15,
  label_format      = 100,
  fontsize_tiplab   = 3.5,
  fontsize_cladelab = 3.5,
  hexpand           = 0.3,
  cladelab_offset   = 8
) +
  ggtitle("GO Treeplot")
save_fig(p_tree, "GO_treeplot_res_interaction_15_BP.png", width = 12, height = 8)

# cnet plot of selected GO terms
terms_of_interest <- c(
  "activation of innate immune response",
  "response to type II interferon",
  "response to interferon-beta",
  "response to virus"
)

# Keep only the selected terms in the enrichment result
ego_sub <- ego
ego_sub@result <- ego@result[ego@result$Description %in% terms_of_interest, ]

# Check that all four terms were found
missing_terms <- setdiff(terms_of_interest, ego_sub@result$Description)
if (length(missing_terms) > 0) {
  warning("Not found in the enrichment result: ", paste(missing_terms, collapse = ", "))
}

p_cnet_sel <- cnetplot(
  ego_sub,
  showCategory = nrow(ego_sub@result),
  foldChange   = fc_vec,
  circular     = FALSE,
  colorEdge    = TRUE
) +
  ggtitle("GO Gene-Concept Network: selected terms")

save_fig(p_cnet_sel, "cnetplot_selected_terms_BP.png", width = 12, height = 9)  



# compareCluster analysis of up and down regulated GO genes
res_df <- as.data.frame(res_interaction)
res_df$ensembl <- sub("\\..*$", "", rownames(res_df))

sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]
up_ids   <- unique(sig$ensembl[sig$log2FoldChange > 0])
down_ids <- unique(sig$ensembl[sig$log2FoldChange < 0])

# Background: all genes that were tested
universe <- unique(res_df$ensembl[!is.na(res_df$pvalue)])


ck <- compareCluster(
  geneClusters  = list(Up = up_ids, Down = down_ids),
  fun           = "enrichGO",
  OrgDb         = org.Mm.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  universe      = universe,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  readable      = TRUE
)

dotplot(ck, showCategory = 10) + ggtitle("GO enrichment: up vs down")
barplot(ck, showCategory = 10) + ggtitle("GO enrichment: up vs down")


# Step	Reason	Genes explained	Remaining
# 1	Start: up-regulated genes in the DESeq2 summary	—	3,005
# 2	Ensembl ID has no entry in org.Mm.eg.db (likely Ensembl release mismatch or retired IDs)	−586	2,419
# 3	Entrez ID exists but has no GO annotation in any ontology (typically ncRNAs and pseudogenes)	−178	2,241
# 4	Has GO annotation, but none in biological process (only MF or CC)	−55	2,186
# 5	not identified	+4	2,190


library(dplyr)
library(stringr)

ck_df <- as.data.frame(ck) |>
  group_by(Cluster) |>
  slice_min(p.adjust, n = 10, with_ties = FALSE) |>
  ungroup() |>
  mutate(
    GeneRatio_num = sapply(strsplit(GeneRatio, "/"),
                           function(x) as.numeric(x[1]) / as.numeric(x[2])),
    Description   = str_wrap(Description, width = 40),
    neg_log10_p   = -log10(p.adjust)
  )

p_bar_ck <- ggplot(ck_df,
                   aes(x = GeneRatio_num,
                       y = reorder(Description, GeneRatio_num),
                       fill = neg_log10_p)) +
  geom_col() +
  facet_wrap(~ Cluster, scales = "free_y") +
  scale_fill_gradient(low = "#fcbba1", high = "#b2182b",
                      name = expression(-log[10]~"(adj. p)")) +
  labs(x = "Gene ratio", y = NULL,
       title = "GO enrichment: up vs down") +
  theme_bw(base_size = 11)

save_fig(p_bar_ck, "GO_barplot_up_vs_down_sorted_GeneRatio.png", width = 12, height = 8)


p_bar_ck_padj <- ggplot(ck_df,
                        aes(x = GeneRatio_num,
                            y = reorder(Description, -p.adjust),
                            fill = neg_log10_p)) +
  geom_col() +
  facet_wrap(~ Cluster, scales = "free_y") +
  scale_fill_gradient(low = "#fcbba1", high = "#b2182b",
                      name = expression(-log[10]~"(adj. p)")) +
  labs(x = "Gene ratio", y = NULL,
       title = "GO enrichment: up vs down (sorted by adj. p)") +
  theme_bw(base_size = 11)

save_fig(p_bar_ck_padj, "GO_barplot_up_vs_down_sorted_padj.png", width = 12, height = 8)








library(dplyr)
library(tidyr)

# Long table: one row per gene per term, from the same object used for the cnetplot
gene_long <- as.data.frame(ego_sub) |>
  select(Description, geneID) |>
  separate_rows(geneID, sep = "/") |>
  rename(term = Description, gene = geneID)

# 1. Genes for each of the four terms
genes_by_term <- gene_long |>
  group_by(term) |>
  summarise(n_genes = n(), genes = paste(sort(gene), collapse = ", "))
genes_by_term

# 2. All unique genes shown in the plot
cnet_genes <- sort(unique(gene_long$gene))
length(cnet_genes)

# 3. "Bridge" genes that connect two or more of the terms
bridge_genes <- gene_long |>
  count(gene, name = "n_terms") |>
  filter(n_terms > 1) |>
  arrange(desc(n_terms))
bridge_genes$log2FC <- fc_vec[bridge_genes$gene]

write.table(bridge_genes, "Output/cnetplot_selected_bridge_genes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)






library(readr)
library(ggtext)

defence_genes <- c(
  "Nos2", "Gbp2", "Gbp2b", "Gbp3", "Gbp5",
  "Gbp6", "Gbp7", "Gbp8", "Igtp", "Irgm1", "Irgm2"
)

plot_df <- bridge_genes %>%
  select(gene, log2FC) %>%
  mutate(
    highlight = ifelse(
      gene %in% defence_genes,
      "Defence genes",
      "Other genes"
    ),
    gene = reorder(gene, log2FC)
  )

plot_df <- plot_df %>%
  mutate(
    gene_label = ifelse(
      highlight == "Defence genes",
      paste0(
        "<span style='color:#E67E22; font-weight:bold;'>",
        gene,
        "</span>"
      ),
      as.character(gene)
    )
  )

p_bridge <- ggplot(
  plot_df,
  aes(x = log2FC, y = gene, fill = highlight)
) +
  geom_col(width = 0.75) +
  geom_vline(
    xintercept = 0,
    color = "black",
    linewidth = 0.4
  ) +
  scale_fill_manual(
    values = c(
      "Defence genes" = "#E67E22",
      "Other genes" = "grey75"
    )
  ) +
  scale_y_discrete(
    labels = setNames(plot_df$gene_label, plot_df$gene)
  ) +
  labs(
    title = "Expression changes of selected bridge genes",
    x = "log2 fold change",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.y = ggtext::element_markdown(size = 7),
    axis.text.x = element_text(size = 9),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "top"
  )

ggsave(
  "Figures/bridge_genes_log2FC_highlighted.png",
  p_bridge,
  width = 6,
  height = 12,
  dpi = 300,
  bg = "white"
)
