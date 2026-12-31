
# set working directory to source file location

# create folders if they are not yet present
folders <- c("Input", "Output", "Figures")

for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    message("Created folder: ", folder)
  }
}


# gseGO
library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(ggplot2)
library(ggridges)

# 1. Ranked list from the interaction contrast (same ranking as before)
res_list        <- readRDS("Output/deseq2_res_list.rds")
res_interaction <- res_list$res_interaction

res_df       <- as.data.frame(res_interaction)
ranked_genes <- res_df$stat
names(ranked_genes) <- sub("\\..*$", "", rownames(res_df))
ranked_genes <- ranked_genes[!is.na(ranked_genes)]
ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

# 2. GSEA on GO Biological Process
set.seed(42)
gse <- gseGO(
  geneList      = ranked_genes,
  OrgDb         = org.Mm.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE
)

# save the result
saveRDS(gse, file = "Output/gse_gseGO_res_interaction_gseGO.rds")

gse <- readRDS("Output/gse_gseGO_res_interaction_gseGO.rds")

# Folder for GSEA figures
gsea_dir <- file.path("Figures", "GSEA")
if (!dir.exists(gsea_dir)) dir.create(gsea_dir, recursive = TRUE)


# create a ridge plot of the top ten Enriched GO terms
top10_nes <- gse@result |>
  arrange(desc(abs(NES))) |>
  slice_head(n = 10) |>
  pull(NES)

p3 <- ridgeplot(gse, showCategory = 10, fill = "NES") +
  scale_fill_gradient(low = "#08306b", high = "#c6dbef",
                      limits = range(top10_nes),
                      name = "NES") +
  labs(x = "Ranking statistic (DESeq2 Wald statistic, (DKO Case − DKO Control) − (WT Case − WT Control))",
       title = "Ridgeplot: GSEA core genes (top 10 by |NES|)") +
  theme(axis.text.y = element_text(size = 9))

p3

ggsave("Figures/GSEA/ridgeplot_GSEA_10.png", plot = p3,
       width = 10, height = max(6, 8 * 0.4), units = "in", dpi = 300, bg = "white")



# create a gseaplot2 plot of the top ten Enriched GO terms
# supplementary data

top10 <- gse@result |>
  arrange(desc(abs(NES))) |>
  slice_head(n = 10)


p_all <- gseaplot2(gse, geneSetID = top10$ID,
                   pvalue_table = TRUE,
                   title = "GSEA: top 10 GO BP terms by |NES| (interaction)")

ggsave(filename = "Figures/GSEA/gseaplot2_top10_all_terms.png",
       plot = p_all, width = 12, height = 12, dpi = 300, bg = "white")




# create a gseaplot2 plot for each category in the top 10 GO terms
# supplementary data

# Interferon: type I and type II
ifn_ids <- top10$ID[grepl("interferon", top10$Description)]

p_ifn <- gseaplot2(gse, geneSetID = ifn_ids, pvalue_table = TRUE,
                   title = "GSEA: interferon response terms (interaction)")

ggsave(filename = "Figures/GSEA/gseaplot2_interferon.png",
       plot = p_ifn, width = 12, height = 9, dpi = 300, bg = "white")

# Antigen processing and presentation
antigen_ids <- top10$ID[grepl("antigen processing", top10$Description)]

p_antigen <- gseaplot2(gse, geneSetID = antigen_ids, pvalue_table = TRUE,
                       title = "GSEA: antigen processing and presentation terms (interaction)")

ggsave(filename = "Figures/GSEA/gseaplot2_antigen.png",
       plot = p_antigen, width = 12, height = 9, dpi = 300, bg = "white")

# Mitochondrial translation
mito_ids <- top10$ID[grepl("mitochondrial translation", top10$Description)]

p_mito <- gseaplot2(gse, geneSetID = mito_ids, pvalue_table = TRUE,
                    title = "GSEA: mitochondrial translation (interaction)")

ggsave(filename = "Figures/GSEA/gseaplot2_mitochondrial.png",
       plot = p_mito, width = 12, height = 9, dpi = 300, bg = "white")

# Ribosomal: ribosome biogenesis and ribonucleoprotein complex biogenesis
ribo_ids <- top10$ID[grepl("ribosome biogenesis|ribonucleoprotein complex biogenesis",
                           top10$Description)]

p_ribo <- gseaplot2(gse, geneSetID = ribo_ids, pvalue_table = TRUE,
                    title = "GSEA: ribosomal biogenesis terms (interaction)")

ggsave(filename = "Figures/GSEA/gseaplot2_ribosomal.png",
       plot = p_ribo, width = 12, height = 9, dpi = 300, bg = "white")




gse@result |>
  filter(grepl("response to virus", Description)) |>
  select(Description, NES, p.adjust, setSize, rank)




nrow(gse@result)   # how many significant terms exist in total

gse@result |>
  arrange(desc(abs(NES))) |>
  mutate(nes_rank = row_number()) |>
  select(nes_rank, Description, NES, p.adjust, setSize) |>
  head(50)




gse@result |>
  arrange(desc(abs(NES))) |>
  mutate(nes_rank = row_number()) |>
  filter(grepl("response to virus|activation of innate immune response",
               Description)) |>
  select(nes_rank, Description, NES, p.adjust, setSize)
