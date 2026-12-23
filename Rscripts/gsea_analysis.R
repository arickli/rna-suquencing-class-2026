
# set working directory to source file location

# create folders if they are not yet present
folders <- c("Input", "Output", "Figures")

for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    message("Created folder: ", folder)
  }
}


library(ggplot2)
library(enrichit)
library(org.Mm.eg.db)
library(DESeq2)
library(dplyr)
library(GO.db)
library(tidyr)

# Load the previous results list
dds <- readRDS("Output/dds.rds")
res_list <- readRDS("Output/deseq2_res_list.rds")
ego_results <- readRDS("Output/ego_results_BP.rds")

# Restore individual variables
res_wt_case_vs_ctrl        <- res_list$wt_case_vs_ctrl
res_dko_case_vs_ctrl       <- res_list$dko_case_vs_ctrl
res_dko_case_vs_wt_case    <- res_list$dko_case_vs_wt_case
res_dko_control_vs_wt_ctrl <- res_list$dko_control_vs_wt_ctrl
res_interaction            <- res_list$res_interaction



# 1. Build GO Biological Process gene sets (named list: term -> Ensembl IDs), once
go_df <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys    = keys(org.Mm.eg.db, keytype = "ENSEMBL"),
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "ENSEMBL"
)

go_bp <- unique(go_df[go_df$ONTOLOGYALL == "BP" & !is.na(go_df$GOALL),
                      c("GOALL", "ENSEMBL")])

gene_sets_bp <- split(go_bp$ENSEMBL, go_bp$GOALL)

# 2. Helper: build a ranked named vector from a DESeq2 result
get_ranked_stat <- function(res_obj) {
  res_df <- as.data.frame(res_obj)
  ranked <- res_df$stat
  names(ranked) <- sub("\\..*$", "", rownames(res_df))
  ranked <- ranked[!is.na(ranked) & !is.na(names(ranked))]
  ranked <- ranked[!duplicated(names(ranked))]
  sort(ranked, decreasing = TRUE)
}

# 3. Run enrichit::gsea() for every comparison
gsea_results <- lapply(names(res_list), function(nm) {
  message("Running GSEA: ", nm)
  gsea(
    geneList  = get_ranked_stat(res_list[[nm]]),
    gene_sets = gene_sets_bp,
    minGSSize = 10,
    maxGSSize = 500,
    method    = "multilevel",
    seed      = 42
  )
})
names(gsea_results) <- names(res_list)

# 4. Save and inspect
saveRDS(gsea_results, "Output/gsea_results_enrichit.rds")






# GSEA analysis
gsea_results <- readRDS("Output/gsea_results_enrichit.rds")


res_tbl <- as.data.frame(gsea_results$res_interaction)
colnames(res_tbl)
res_tbl$padj <- p.adjust(res_tbl$pvalue, method = "BH")
res_tbl$Description <- unname(Term(res_tbl$ID))

sig <- res_tbl %>%
  filter(padj < 0.05)

up_terms   <- sig %>% filter(NES > 0) %>% arrange(desc(NES))  # higher in DKO Case
down_terms <- sig %>% filter(NES < 0) %>% arrange(NES)        # lower in DKO Case

head(up_terms[,   c("Description", "NES", "padj", "setSize")], 15)
head(down_terms[, c("Description", "NES", "padj", "setSize")], 15)

top <- bind_rows(
  up_terms   %>% slice_head(n = 10),
  down_terms %>% slice_head(n = 10)
)

ggplot(top, aes(x = NES, y = reorder(Description, NES), fill = NES > 0)) +
  geom_col() +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                    labels = c("Down", "Up"), name = "Direction") +
  labs(x = "NES", y = NULL, title = "Top GSEA terms") +
  theme_minimal()









# gseGO



library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(ggplot2)
library(ggridges)   # needed for ridgeplot()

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

save_fig <- function(plot_obj, filename, width = 8, height = 6) {
  ggsave(file.path(gsea_dir, filename), plot = plot_obj,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
}

# 3. gseaplot2(): all terms overlaid (first 5 by rank is shown by default to keep it readable)
p2 <- gseaplot2(gse, geneSetID = seq_len(min(5, nrow(gse@result))),
                pvalue_table = TRUE,
                title = "GSEA: enriched GO BP terms (interaction)")
save_fig(p2, "gseaplot2_all_terms.png", width = 10, height = 7)

# 4. gseaplot() and gsearank(): one plot per term, all terms in gse@result
for (i in seq_len(nrow(gse@result))) {
  term <- gse@result$Description[i]
  safe <- gsub("[^A-Za-z0-9]+", "_", term)
  
  p1 <- gseaplot(gse, geneSetID = i, title = term)
  save_fig(p1, paste0("gseaplot_", i, "_", safe, ".png"))
  
  p4 <- gsearank(gse, geneSetID = i, title = term)
  save_fig(p4, paste0("gsearank_", i, "_", safe, ".png"))
}

# 5. ridgeplot(): core-gene ranking distributions
p3 <- ridgeplot(gse, showCategory = 20) +
  labs(x = "Ranking statistic (DESeq2 Wald stat, interaction)",
       title = "Ridgeplot: GSEA core genes") +
  theme(axis.text.y = element_text(size = 7))
save_fig(p3, "ridgeplot_GSEA_20.png", width = 10, height = max(6, 20 * 0.4))




