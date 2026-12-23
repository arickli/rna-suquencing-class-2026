
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("DESeq2")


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

counts <- read.delim(
  "Input/gene_counts.txt",
  comment.char = "#",
  row.names = 1,
  check.names = FALSE
)

metadata <- read.table("Input/metadata.txt", header = TRUE)

# rename the colnames
counts %<>% select(-c("Chr", "Start", "End", "Strand", "Length", ))
colnames(counts) <- sub("\\.sorted\\.bam$", "", basename(colnames(counts)))

metadata$Sample %in% colnames(counts)
metadata$Sample == colnames(counts)

# reorders the counts data in the order of the metadata
counts <- counts[, metadata$Sample]

# create Sample_ID
metadata <- metadata %>%
  group_by(Group) %>%
  mutate(Sample_ID = paste0(Group, "_", row_number())) %>%
  ungroup()

# save new matadata
# write.table(
#   metadata,
#   file = "Output/metadata_clean.txt",
#   sep = "\t",
#   quote = FALSE,
#   row.names = FALSE
# )


# Change colnames of counts to the Sample_ID
colnames(counts) <- metadata$Sample_ID

# prepare metadata for DESeq2 analysis
coldata <- as.data.frame(metadata)
rownames(coldata) <- coldata$Sample_ID
coldata$Group <- factor(coldata$Group)
coldata$Group <- relevel(coldata$Group, ref = "Blood_WT_Control")

# build the DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(counts),
  colData = coldata,
  design = ~ Group
)

# Keep genes with at least 10 counts across at least 3 samples (smallest group size)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

dds$Group

# run DESeq analysis (Run size factor estimation, dispersion estimation, and statistical testing)
dds <- DESeq(dds)


# RESULTS
resultsNames(dds)

# 1. WT Case vs. WT Control (baseline = Blood_WT_Control)
res_wt_case_vs_ctrl <- results(
  dds,
  contrast = c("Group", "Blood_WT_Case", "Blood_WT_Control")
)

# 2. DKO Case vs. DKO Control (baseline = Blood_DKO_Control)
res_dko_case_vs_ctrl <- results(
  dds,
  contrast = c("Group", "Blood_DKO_Case", "Blood_DKO_Control")
)

# 3. DKO Case vs. WT Case (genotype effect in Case)
res_dko_case_vs_wt_case <- results(
  dds,
  contrast = c("Group", "Blood_DKO_Case", "Blood_WT_Case")
)

# 4. DKO Control vs. WT Control (baseline genotype difference)
res_dko_control_vs_wt_ctrl <- results(
  dds,
  contrast = c("Group", "Blood_DKO_Control", "Blood_WT_Control")
)

# 5. res interaction difference of differences ( (DKO_Case − DKO_Control) − (WT_Case − WT_Control) )
res_interaction <- results(
  dds,
  contrast = list(
    c("Group_Blood_DKO_Case_vs_Blood_WT_Control"),
    c("Group_Blood_DKO_Control_vs_Blood_WT_Control",
      "Group_Blood_WT_Case_vs_Blood_WT_Control")
  ),
  alpha = 0.05
)

#Save results
saveRDS(dds, file = "Output/dds.rds")

res_list <- list(
  wt_case_vs_ctrl        = res_wt_case_vs_ctrl,
  dko_case_vs_ctrl       = res_dko_case_vs_ctrl,
  dko_case_vs_wt_case    = res_dko_case_vs_wt_case,
  dko_control_vs_wt_ctrl = res_dko_control_vs_wt_ctrl,
  res_interaction        = res_interaction
)

saveRDS(res_list, file = "Output/deseq2_res_list.rds")



