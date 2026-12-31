# RNA-seq Class 2026: Interferon Responses to *Toxoplasma gondii* in Blood

This repository contains the scripts, supplementary outputs and documentation for an RNA-seq analysis of blood samples from wild-type (WT) and *Ifnar*⁻/⁻ × *Ifngr*⁻/⁻ (double knockout, DKO) mice, uninfected or infected with *Toxoplasma gondii* (type II, strain ME-49). The raw data were obtained from Singhania et al. (2019) and reanalysed here to examine interferon-dependent biological changes during infection.

## Experimental design

Fifteen samples were analysed in four groups. Uninfected samples are referred to as *control* and infected samples as *case*. Sample accessions (SRR IDs) and group assignments are listed in `supplementary_data/metadata.txt`.

| Genotype | Condition | Group name | Samples (n) |
|----------|-----------|------------|-------------|
| Wild type (WT) | Uninfected | `Blood_WT_Control` | 3 |
| Wild type (WT) | Infected | `Blood_WT_Case` | 5 |
| DKO (*Ifnar*⁻/⁻ × *Ifngr*⁻/⁻) | Uninfected | `Blood_DKO_Control` | 3 |
| DKO (*Ifnar*⁻/⁻ × *Ifngr*⁻/⁻) | Infected | `Blood_DKO_Case` | 4 |

## Repository structure

```
.
├── README.md
├── .gitignore
├── scripts
│   ├── fastqc.slurm
│   ├── multiqc.slurm
│   ├── fastp.slurm
│   ├── hisat2-index.slurm
│   ├── mapping-and-sorting.slurm
│   ├── featureCounts.slurm
│   └── sort_mapping_statistics.sh
├── Rscripts
│   ├── count_analysis.R
│   ├── differential_expression_analysis.R
│   ├── PCA.R
│   ├── overrepresentation_analysis.R
│   ├── gsea_analysis.R
│   └── volcano_and_hist.R
└── supplementary_data
    ├── GSEA
    │   ├── gseaplot2_antigen.png
    │   ├── gseaplot2_interferon.png
    │   ├── gseaplot2_mitochondrial.png
    │   ├── gseaplot2_ribosomal.png
    │   └── gseaplot2_top10_all_terms.png
    ├── featureCounts_summary.csv
    ├── hisat2_mapping_metrics.csv
    ├── metadata.txt
    ├── multiqc_fastqc_after_fastp.csv
    ├── multiqc_fastqc_before_fastp.csv
    ├── overrepresented_sequences_alignment.txt
    └── sessionInfo_R_analysis.txt
```

The raw reads, the GRCm39 reference files and the pipeline outputs (`output/`, `ref-genome/`) are not included in the repository and are excluded by `.gitignore`. The R scripts create `Input/`, `Output/` and `Figures/` inside `Rscripts/` when they run.

### Directory contents

**`scripts/`** holds the command-line pipeline, run on an HPC cluster with SLURM and Apptainer containers:

- `fastqc.slurm`: quality control of raw reads with FastQC (v0.12.1).
- `multiqc.slurm`: aggregates FastQC reports with MultiQC (v1.19).
- `fastp.slurm`: adapter detection and quality and length trimming with fastp (v0.24.1), run as a 15-task array, one task per sample.
- `hisat2-index.slurm`: unzips the GRCm39 primary assembly FASTA if needed and builds the HISAT2 index.
- `mapping-and-sorting.slurm`: aligns trimmed reads with HISAT2 (v2.2.1) and pipes the output directly into Samtools (v1.20) to produce sorted, indexed BAM files. Run as a 15-task array.
- `featureCounts.slurm`: counts read pairs per gene with featureCounts (v2.0.6).
- `sort_mapping_statistics.sh`: parses the HISAT2 summaries in the mapping job logs and writes a per-sample table with mean, median, minimum and maximum rows, plus a separate summary table.

**`Rscripts/`** holds the R analysis, run in R (v4.6.2) with DESeq2 (v1.53.7):

- `count_analysis.R`: imports the featureCounts output, builds the DESeq2 object, filters low-count genes, runs the DESeq2 model and computes the five result sets. Saves the DESeq2 object and results as `.rds` files.
- `differential_expression_analysis.R`: MA plot, volcano plot and heatmaps (top 20 genes, sample distances) for the genotype × condition interaction contrast.
- `PCA.R`: principal component analysis of VST-transformed counts.
- `overrepresentation_analysis.R`: GO Biological Process overrepresentation analysis with `enrichGO`, separate up- and downregulated analysis with `compareCluster`, and gene-concept network plots.
- `gsea_analysis.R`: gene set enrichment analysis of GO Biological Process terms, ranked by the interaction contrast.
- `volcano_and_hist.R`: volcano plot with interferon defence genes labelled, and normalised count plots for selected defence genes.

**`supplementary_data/`** holds QC and mapping outputs, sample metadata, and selected figures:

- `multiqc_fastqc_before_fastp.csv` and `multiqc_fastqc_after_fastp.csv`: read quality metrics before and after trimming.
- `overrepresented_sequences_alignment.txt`: BLAST identification of overrepresented sequences.
- `hisat2_mapping_metrics.csv`: alignment rates per sample.
- `featureCounts_summary.csv`: read assignment summary.
- `metadata.txt`: sample accessions, group assignments and sample IDs.
- `GSEA/`: GSEA enrichment plots for selected GO terms.
- `sessionInfo_R_analysis.txt`: R session and package versions.

## Methods

### Data source

Raw RNA-seq data come from Singhania et al. (2019), reference 1 below. The 15 blood samples are the WT and DKO uninfected and infected samples described above.

### Quality control and trimming

Read quality was assessed with FastQC (v0.12.1) on the raw reads, using default settings, and summarised with MultiQC (v1.19). Reads were trimmed with fastp (v0.24.1) using its default quality and length filters, with automatic adapter detection for paired-end data (`--detect_adapter_for_pe`). FastQC and MultiQC were then run again on the trimmed reads to check the result.

Overrepresented sequences reported by FastQC were identified by BLAST against the NCBI nucleotide database (https://blast.ncbi.nlm.nih.gov/Blast.cgi) to determine their origin. This BLAST step is not scripted in this repository.

### Alignment and quantification

Trimmed reads were aligned with HISAT2 (v2.2.1) using `--rna-strandness RF` to the GRCm39 mouse reference genome (`Mus_musculus.GRCm39.dna.primary_assembly.fa.gz`) and the Ensembl release 116 annotation (`Mus_musculus.GRCm39.116.gtf.gz`). The genome and annotation files were checked against published checksums before use. HISAT2 output was piped directly into `samtools sort` (v1.20), giving one coordinate-sorted, indexed BAM file per sample.

Reads were counted with featureCounts (v2.0.6) in paired-end mode (`-p --countReadPairs`), with reverse-stranded assignment (`-s 2`) to exons (`-t exon`) grouped by `gene_id`. Multimapped reads were not counted, which may undercount repeats and genes with paralogues.

### Differential expression

Counts were imported from the featureCounts output and reordered to match the sample metadata. Samples were renamed to sample IDs of the form `Blood_<genotype>_<condition>_<n>`. Genes with fewer than 10 counts summed across all samples were removed.

DESeq2 (v1.53.7) was run with the design `~ Group`, using `Blood_WT_Control` as the reference level. Differentially expressed genes were defined as those with an adjusted p-value (padj) below 0.05. For the volcano plots, genes were classed as up- or downregulated when padj < 0.05 and |log2 fold change| ≥ 1.

The five result sets are listed under [Results](#results). The genotype × condition interaction was tested with the following contrast:

$$\text{Interaction} = \left[\left(\text{DKO}_{\text{Case}} - \text{DKO}_{\text{Control}}\right) - \left(\text{WT}_{\text{Case}} - \text{WT}_{\text{Control}}\right)\right]$$

### Sample clustering and QC plots

Counts were variance-stabilised with the VST method in DESeq2 using `blind = TRUE`, so the transformation does not use group information. Principal component analysis used the 500 most variable genes (the `plotPCA` default). Two heatmaps were also drawn: one of the 20 genes with the highest mean normalised counts, and one of Euclidean sample-to-sample distances.

### Gene-level plots

The interaction contrast is shown as an MA plot and a volcano plot. Normalised counts (plus 1, log10 scale) of selected interferon-regulated genes (*Irgm1*, *Gbp5*, *Gbp2*, *Gbp2b*) are shown as boxplots per group. The volcano plot labels a curated list of interferon-inducible defence genes, including *Nos2*, guanylate-binding proteins (GBPs) and immunity-related GTPases (IRGs).

### Overrepresentation analysis

Overrepresentation analysis used `enrichGO` from clusterProfiler (v4.22.1) on the genes with padj < 0.05 for the interaction contrast. All tested genes were used as the background, with the mouse annotation database `org.Mm.eg.db` (v3.24.6), Benjamini-Hochberg correction and the Biological Process ontology. Terms were considered significant at an adjusted p-value and q-value below 0.05. This analysis addresses general interferon-dependent biological changes.

Upregulated and downregulated genes were tested separately with `compareCluster`, using the same annotation, the same background, Benjamini-Hochberg correction and a p-value cutoff of 0.05.

Genes that connect several terms in the gene-concept network of four selected terms ("activation of innate immune response", "response to type II interferon", "response to interferon-beta" and "response to virus") were defined as bridge genes. They are exported as a table and plotted by log2 fold change, with defence genes highlighted.

### Gene set enrichment analysis

GSEA was run on all tested genes ranked by the DESeq2 Wald statistic of the interaction contrast. It used the `gseGO` function of clusterProfiler (v4.22.1) with `org.Mm.eg.db` (v3.24.6), restricted to Biological Process terms with 10 to 500 genes, Benjamini-Hochberg correction and p-value cutoff 0.05. The random seed was set to 42 for reproducible results. Permutations use the clusterProfiler defaults.

## Software and packages

### R packages

R session information was recorded on Windows 11 with R 4.6.2. The full list is in `supplementary_data/sessionInfo_R_analysis.txt`.

| Package | Version |
|---------|---------|
| tidyverse | 2.0.0 |
| dplyr | 1.2.1 |
| magrittr | 2.0.5 |
| tidyr | 1.3.2 |
| stringr | 1.6.0 |
| readr | 2.2.0 |
| DESeq2 | 1.53.7 |
| pheatmap | 1.0.13 |
| RColorBrewer | 1.1-3 |
| ggplot2 | 4.0.4 |
| ggtext | 0.2.0 |
| ggrepel | 0.9.8 |
| patchwork | 1.3.2 |
| clusterProfiler | 4.22.1 |
| enrichplot | 2.0.0 |
| DOSE | 4.8.0 |
| ggridges | 0.5.7 |
| org.Mm.eg.db | 3.24.6 |
| AnnotationDbi | 1.76.1 |

### Command-line tools

| Tool | Version | Apptainer image |
|------|---------|-----------------|
| FastQC | 0.12.1 | `fastqc-0.12.1.sif` |
| MultiQC | 1.19 | `multiqc-1.19.sif` |
| fastp | 0.24.1 | `fastp_0.24.1.sif` |
| HISAT2 | 2.2.1 | `hisat2_samtools_408dfd02f175cd88.sif` |
| Samtools | 1.20 | `hisat2_samtools_408dfd02f175cd88.sif` |
| featureCounts (Subread) | 2.0.6 | `subread_2.0.6.sif` |

### Compute resources

| Script | Jobs | CPUs | Memory per CPU | Time limit |
|--------|------|------|----------------|------------|
| `fastqc.slurm` | 1 | 1 | 1000 MB | 1 h 30 min |
| `multiqc.slurm` | 1 | 1 | 1000 MB | 2 h |
| `fastp.slurm` | 15 (array) | 4 | 1000 MB | 1 h |
| `hisat2-index.slurm` | 1 | 1 | 8000 MB | 3 h |
| `mapping-and-sorting.slurm` | 15 (array) | 4 | 25 GB | 4 h |
| `featureCounts.slurm` | 1 | 4 | 1000 MB | 2 h |

All jobs ran on the `pibu_el8` partition. The SLURM scripts use absolute paths under `/data/users/arickli/rna-seq-class/`, which must be changed for another user or cluster.

## Reproducing the analysis

Raw reads for the 15 samples must be available on the cluster, and the GRCm39 primary assembly FASTA and Ensembl release 116 GTF must be downloaded to `ref-genome/`. The scripts expect the raw reads in `/data/courses/rnaseq_course/toxoplasma_de/reads_Blood`.

1. Run the SLURM scripts in `scripts/` in this order:
   1. `fastqc.slurm` on the raw reads.
   2. `multiqc.slurm` (since the same script is used in multiple steps the input and output directories have to be adjusted).
   3. `fastp.slurm`.
   4. `fastqc.slurm` again, with `DATASTORE` and `OUTDIR` pointed at the trimmed reads and a new output folder.
   5. `multiqc.slurm` again on the trimmed-read FastQC output.
   6. `hisat2-index.slurm`.
   7. `mapping-and-sorting.slurm`.
   8. `featureCounts.slurm`.
2. Run `sort_mapping_statistics.sh` from the project folder that contains `output/` to collect mapping statistics.
3. Copy `output/counts/gene_counts.txt` to `Rscripts/Input/gene_counts.txt` and `supplementary_data/metadata.txt` to `Rscripts/Input/metadata.txt`.
4. From the `Rscripts/` folder, run the R scripts in this order: `count_analysis.R`, `differential_expression_analysis.R`, `PCA.R`, `overrepresentation_analysis.R`, `gsea_analysis.R`, `volcano_and_hist.R`.

The R scripts read and write relative paths (`Input/`, `Output/`, `Figures/`), so they must be run from `Rscripts/`.

## Results

DESeq2 produced five result sets, saved as `Output/deseq2_res_list.rds`:

| Result name | Comparison |
|-------------|------------|
| `wt_case_vs_ctrl` | WT infected vs. WT uninfected |
| `dko_case_vs_ctrl` | DKO infected vs. DKO uninfected |
| `dko_case_vs_wt_case` | DKO infected vs. WT infected |
| `dko_control_vs_wt_ctrl` | DKO uninfected vs. WT uninfected |
| `res_interaction` | Genotype × condition interaction (see Methods) |

The interaction contrast is the basis for the overrepresentation analysis, GSEA and most figures.

Key figures are written to `Figures/` and the selected ones are copied to `supplementary_data/`:

- `PCA_vst.png`: PCA of VST-transformed counts (`PCA.R`).
- `MA_plot_res_interaction.png`, `volcano_res_interaction.png`, `heatmap_top20_vst.png` and `sample_distances_vst.png` (`differential_expression_analysis.R`).
- `Figures/ORA/`: GO barplot, dotplot, gene-concept network, enrichment map, treeplot, and up- vs. downregulated plots (`overrepresentation_analysis.R`).
- `bridge_genes_log2FC_highlighted.png` (`overrepresentation_analysis.R`).
- `volcano_defence_labelled_updown.png`, `defence_genes_boxplot.png` and `defence_genes_boxplot_horizontal.png` (`volcano_and_hist.R`).
- `Figures/GSEA/`: ridgeplot of the top 10 terms and gseaplot2 plots for the top terms and for interferon, antigen presentation, mitochondrial translation and ribosome biogenesis (`gsea_analysis.R`). Copies of the gseaplot2 figures are in `supplementary_data/GSEA/`.

The quality control and mapping tables are in `supplementary_data/`.

## References

1. Singhania, A., et al. (2019). Transcriptional profiling unveils type I and II interferon networks in blood and tissues across diseases. *Nature Communications*, 10, 2887. https://doi.org/10.1038/s41467-019-10601-6

2. Ensembl release 116, *Mus musculus* GRCm39. https://www.ensembl.org

## Author

Andrin Rickli. Class project, RNA-seq Class 2026, University of Bern, 2026.
