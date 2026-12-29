# RNA-seq Class 2026: Interferon Responses to *Toxoplasma gondii* in Blood

This repository contains the scripts, supplementary outputs and documentation for an RNA-seq analysis of blood samples from wild-type (WT) and *Ifnar*⁻/⁻ × *Ifngr*⁻/⁻ (double knockout, DKO) mice, uninfected or infected with *Toxoplasma gondii* (type II, strain ME-49). The raw data were obtained from Singhania et al. (2019) and reanalysed here to examine interferon-dependent biological changes during infection.

## Experimental design

Fifteen samples were analysed in four groups. Uninfected samples are referred to as *control* and infected samples as *case*.

| Genotype | Condition | Group name | Samples (n) |
|----------|-----------|------------|-------------|
| Wild type (WT) | Uninfected | `Blood_WT_Control` | 3 |
| Wild type (WT) | Infected | `Blood_WT_Case` | 5 |
| DKO (*Ifnar*⁻/⁻ × *Ifngr*⁻/⁻) | Uninfected | `Blood_DKO_Control` | 3 |
| DKO (*Ifnar*⁻/⁻ × *Ifngr*⁻/⁻) | Infected | `Blood_DKO_Case` | 4 |

## Repository structure

```
rna-sequencing-class-2026
├── README.md
├── Rscripts
│   ├── PCA.R
│   ├── count_analysis.R
│   ├── differential_expression_analysis.R
│   ├── gsea_analysis.R
│   ├── overrepresentation_analysis.R
│   └── volcano_and_hist.R
├── scripts
│   ├── fastp.slurm
│   ├── fastqc.slurm
│   ├── featureCounts.slurm
│   ├── hiast2-index.slurm
│   ├── mapping-and-sorting.slurm
│   ├── multiqc.slurm
│   └── sort_mapping_statistics.sh
└── supplementary_data
    ├── GSEA
    │   ├── gseaplot2_antigen.png
    │   ├── gseaplot2_interferon.png
    │   ├── gseaplot2_mitochondrial.png
    │   ├── gseaplot2_ribosomal.png
    │   └── gseaplot2_top10_all_terms.png
    ├── featureCounts_summary.csv
    ├── hisat2_mapping_metrics.csv
    ├── metadata.txt
    ├── multiqc_fastqc_after_fastp.csv
    ├── multiqc_fastqc_before_fastp.csv
    ├── overrepresented_sequences_alignement.txt
    └── sessionInfo_R_analysis.txt
```

### Directory contents

**`scripts/`** holds the command-line pipeline, run on an HPC cluster with SLURM:

- `fastqc.slurm`: quality control of raw reads with FastQC (v0.12.1).
- `multiqc.slurm`: aggregates FastQC reports with MultiQC (v1.19).
- `fastp.slurm`: adapter detection and quality/length trimming with fastp (v0.24.1).
- `hisat2-index.slurm`: builds the HISAT2 index for the GRCm39 mouse reference genome.
- `mapping-and-sorting.slurm`: aligns cleaned reads with HISAT2 (v2.2.1) and sorts and indexes BAM files with Samtools (v1.20).
- `featureCounts.slurm`: counts reads per gene with featureCounts (v2.0.6).
- `sort_mapping_statistics.sh`: collects mapping statistics for summary.

**`Rscripts/`** holds the R analysis, run in R (v4.6.2) with DESeq2 (v1.53.7):

- `count_analysis.R`: imports the featureCounts output, builds the DESeq2 object, runs the differential expression analysis and exports results.
- `differential_expression_analysis.R`: DE result summaries, MA plots and volcano plots for the contrasts.
- `volcano_and_hist.R`: volcano plots and p-value histograms.
- `PCA.R`: principal component analysis of the top 500 most variable VST-transformed genes.
- `overrepresentation_analysis.R`: GO Biological Process overrepresentation analysis with `enrichGO` and `compareCluster`.
- `gsea_analysis.R`: gene set enrichment analysis of GO Biological Process terms.

**`supplementary_data/`** holds QC and mapping outputs, sample metadata, and selected figures:

- `multiqc_fastqc_before_fastp.csv` and `multiqc_fastqc_after_fastp.csv`: read quality metrics before and after trimming.
- `overrepresented_sequences_alignment.txt`: BLAST identification of overrepresented sequences.
- `hisat2_mapping_metrics.csv`: alignment rates per sample.
- `featureCounts_summary.csv`: read assignment summary.
- `metadata.txt`: sample metadata and group assignments.
- `GSEA/`: GSEA enrichment plots for selected GO terms.
- `sessionInfo_R_analysis.txt`: R session and package versions.

## Methods

### Data source

Raw RNA-seq data come from Singhania et al. (2019), reference 1 below. The 15 blood samples are the WT and DKO uninfected and infected samples described above.

### Quality control and trimming

Read quality was assessed with FastQC (v0.12.1) using default settings and summarised with MultiQC (v1.19). Reads were then trimmed with fastp (v0.24.1) using default quality and length filtering, with automatic adapter detection for paired-end reads. Quality was checked again after trimming.

Overrepresented sequences were identified by BLAST against the NCBI nucleotide database (https://blast.ncbi.nlm.nih.gov/Blast.cgi) to determine their origin.

### Alignment and quantification

Cleaned reads were aligned with HISAT2 (v2.2.1) with `--rna-strandness RF` to the GRCm39 mouse reference genome (`Mus_musculus.GRCm39.dna.primary_assembly.fa.gz`) and annotation (`Mus_musculus.GRCm39.116.gtf.gz`) from Ensembl release 116. The genome and annotation checksums were compared with the published values to verify completeness. SAM files were converted to BAM, sorted by genomic coordinate and indexed with Samtools (v1.20).

Reads were counted with featureCounts (v2.0.6) in paired-end mode, counting read pairs with reverse-stranded assignment (`-s 2`) to exons. Multimapped reads were not counted, which may undercount repeats and genes with paralogues.

### Differential expression

Raw counts were imported into DESeq2 (v1.53.7) with the design `~ Group`. Genes with fewer than 10 total counts across all samples were removed. Differentially expressed genes were defined as those with an adjusted p-value below 0.05.

The genotype × condition interaction was tested with the following contrast:

$$\text{Interaction} = \left[\left(\text{DKO}_{\text{Case}} - \text{DKO}_{\text{Control}}\right) - \left(\text{WT}_{\text{Case}} - \text{WT}_{\text{Control}}\right)\right]$$

The six pairwise contrasts analysed are listed under [Results](#results).

### Sample clustering

Counts were variance-stabilised with the VST method in DESeq2, using `blind = TRUE` so the transformation is unbiased by group. Principal component analysis of the top 500 most variable VST-transformed genes was used to assess clustering by group.

### Overrepresentation analysis

Overrepresentation analysis used `enrichGO` from clusterProfiler (v4.22.1) with all tested genes as the background, the mouse annotation database `org.Mm.eg.db` (v3.24.6), Benjamini-Hochberg correction and the Biological Process ontology. Terms were considered significant at an adjusted p-value and q-value below 0.05. This analysis addresses general interferon-dependent biological changes.

Upregulated and downregulated genes were tested separately for GO Biological Process enrichment using `compareCluster` (clusterProfiler v4.22.1), with all tested genes as the background, `org.Mm.eg.db` (v3.24.6), Benjamini-Hochberg correction and a p-value cutoff of 0.05.

### Gene set enrichment analysis

GSEA was performed on all tested genes ranked by their DESeq2 Wald statistic. The analysis used the `gseGO` function of clusterProfiler (v4.22.1) with `org.Mm.eg.db` (v3.24.6), restricted to Biological Process terms with 10 to 500 genes, Benjamini-Hochberg correction, and a random seed of 42 for reproducible permutations. The number of permutations was left at the default (1000).

## Software and packages

| Package | Version |
|---------|---------|
| tidyverse | 2.0.0 |
| dplyr | 1.2.1 |
| magrittr | 2.0.5 |
| DESeq2 | 1.53.7 |
| pheatmap | 1.0.13 |
| RColorBrewer | 1.1-3 |
| readr | 2.2.0 |
| ggtext | 0.2.0 |
| tidyr | 1.3.2 |
| stringr | 1.6.0 |
| clusterProfiler | 4.22.1 |
| enrichplot | 2.0.0 |
| org.Mm.eg.db | 3.24.6 |
| ggplot2 | 4.0.4 |
| DOSE | 4.8.0 |
| ggridges | 0.5.7 |
| ggrepel | 0.9.8 |
| patchwork | 1.3.2 |

The full R session information is in `supplementary_data/sessionInfo_R_analysis.txt`.

## Reproducing the analysis

1. Run the SLURM scripts in `scripts/` in this order: `fastqc.slurm`, `multiqc.slurm`, `fastp.slurm`, `fastqc.slurm` and `multiqc.slurm` again on the trimmed reads, `hisat2-index.slurm`, `mapping-and-sorting.slurm`, `featureCounts.slurm`.
2. Run `sort_mapping_statistics.sh` to collect mapping statistics.
3. Run the R scripts in `Rscripts/` in this order: `count_analysis.R`, `differential_expression_analysis.R`, `PCA.R`, `overrepresentation_analysis.R`, `gsea_analysis.R`, `volcano_and_hist.R`.

The R scripts use `setwd()` with paths from the original machine. Change these to your own working directory before running.

## Results

The six DESeq2 contrasts are:

| Contrast name | Comparison |
|---------------|------------|
| `wt_case_vs_ctrl` | WT infected vs. WT uninfected |
| `dko_case_vs_ctrl` | DKO infected vs. DKO uninfected |
| `dko_case_vs_wt_case` | DKO infected vs. WT infected |
| `dko_control_vs_wt_ctrl` | DKO uninfected vs. WT uninfected |
| `dko_control_vs_wt_case` | DKO uninfected vs. WT infected |
| `dko_case_vs_wt_ctrl` | DKO infected vs. WT uninfected |

Key outputs are the GSEA plots in `supplementary_data/GSEA/` and the quality control and mapping tables in `supplementary_data/`.

## References

1. Singhania, A., et al. (2019). Transcriptional profiling unveils type I and II interferon networks in blood and tissues across diseases. *Nature Communications*, 10, 2887. https://doi.org/10.1038/s41467-019-10601-6

2. Ensembl release 116, *Mus musculus* GRCm39. https://www.ensembl.org

## Author

Andrin Rickli. Class project, RNA-seq Class 2026, University of Bern, 2026.
