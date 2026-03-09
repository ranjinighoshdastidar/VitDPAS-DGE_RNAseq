# VitDPAS-DGE_RNAseq

Differential gene expression analysis and data integration from RNA-seq data
for the VitDPAS longitudinal vitamin D supplementation study.

Part of a multi-repository analytical pipeline:
- **VitDPAS-DGE_RNAseq** ← you are here
- [VitDPAS-Classification](https://github.com/ranjinighoshdastidar/VitDPAS-Classification)
- [VitDPAS-Modeling](https://github.com/ranjinighoshdastidar/VitDPAS-Modeling)

## Study Overview

The VitDPAS cohort received three independent oral vitamin D3 bolus
supplementation episodes at approximately day 0, day 28, and day 56,
with blood drawn before and after each episode (d0/d1, d28/d29, d56/d57)
and at day 84. Whole-blood RNA-seq was profiled at all seven time points
in 41 participants.

## Repository Contents

| File | Description |
|------|-------------|
| `Differential_Gene_Expression_Analysis.R` | DGE pipeline using edgeR with paired GLM-QL design |
| `File_Prep_and_Visualisation.R` | Data integration and visualisation |

## Input Files Required

The following data files are required to run the scripts.
They are not included in this repository (see Data Availability).

**Differential_Gene_Expression_Analysis.R**
- `d0-d84_raw.xlsx`   Raw RNA-seq read counts for all participants across 7 time points
- `met.csv`           Anonymisation translation file (sample ID mapping)
- `Order.csv`         Sample ordering metadata

**File_Prep_and_Visualisation.R**
- `normalized.xlsx`          TMM-normalised CPM matrix (output of DGE script)
- `d0-d1_stats.xlsx`         DGE statistics for d0 vs d1
- `d28-d29_stats.xlsx`       DGE statistics for d28 vs d29
- `d56-d57_stats.xlsx`       DGE statistics for d56 vs d57
- `d0-d28_stats.xlsx`        DGE statistics for d0 vs d28
- `d0-d56_stats.xlsx`        DGE statistics for d0 vs d56
- `d0-d84_stats.xlsx`        DGE statistics for d0 vs d84
- `TF_list.xlsx`             Human transcription factor reference list
- `TR_d0d1.xlsx`             Transcription regulator genes: d0-d1
- `TR_d0d28.xlsx`            Transcription regulator genes: d0-d28
- `TR_d0d56.xlsx`            Transcription regulator genes: d0-d56
- `TR_d0d84.xlsx`            Transcription regulator genes: d0-d84

## Output Files

- `d084_final.xlsx`                      Full DGE results across all comparisons
- `normalized.xlsx`                      TMM-normalised CPM matrix
- `normalized_combined.xlsx`             Merged CPM + statistics across all comparisons
- `Venn_diagrams/Venn_Overlaps_All.xlsx` Gene overlap matrices
- MDS plots, volcano plots, MA plots, gene trajectory plots (PNG + SVG)

## Software Requirements

- R version 4.4.2

Install all required packages by running the following in R:
```r
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("edgeR")   # version 4.0.16
BiocManager::install("limma")
install.packages(c("readxl", "writexl", "openxlsx", "tidyverse",
                   "reshape2", "readr", "ggplot2", "ggrepel",
                   "dplyr", "ggvenn", "eulerr", "svglite"))
```

## How to Run

Run the two scripts in order. Both must be run from the directory
containing all required input files.

**Step 1 — Differential Gene Expression Analysis**

Open R or RStudio. Set your working directory to the folder containing
your data files, then run:
```r
setwd("/path/to/your/data/folder")
source("Differential_Gene_Expression_Analysis.R")
```

This will:
- Filter to protein-coding genes and apply TMM normalisation
- Run 6 paired GLM-QL comparisons (3 short-term replicates, 3 long-term)
- Apply glmTreat with |log2FC| > log2(1.1) and FDR < 0.05 (Benjamini-Hochberg)
- Export d084_final.xlsx and normalized.xlsx
- Generate MDS plots

**Step 2 — Data Integration and Visualisation**

Once Step 1 is complete, run:
```r
source("File_Prep_and_Visualisation.R")
```

This will:
- Merge normalised CPM with DGE statistics from all 6 comparisons
- Annotate genes as transcription factors using TF_list.xlsx
- Generate 6 Venn/Euler diagrams of gene overlaps
- Generate volcano plots, MA plots, and gene trajectory plots

## Data Availability

Raw RNA-seq count data and participant metadata are available from the
corresponding author upon reasonable request. RNA-seq data will be
deposited in the NCBI Gene Expression Omnibus (GEO) upon acceptance
of the manuscript.

## Citation

[Citation to be added upon publication]

## License

MIT License. See LICENSE file for details.
