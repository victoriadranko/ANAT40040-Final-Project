# Analysis of publicly available RNA-seq data from The Cancer Genome Atlas (TCGA) breast cancer cohort

An R workflow that compares ERBB2-amplified and ERBB2-non-amplified breast cancer tumours in the TCGA PanCancer Atlas cohort. Investigates differential expression via DESeq2, visualised using a PCA and heatmap, pathway enrichment via Gene Ontology, Kegg, and Reactome, as well as survival via Kaplan Meier plots and a LASSO-Cox regression model. Validates key differential expression and survival findings against an independent cohort (METABRIC). Comments are included throughout every script to provide additional context.

## Repository organisation

```
├── 00_setup.R                     # shared paths, packages, colours & functions
├── 01_data_preparation.R          # TCGA: import, clinical overview, sample matching, ERBB2 grouping
├── 02_differential_expression.R   # TCGA: DESeq2, VST, PCA, heatmap
├── 03_enrichment.R                # TCGA: GO, KEGG & Reactome enrichment of DE genes
├── 04_survival.R                  # TCGA: Overall Kaplan-Meier curves, Kaplan-Meier curves by group
├── 05_lasso_cox.R                 # TCGA: LASSO-regularised Cox model (70/30 training/test split, C-index)
├── 06_metabric_preparation.R      # METABRIC: import, sample matching, ERBB2 grouping
├── 07_validation_DESeq2.R         # METABRIC: Welch t-tests to validate TCGA DE genes
├── 08_validation_PCA.R            # METABRIC: PCA of ERBB2 status vs subtype
├── 09_validation_KMCox.R          # METABRIC: KM & Cox survival by ERBB2 status
├── run_all.R                      # runs scripts 01–09 in order
├── Final.Rproj                    # RStudio project (sets main project folder as directory)
├── brca_tcga_pan_can_atlas_2018/  # raw primary data (analysis)
├── brca_metabric/                 # raw secondary data (validation)
└── results/                       # created by the scripts (saved plots, tables, & objects)
```

## How the code works

- **`00_setup.R`** is sourced at the beginning of every script. It sets the data and results paths as well as defines shared functions for reading cBioPortal files, installing and loading packages, saving plots and tables, KM plotting, pathway enrichment and building specific matrices.
- Each script writes its plots (PNG) and tables (CSV) to its own folder by the same name in the `results/` folder. Scripts 01 and 06 only save objects, so their `results/` folders stay empty.
- Scripts pass objects to each other by saving them to a singular file (RData) per script by the same name  in `results/objects/`, and loading as needed. Scripts must therefore be run in numbered order, and not any other order, as to ensure the correct objects exist from earlier scripts to run later scripts.

## How to reproduce the analysis

1. **Requirements:** R ≥ 4.4 (RStudio optional), roughly 4 GB of free disk space (2.7 GB of data, 1 GB of results), and an internet connection (KEGG and Reactome online). Any missing CRAN and Bioconductor packages install themselves on first run. The main packages are DESeq2, pheatmap, clusterProfiler, enrichplot, org.Hs.eg.db, ReactomePA, pathview, survival, glmnet and ggplot2.
2. **Download the data.** The raw data isn't in this repo because several files are over GitHub's 100 MB limit. To get it:
   1. Open each study page on cBioPortal and click the **download icon** next to the study name.
      - BRCA TCGA PanCancer Atlas: <https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018>
      - BRCA METABRIC: <https://www.cbioportal.org/study/summary?id=brca_metabric>
   2. Move the downloaded `.tar.gz` archives into the project folder (the one containing the `.R` scripts) and extract them:
      ```bash
      tar -xzf brca_tcga_pan_can_atlas_2018.tar.gz
      tar -xzf brca_metabric.tar.gz
      ```
      Each archive extracts to a folder with the study's name. Do not rename the folders (`00_setup.R` looks for them by name).

      **If the download icon doesn't work** (cBioPortal sometimes runs with limited functionality, for example after an outage; see <https://status.cbioportal.org/>), get the necessary files from cBioPortal's official GitHub data repository, [cBioPortal/datahub](https://github.com/cBioPortal/datahub). Run this from the project folder to download only the six files the scripts need:
      ```bash
      url=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public
      for f in brca_tcga_pan_can_atlas_2018/data_clinical_patient.txt \
               brca_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt \
               brca_tcga_pan_can_atlas_2018/data_cna.txt \
               brca_metabric/data_clinical_patient.txt \
               brca_metabric/data_mrna_illumina_microarray_zscores_ref_diploid_samples.txt \
               brca_metabric/data_cna.txt; do
        curl -L --create-dirs -o "$f" "$url/$f"
      done
      ```
   3. Check that these files exist. They are the only ones the scripts read, so the rest can be deleted to save space:
      | Necessary Data Files |
      |---|
      | `brca_tcga_pan_can_atlas_2018/data_clinical_patient.txt` | 
      | `brca_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt` | 
      | `brca_tcga_pan_can_atlas_2018/data_cna.txt` |
      | `brca_metabric/data_clinical_patient.txt` |
      | `brca_metabric/data_mrna_illumina_microarray_zscores_ref_diploid_samples.txt` |
      | `brca_metabric/data_cna.txt` |
3. **Run the workflow** in its entirety with the project folder as the working directory (open `Final.Rproj` prior to any scripts to set this):
   ```r
   source("run_all.R")
   ```
   The full run takes approximately 10 minutes. Individual scripts for different preparation and analysis steps can also be run one at a time (remember: only in numeric order). 
4. **Outputs** appear in `results/`. For tests which use a random seed, such as the LASSO train/test split and cross-validation, a fixed random seed has been included to ensure exact results are reproducible.
