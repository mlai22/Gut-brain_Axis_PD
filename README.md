# Gut-brain axis in Parkinson’s disease

Identified signatures to distinguish PD patients at higher risk of developing severe gastrointestinal disease using a multi-omic approach, thereby benefiting personalized medicine.

Integrative multi-omics investigation of the gut-brain axis in Parkinson's disease using the SCOPA-AUT gastrointestinal scale within the PPMI (Parkinson's Progression Markers Initiative) cohort. This project characterizes the genetic architecture of GI dysfunction in PD, defines longitudinal GI symptom trajectories, and integrates multi-omics data to identify molecular signatures and predictive biomarkers.

## Overview

GI dysfunction is among the earliest and most prevalent non-motor symptoms of Parkinson's disease, implicating the gut-brain axis in disease pathogenesis. This project leverages the SCOPA-AUT GI subscale as a quantitative phenotype in the PPMI cohort to:

- Identify genetic variants associated with GI symptom burden in PD (GWAS)
- Stratify participants into distinct longitudinal GI trajectory subgroups
- Model GI symptom progression over time using linear mixed models
- Detect differentially expressed molecular features between trajectory subgroups
- Build and validate a predictive model for GI trajectory using Elastic-Net regression model

---

## Data Sources

**PPMI (Parkinson's Progression Markers Initiative)**
- **GI phenotype:** SCOPA-AUT gastrointestinal subscale (longitudinal visits)
- **Genotyping:** genome-wide SNP array data (imputed to a reference panel)
- **Multi-omics:** transcriptomics / CSF/urine proteomics / metabolomics

> Access to PPMI data requires registration and a data use agreement at [https://www.ppmi-info.org](https://www.ppmi-info.org).

---

## Analyses

### GWAS

Genome-wide association study of SCOPA-AUT GI scores to identify genetic variants associated with GI dysfunction in PD.

- **Tool:** PLINK 2.0
- **Phenotype:** SCOPA-AUT GI subscale score
- **Covariates:** age, sex, LEDD, genotyping PCs
- **Multiple testing:** genome-wide significance threshold (*p* < 1×10⁻5)

### Longitudinal Clustering

Unsupervised trajectory clustering of SCOPA-AUT GI scores over time to identify subgroups with distinct GI symptom progressions.

- **Tool:** [kml](https://cran.r-project.org/package=kml) (k-means for longitudinal data, R)
- **Input:** SCOPA-AUT GI subscale scores over 5 years
- **Cluster selection:** Calinski-Harabasz criterion / elbow method
- **Output:** trajectory subgroup assignments per participant
- **Script:** `scripts/clustering/longitudinal_clustering.R`

### Linear Mixed Models

Longitudinal modeling of GI symptom trajectories accounting for repeated measures and inter-individual variability.

- **Tool:** `lme4`, `lmerTest`(R)
- **Fixed effects:** time, trajectory cluster, age, sex, disease duration + LEDD
- **Random effects:** random intercept and slope per participant
- **Script:** `scripts/lmm/lmm_clusters.R`

### Multi-Omics Differential Expression Analysis

Identification of molecular features (genes, proteins, metabolites) differentially abundant across longitudinal GI trajectory subgroups.

- **Tool:** `DESeq2` (transcriptomics); `limma` (proteomics/metabolomics)
- **Comparison:** trajectory subgroups
- **Correction:** Benjamini-Hochberg FDR
- **Integration:** pathway enrichment
- **Script:** `scripts/multiomics/DE_kml_clusters.R`, `scripts/pathways_summary.R`

### Predictive Modeling (Elastic Net)

Regularized regression model to predict longitudinal GI trajectory subgroup membership from multi-omics and clinical features.

- **Tool:** `glmnet` (R)
- **Features:** multi-omics molecular features + clinical covariates
- **Regularization:** Elastic-Net
- **Validation:** nested cross-validation
- **Output:** AUC / F1 score
- **Script:** `scripts/predictive_model/pred_mod.R`

---

## Visualizations

### Volcano Plots

Differential expression results visualized as volcano plots (effect size vs. statistical significance).

- Annotated with top significant features
- Color-coded by direction of effect and significance threshold
- Generated per omics layer and per subgroup comparison
- **Script:** `scripts/multiomics/DE_kml_clusters.R`

### Violin Plots

Distribution of SCOPA-AUT GI scores and key molecular features across trajectory subgroups and timepoints.

- Overlaid with individual data points and median markers
- Used to visualize cluster separation and top predictive features
- **Script:** `scripts/SCOPA-AUT.R`

---

## Requirements

**R packages**
```r
install.packages(c("kml", "lme4", "glmnet", "kml", "enrichR",
                   "ggplot2", "ggrepel", "data.table"))
# Bioconductor
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("limma", "DESeq2"))
```

**Other tools**
- [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/)

 