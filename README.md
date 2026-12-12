# ESCC Plasma Lipidomics Core Modeling Code

This repository contains the R source code and core analysis workflow for the manuscript:
**"Plasma Lipidomic Signatures for Early Detection of Esophageal Squamous Cell Carcinoma and Precancerous Lesions: A Multicenter Community-Based Study in Chinese population"**.

## Repository Structure

- **data/**: Input directory for `normalized_features.xlsx` (with pooled QC columns) and `sample_metadata.csv` (not included in this repository; see Data Availability).
- **scripts/**: Numbered R scripts implementing preprocessing, differential analysis, modeling, and external validation.
- **output/**: Directory for intermediate RDS objects and summary CSV tables.

## Analysis Workflow

To reproduce the results, place the two input files in `data/` and run the scripts from the repository root in the following order:

### 1. Quality-Control Filtering and Differential Analysis
- **Script:** `scripts/01_preprocessing_and_limma.R`
- **Function:** Filters features by pooled-QC RSD (`<= 20%`) and positive intensities, applies `log2` transformation, and runs `limma` differential analysis in the discovery cohort adjusted for `Age`, `Sex`, `Center`, `BMI`, `Smoking`, and `Drinking`.

### 2. Stage 1 Repeated Nested Cross-Validation (`12-L` Reference Panel)
- **Script:** `scripts/02_stage1_nested_CV_12L.R`
- **Function:** Runs 5×5 repeated nested cross-validation with inner 5-fold tuning and fits the unfiltered `12-L` reference panel across `RF`, `Ridge`, `ElasticNet`, and `LR`.
- **Key Steps:**
  1. Within-fold `limma` empirical Bayes modeling across estimable features, with Benjamini–Hochberg FDR (`< 0.05`) and fold-change (`|log2FC| > log2(1.20)`) applied within Tier 1/2 lipids.
  2. Stability selection via 200 stratified bootstrap LASSO resamples (`selection frequency >= 0.90`).
  3. Reference Random Forest `fastshap` ranking for Stage 2 refinement.

### 3. Stage 2 Panel Refinement (`8-L` Candidate Panel)
- **Script:** `scripts/03_stage2_panel_refinement_8L.R`
- **Function:** Excludes three lipids commonly reported in plants or algae after within-fold SHAP ranking, builds the fixed top-eight strategy (`SHAP_top8`), and separately records inner-CV 1-SE adaptive selection.

### 4. External Validation, Calibration, and Screening Projections
- **Script:** `scripts/04_model_evaluation_and_calibration.R`
- **Function:** Evaluates frozen `8-L` and `12-L` models on the independent external validation cohort (`n = 124`):
  - ROC/AUC with 2,000 outcome-stratified bootstrap 95% CIs across all four classifiers.
  - Calibration (calibration intercept, calibration slope, and Brier score) for `8-L` and `12-L` RF models.
  - Stage and control-stratum subgroup analyses and assumed-prevalence screening projections for the `8-L` RF model (exploratory; external Youden cutoff).

## Data Availability

Plasma lipidomic data and de-identified pathological classifications are deposited in OMIX (https://ngdc.cncb.ac.cn/omix/, accession number OMIX023314). Additional cohort and clinical metadata required for the covariate-adjusted workflow are available from the corresponding author upon reasonable request.

## Requirements

Analyses were performed in R version 4.3.3. Required packages:

```r
install.packages(c("statmod", "glmnet", "ranger", "fastshap", "pROC",
                   "readxl", "readr", "BiocManager"))
BiocManager::install("limma")
```
