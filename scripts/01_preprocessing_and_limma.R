# ==============================================================================
# Script 01: Quality-Control Filtering, log2 Transformation, and Covariate-Adjusted limma
# ==============================================================================

library(readxl)
library(readr)
library(limma)
library(statmod)

data_dir <- "data"
out_dir <- "output"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==================== 1. Load Data and QC-RSD Filtering ====================

# Load normalized feature table (with annotations and pooled QC) and sample metadata
raw_df <- as.data.frame(
  read_excel(file.path(data_dir, "normalized_features.xlsx"), guess_max = 10000),
  check.names = FALSE
)
meta_df <- read.csv(
  file.path(data_dir, "sample_metadata.csv"),
  check.names = FALSE,
  colClasses = c(Sample = "character"),
  fileEncoding = "UTF-8-BOM"
)

id_col <- "Feature Identifier"
annot <- c(id_col, "Best Match", "Identification Level", "Category", "Subclass")
covars <- c("Age", "Sex", "Center", "BMI", "Smoking", "Drinking")
raw_df[[id_col]] <- as.character(raw_df[[id_col]])
samp_cols <- meta_df$Sample

# Additional annotation columns excluded from intensity matrix
extra <- c(
  "RT (min)", "m/z", "Polarity", "MS/MS score (Tiers 1 or 2)",
  "LIPIDMAPS ID", "HMDB ID", "KEGG ID", "PubChem ID",
  "m/z error (ppm)", "Other Possibilities"
)
intensity_cols <- setdiff(names(raw_df), c(annot, extra))
qc_cols <- grep("QC|Pool", intensity_cols, value = TRUE, ignore.case = TRUE)

valid_keys <- function(x) !anyNA(x) && all(nzchar(trimws(x))) && !anyDuplicated(x)
stopifnot(
  all(annot %in% names(raw_df)),
  !anyDuplicated(names(raw_df)),
  all(c("Sample", "Dataset", "Group_5", covars) %in% names(meta_df)),
  valid_keys(raw_df[[id_col]]),
  valid_keys(samp_cols),
  length(qc_cols) >= 2,
  setequal(samp_cols, setdiff(intensity_cols, qc_cols))
)

ctrl_groups <- c("NC", "Mild esophagitis")
groups <- c(ctrl_groups, "LGIN", "HGIN", "ESCC")
is_disc <- meta_df$Dataset == "discovery"
is_ext <- meta_df$Dataset == "external_validation"
stopifnot(
  all(meta_df$Dataset %in% c("discovery", "external_validation")),
  all(meta_df$Group_5 %in% groups),
  sum(is_disc) == 294,
  sum(is_ext) == 124,
  !anyNA(meta_df[is_disc, covars]),
  all(is.finite(meta_df$Age[is_disc])),
  all(is.finite(meta_df$BMI[is_disc]))
)

meta_df$Group_label <- ifelse(
  meta_df$Group_5 %in% ctrl_groups,
  "NC",
  ifelse(meta_df$Group_5 == "LGIN", "LGIN", "HGIN/ESCC")
)
meta_df$y <- as.integer(meta_df$Group_label != "NC")

# Extract intensities in metadata sample order; filter by QC-RSD <= 20% and positive values
values <- as.matrix(raw_df[, c(samp_cols, qc_cols)])
qc <- values[, qc_cols]
rsd <- 100 * apply(qc, 1, sd) / rowMeans(qc)
keep <- is.finite(rsd) & rsd <= 20
keep <- keep & rowSums(!is.finite(values) | values <= 0) == 0

feat_annot <- raw_df[keep, annot]
names(feat_annot)[1] <- "Feature_ID"
feat_annot$Best_Tier <- as.integer(sub("^Tier +", "", feat_annot[["Identification Level"]]))
feat_annot$QC_RSD <- rsd[keep]

expr_mat <- t(values[keep, samp_cols])
colnames(expr_mat) <- feat_annot$Feature_ID
stopifnot(any(feat_annot$Best_Tier %in% 1:2))
expr_log2 <- log2(expr_mat)

inputs <- list(
  x_disc = expr_log2[is_disc, ],
  x_ext = expr_log2[is_ext, ],
  meta_disc = meta_df[is_disc, ],
  meta_ext = meta_df[is_ext, ],
  annotation = feat_annot
)
saveRDS(inputs, file.path(out_dir, "01_inputs.rds"))

# ==================== 2. Covariate-Adjusted limma (Discovery Set) ====================

# Restrict differential analysis to Tier 1 and Tier 2 lipids
tier12_ids <- feat_annot$Feature_ID[feat_annot$Best_Tier %in% 1:2]
lipid_disc <- t(inputs$x_disc[, tier12_ids])
m_disc <- inputs$meta_disc

grp3 <- sub("HGIN/ESCC", "HGIN_ESCC", m_disc$Group_label)
design_df <- data.frame(
  Group3 = factor(grp3, levels = c("NC", "LGIN", "HGIN_ESCC")),
  Lesion = factor(ifelse(grp3 == "NC", "NC", "Neoplastic"), levels = c("NC", "Neoplastic")),
  Age = m_disc$Age,
  Sex = factor(m_disc$Sex),
  Center = factor(m_disc$Center),
  BMI = m_disc$BMI,
  Smoking = factor(m_disc$Smoking),
  Drinking = factor(m_disc$Drinking)
)

# 2.1 Overall F-test and pairwise stage contrasts
design3 <- model.matrix(~ Group3 + Age + Sex + Center + BMI + Smoking + Drinking, design_df)
colnames(design3)[1] <- "Intercept"
fit3_base <- lmFit(lipid_disc, design3)
fit3 <- eBayes(fit3_base, trend = TRUE, robust = TRUE)
res_overall <- topTable(fit3, coef = c("Group3LGIN", "Group3HGIN_ESCC"), number = Inf)

contr <- makeContrasts(
  LGIN_vs_NC = Group3LGIN,
  HGIN_ESCC_vs_NC = Group3HGIN_ESCC,
  HGIN_ESCC_vs_LGIN = Group3HGIN_ESCC - Group3LGIN,
  levels = design3
)
fit_pair <- eBayes(contrasts.fit(fit3_base, contr), trend = TRUE, robust = TRUE)

# 2.2 Primary endpoint: neoplastic lesions vs. NC
design_main <- model.matrix(~ Lesion + Age + Sex + Center + BMI + Smoking + Drinking, design_df)
fit_main <- eBayes(lmFit(lipid_disc, design_main), trend = TRUE, robust = TRUE)
res_main <- topTable(fit_main, coef = "LesionNeoplastic", number = Inf)
res_main$Feature_ID <- rownames(res_main)
res_main$significant <- res_main$adj.P.Val < 0.05 & abs(res_main$logFC) > log2(1.20)

# Save full primary comparison table with significance flag
write_csv(res_main, file.path(out_dir, "01_limma_neoplastic_vs_NC.csv"))
message("Script 01 completed: differential lipids (primary endpoint) = ", sum(res_main$significant))
