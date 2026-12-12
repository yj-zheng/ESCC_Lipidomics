# ==============================================================================
# Script 04: Discrimination (AUC/95% CI), Calibration, and Exploratory Projections
# ==============================================================================

library(pROC)
library(readr)

out_dir <- "output"
inputs <- readRDS(file.path(out_dir, "01_inputs.rds"))
stage1 <- readRDS(file.path(out_dir, "02_stage1_12L.rds"))
stage2 <- readRDS(file.path(out_dir, "03_stage2_8L.rds"))

stopifnot(
  identical(stage1$ext_samples, inputs$meta_ext$Sample),
  identical(stage2$ext_samples, inputs$meta_ext$Sample),
  identical(rownames(stage1$ext_pred), stage1$ext_samples),
  identical(rownames(stage2$ext_pred), stage2$ext_samples)
)
y_ext <- inputs$meta_ext$y
grp_ext <- inputs$meta_ext$Group_5

# ==================== 1. ROC / AUC (2,000 Stratified Bootstrap 95% CI) ====================

# Youden index cutoff for each comparison (tied scores classified together as positive)
find_youden_cutoff <- function(y, prob) {
  cuts <- sort(unique(c(0, prob, 1, Inf)), decreasing = TRUE)
  pos <- match(prob, cuts)
  tp <- cumsum(tabulate(pos[y == 1], nbins = length(cuts)))
  fp <- cumsum(tabulate(pos[y == 0], nbins = length(cuts)))
  se <- tp / sum(y == 1)
  sp <- (sum(y == 0) - fp) / sum(y == 0)
  best <- order(-(se + sp - 1), -se, -sp, -cuts)[1]
  list(
    cutoff = cuts[best],
    sensitivity = se[best],
    specificity = sp[best]
  )
}

calc_auc_ci <- function(y, prob, boot_n = 2000, seed = 2026) {
  roc_obj <- roc(y, prob, levels = c(0, 1), direction = "<", quiet = TRUE)
  set.seed(seed)
  ci_vals <- ci.auc(
    roc_obj,
    method = "bootstrap",
    boot.n = boot_n,
    boot.stratified = TRUE,
    conf.level = 0.95
  )
  youden <- find_youden_cutoff(y, prob)
  data.frame(
    AUC = as.numeric(auc(roc_obj)),
    AUC_lower = as.numeric(ci_vals[1]),
    AUC_upper = as.numeric(ci_vals[3]),
    Youden_cut = youden$cutoff,
    Sensitivity = youden$sensitivity,
    Specificity = youden$specificity
  )
}

# External discrimination for 8-L and 12-L across four classifiers
eval_panel <- function(pred_mat, y, panel_name) {
  do.call(rbind, lapply(colnames(pred_mat), function(algo) {
    cbind(Panel = panel_name, Model = algo, calc_auc_ci(y, pred_mat[, algo]))
  }))
}

perf_main <- rbind(
  eval_panel(stage2$ext_pred, y_ext, "8-L"),
  eval_panel(stage1$ext_pred, y_ext, "12-L")
)

# Subgroup and control-stratum evaluations (frozen 8-L RF predictions)
p_8L_rf <- stage2$ext_pred[, "RF"]
subgroups <- list(
  "LGIN vs NC" = y_ext == 0 | grp_ext == "LGIN",
  "HGIN/ESCC vs NC" = y_ext == 0 | grp_ext %in% c("HGIN", "ESCC"),
  "Lesions vs Normal ep." = y_ext == 1 | grp_ext == "NC",
  "Lesions vs Esophagitis" = y_ext == 1 | grp_ext == "Mild esophagitis"
)
perf_sub <- do.call(rbind, lapply(names(subgroups), function(label) {
  idx <- subgroups[[label]]
  cbind(Subgroup = label, calc_auc_ci(y_ext[idx], p_8L_rf[idx]))
}))

# ==================== 2. Calibration (Intercept, Slope, Brier Score) ====================

calc_calibration <- function(y, prob) {
  p_clip <- pmin(pmax(prob, 1e-6), 1 - 1e-6)
  lp <- qlogis(p_clip)
  # Calibration intercept (slope fixed at 1)
  fit_int <- glm(y ~ 1 + offset(lp), family = binomial())
  # Calibration slope (free intercept)
  fit_slope <- glm(y ~ lp, family = binomial())
  data.frame(
    calibration_intercept = as.numeric(coef(fit_int)[1]),
    calibration_slope = as.numeric(coef(fit_slope)[2]),
    brier_score = mean((y - prob)^2)
  )
}

calib_tbl <- rbind(
  cbind(Panel = "8-L", Model = "RF", calc_calibration(y_ext, p_8L_rf)),
  cbind(Panel = "12-L", Model = "RF", calc_calibration(y_ext, stage1$ext_pred[, "RF"]))
)

# ==================== 3. Exploratory Assumed-Prevalence Projections ====================

project_screening <- function(se, sp, prev = c(0.005, 0.01, 0.03, 0.05, 0.10)) {
  data.frame(
    Prevalence = prev,
    PPV = (prev * se) / (prev * se + (1 - prev) * (1 - sp)),
    NPV = ((1 - prev) * sp) / ((1 - prev) * sp + prev * (1 - se)),
    FP_per_1000 = 1000 * (1 - prev) * (1 - sp),
    NNS_per_TP = 1 / (prev * se)
  )
}

row_8L <- perf_main[perf_main$Panel == "8-L" & perf_main$Model == "RF", ]
proj_8L <- project_screening(row_8L$Sensitivity, row_8L$Specificity)

write_csv(perf_main, file.path(out_dir, "04_external_performance_main.csv"))
write_csv(perf_sub, file.path(out_dir, "04_external_performance_subgroups.csv"))
write_csv(calib_tbl, file.path(out_dir, "04_external_calibration.csv"))
write_csv(proj_8L, file.path(out_dir, "04_exploratory_prevalence_projections_8L.csv"))
message("Script 04 completed: external evaluation and calibration tables saved to output/.")
