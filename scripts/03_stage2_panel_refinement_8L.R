# ==============================================================================
# Script 03: Stage 2 Origin Filtering, Within-Fold SHAP Ranking, and 8-L Refinement
# ==============================================================================

out_dir <- "output"

# ==================== 1. Load Stage 1 Helpers and Inputs ====================

# Source Stage 1 helpers into a dedicated environment
stage1_env <- new.env(parent = globalenv())
stage1_env$stage1_helpers_only <- TRUE
source("scripts/02_stage1_nested_CV_12L.R", local = stage1_env)

inputs <- readRDS(file.path(out_dir, "01_inputs.rds"))
stage1 <- readRDS(file.path(out_dir, "02_stage1_12L.rds"))
x <- inputs$x_disc
meta <- inputs$meta_disc
ann <- inputs$annotation
tier12_ids <- ann$Feature_ID[ann$Best_Tier %in% 1:2]
stopifnot(identical(rownames(stage1$oof_pred), meta$Sample))

# ==================== 2. Fixed Origin Exclusion and 1-SE Selection ====================

# Fixed exclusion list (plant/algal-associated lipids) applied after each ranking
excluded <- c("DGTS 19:1_26:2", "MGDG O-18:0_25:0", "GlcADG 22:1_24:4")
hits <- ann[["Best Match"]] %in% excluded
stopifnot(
  sum(hits) == length(excluded),
  setequal(ann[["Best Match"]][hits], excluded)
)
excluded_ids <- ann$Feature_ID[hits]
limits <- c(Qualified_full = Inf, SHAP_top3 = 3, SHAP_top5 = 5, SHAP_top8 = 8)

build_panels <- function(ranking) {
  eligible <- setdiff(ranking$Feature_ID, excluded_ids)
  lapply(limits, function(k) head(eligible, min(k, length(eligible))))
}

# Within each algorithm, select the panel within 1 SE of peak AUC with fewest mean features, then lower cap
choose_panel <- function(best) {
  best$selected <- FALSE
  for (a in stage1_env$algos) {
    algo_idx <- which(best$algo == a)
    algo_idx <- algo_idx[order(match(best$variant[algo_idx], names(limits)))]
    winner <- algo_idx[which.max(best$auc[algo_idx])]
    cutoff <- best$auc[winner] - best$se[winner]
    eligible_idx <- algo_idx[best$auc[algo_idx] >= cutoff - 1e-12]
    priority <- order(
      best$size[eligible_idx],
      limits[best$variant[eligible_idx]],
      -best$auc[eligible_idx]
    )
    chosen_row <- eligible_idx[priority[1]]
    best$selected[chosen_row] <- TRUE
  }
  best
}

# ==================== 3. Repeated Nested CV and Final Frozen 8-L Model ====================

refinement <- list(
  variants = names(limits),
  build = build_panels,
  choose = choose_panel
)
oof <- stage1_env$nested_oof(inputs, tier12_ids, refinement)

# Reuse full-discovery SHAP ranking for the final fit after inner tuning
seed <- stage1_env$cfg$seed + 90000
best <- stage1_env$tune(x, meta, tier12_ids, seed, refinement)
panels <- build_panels(stage1$shap_12L)
stopifnot(
  length(stage1$panel_12L) == 12,
  all(excluded_ids %in% stage1$panel_12L),
  length(panels$Qualified_full) == 9,
  length(panels$SHAP_top8) == 8
)
ext <- stage1_env$predict_panels(
  x,
  meta,
  inputs$x_ext,
  stage1$scaler,
  panels,
  best,
  seed,
  "SHAP_top8"
)

# Store fixed top-eight strategy separately from fold-specific 1-SE selection
stage2 <- list(
  panel_9L = panels$Qualified_full,
  panel_8L = panels$SHAP_top8,
  parameters = best,
  strategy = "SHAP_top8",
  oof_pred = oof$fixed,
  ext_pred = ext$fixed,
  ext_samples = inputs$meta_ext$Sample,
  Selected = list(
    oof_pred = oof$adaptive,
    ext_pred = ext$adaptive,
    choices = best[best$selected, c("algo", "variant")]
  )
)
saveRDS(stage2, file.path(out_dir, "03_stage2_8L.rds"))
message("Script 03 completed: Stage 2 refined panel = ", length(stage2$panel_8L), " lipids")
