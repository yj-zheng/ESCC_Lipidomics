# ==============================================================================
# Script 02: Stage 1 Repeated Nested Cross-Validation and 12-L Reference Panel
# ==============================================================================

library(limma)
library(glmnet)
library(ranger)
library(fastshap)
library(readr)

out_dir <- "output"
cfg <- list(
  seed = 2026,
  outer_repeats = 5,
  outer_folds = 5,
  inner_folds = 5,
  boot_n = 200,
  boot_freq = 0.90,
  fdr_cut = 0.05,
  fc_cut = 1.20,
  rf_trees = 500,
  rf_mtry = 2:6,
  rf_min_node = as.integer(c(3, 5, 10, 20, 30)),
  enet_alphas = c(0.1, 0.3, 0.5, 0.7, 0.9),
  shap_nsim = 128
)
algos <- c("RF", "Ridge", "ElasticNet", "LR")

# ==================== 1. Stratified Folds and Feature Selection ====================

# Stratify folds by pathology and center with cross-stratum offset
strata_for <- function(meta) {
  split(seq_len(nrow(meta)), interaction(meta$Group_label, meta$Center, drop = TRUE))
}

make_folds <- function(meta, seed, k = 5) {
  set.seed(seed)
  fold <- integer(nrow(meta))
  offset <- 0
  for (idx in strata_for(meta)) {
    idx <- idx[sample.int(length(idx))]
    fold[idx] <- ((seq_along(idx) - 1 + offset) %% k) + 1
    offset <- (offset + length(idx)) %% k
  }
  fold <- sample(seq_len(k))[fold]
  fold_tbl <- table(factor(fold, levels = seq_len(k)), factor(meta$y, levels = 0:1))
  stopifnot(all(fold_tbl > 0))
  fold
}

# Pad 1-column matrices for glmnet
pad_single_col <- function(x) {
  if (ncol(x) == 1) cbind(x, .zero = 0) else x
}

penalized_fit <- function(x, y, alpha, foldid, standardize) {
  cv.glmnet(
    pad_single_col(x),
    y,
    family = "binomial",
    alpha = alpha,
    foldid = foldid,
    type.measure = "deviance",
    standardize = standardize
  )
}

# Assign all bootstrap replicates of a sample to the same lambda fold
bootstrap_lasso <- function(x, meta, seed) {
  count <- setNames(integer(ncol(x)), colnames(x))
  if (ncol(x) == 0) return(count)
  strata <- strata_for(meta)
  for (b in seq_len(cfg$boot_n)) {
    local_seed <- seed + b * 100
    set.seed(local_seed)
    index <- unlist(
      lapply(strata, function(g) {
        g[sample.int(length(g), replace = TRUE)]
      }),
      use.names = FALSE
    )
    ids <- sort(unique(index))
    folds <- make_folds(meta[ids, ], local_seed + 1)
    foldid <- folds[match(index, ids)]
    x_boot <- x[index, , drop = FALSE]
    variable <- apply(x_boot, 2, sd) > 1e-8
    if (!any(variable)) next
    fit <- penalized_fit(x_boot[, variable, drop = FALSE], meta$y[index], 1, foldid, TRUE)
    beta <- as.matrix(coef(fit, s = "lambda.1se"))
    count[variable] <- count[variable] + (beta[colnames(x_boot)[variable], 1] != 0)
  }
  count / cfg$boot_n
}

# Fit limma across estimable features; apply BH-FDR within Tier 1/2
select_features_in_fold <- function(x, meta, tier12_ids, seed) {
  scales <- apply(x, 2, sd)
  keep <- is.finite(scales) & scales > 1e-8
  x <- x[, keep, drop = FALSE]
  design_df <- data.frame(
    y = meta$y,
    Age = meta$Age,
    Sex = factor(meta$Sex),
    Center = factor(meta$Center),
    BMI = meta$BMI,
    Smoking = factor(meta$Smoking),
    Drinking = factor(meta$Drinking)
  )
  varying <- vapply(design_df, function(v) length(unique(v)) > 1, logical(1))
  design <- model.matrix(~ ., design_df[, varying, drop = FALSE])
  fit <- eBayes(lmFit(t(x), design), trend = TRUE, robust = TRUE)
  tab <- topTable(fit, coef = "y", number = Inf, sort.by = "none", adjust.method = "none")
  tab <- tab[rownames(tab) %in% tier12_ids, ]
  fdr <- p.adjust(tab$P.Value, method = "BH")
  hits <- which(fdr < cfg$fdr_cut & abs(tab$logFC) > log2(cfg$fc_cut))
  cands <- rownames(tab)[hits]
  freq <- bootstrap_lasso(x[, cands, drop = FALSE], meta, seed)
  list(
    selected = cands[freq >= cfg$boot_freq],
    freq = freq,
    scaler = list(
      mean = colMeans(x),
      sd = scales[keep]
    )
  )
}

# ==================== 2. Scaling, Classifiers, and SHAP Ranking ====================

scale_panel <- function(x, scaler, features) {
  if (length(features) == 0) return(x[, FALSE, drop = FALSE])
  z <- sweep(x[, features, drop = FALSE], 2, scaler$mean[features], "-")
  sweep(z, 2, scaler$sd[features], "/")
}

fit_rf <- function(z, y, mtry, node, seed) {
  ranger(
    x = as.data.frame(z, check.names = FALSE),
    y = factor(y, levels = 0:1),
    probability = TRUE,
    num.trees = cfg$rf_trees,
    mtry = min(mtry, ncol(z)),
    min.node.size = node,
    seed = seed,
    num.threads = 2
  )
}

rf_prob <- function(object, newdata) {
  predict(object, data = as.data.frame(newdata, check.names = FALSE))$predictions[, "1"]
}

# Return training prevalence if no feature is selected
score_model <- function(z, y, test, param, seed, foldid) {
  if (ncol(z) == 0) return(rep(mean(y), nrow(test)))
  if (param$algo == "RF") {
    model <- fit_rf(z, y, param$mtry, param$node, seed)
    return(rf_prob(model, test))
  }
  if (param$algo == "LR") {
    fit <- glm.fit(cbind(Intercept = 1, z), y, family = binomial())
    beta <- fit$coefficients
    beta[is.na(beta)] <- 0
    return(plogis(drop(cbind(Intercept = 1, test) %*% beta)))
  }
  fit <- penalized_fit(z, y, param$alpha, foldid, FALSE)
  drop(predict(fit, newx = pad_single_col(test), s = "lambda.1se", type = "response"))
}

rank_features_shap <- function(x, y, sel, seed) {
  z <- scale_panel(x, sel$scaler, sel$selected)
  if (ncol(z) == 0) return(data.frame(Feature_ID = character(), mean_abs_shap = numeric()))
  model <- fit_rf(z, y, floor(sqrt(ncol(z))), 10, seed)
  if (ncol(z) == 1) {
    p <- rf_prob(model, z)
    importance <- mean(abs(p - mean(p)))
  } else {
    set.seed(seed + 1)
    values <- fastshap::explain(
      object = model,
      X = as.data.frame(z, check.names = FALSE),
      pred_wrapper = rf_prob,
      nsim = cfg$shap_nsim,
      adjust = TRUE
    )
    importance <- colMeans(abs(values))
  }
  tab <- data.frame(
    Feature_ID = colnames(z),
    mean_abs_shap = unname(importance)
  )
  tab[order(-tab$mean_abs_shap, tab$Feature_ID), ]
}

# ==================== 3. Inner CV Tuning and Repeated Nested CV ====================

model_grid <- function(variants) {
  rf <- expand.grid(mtry = cfg$rf_mtry, node = cfg$rf_min_node)
  grid <- rbind(
    data.frame(algo = "RF", mtry = rf$mtry, node = rf$node, alpha = NA),
    data.frame(algo = "Ridge", mtry = NA, node = NA, alpha = 0),
    data.frame(algo = "ElasticNet", mtry = NA, node = NA, alpha = cfg$enet_alphas),
    data.frame(algo = "LR", mtry = NA, node = NA, alpha = NA)
  )
  do.call(rbind, lapply(variants, function(v) data.frame(variant = v, grid)))
}

auc_score <- function(p, y) {
  n1 <- sum(y == 1)
  (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(y) - n1))
}

# Reuse the split's scaler and lambda folds across classifiers
score_grid <- function(x, meta, test, scaler, panels, grid, seed) {
  foldid <- make_folds(meta, seed)
  scores <- matrix(NA, nrow(test), nrow(grid))
  for (v in unique(grid$variant)) {
    z <- scale_panel(x, scaler, panels[[v]])
    z_new <- scale_panel(test, scaler, panels[[v]])
    for (j in which(grid$variant == v)) {
      scores[, j] <- score_model(z, meta$y, z_new, grid[j, ], seed, foldid)
    }
  }
  scores
}

tune <- function(x, meta, tier12_ids, seed, refinement) {
  variants <- if (is.null(refinement)) "Reference" else refinement$variants
  grid <- model_grid(variants)
  k <- cfg$inner_folds
  fold <- make_folds(meta, seed + 1000, k)
  held <- matrix(NA, nrow(x), nrow(grid))
  auc <- matrix(NA, k, nrow(grid))
  sizes <- auc
  for (f in seq_len(k)) {
    is_train <- fold != f
    local_seed <- seed + 1000 + f * 100
    train <- x[is_train, , drop = FALSE]
    meta_tr <- meta[is_train, ]
    sel <- select_features_in_fold(train, meta_tr, tier12_ids, local_seed)
    panels <- list(Reference = sel$selected)
    if (!is.null(refinement)) {
      ranking <- rank_features_shap(train, meta_tr$y, sel, local_seed + 33000)
      panels <- refinement$build(ranking)
    }
    held[!is_train, ] <- score_grid(
      train,
      meta_tr,
      x[!is_train, , drop = FALSE],
      sel$scaler,
      panels,
      grid,
      local_seed
    )
    auc[f, ] <- apply(held[!is_train, , drop = FALSE], 2, auc_score, y = meta$y[!is_train])
    sizes[f, ] <- lengths(panels)[grid$variant]
  }

  # Stage 1 pools held-out scores; Stage 2 uses mean fold AUC and SE
  if (is.null(refinement)) {
    grid$auc <- apply(held, 2, auc_score, y = meta$y)
  } else {
    grid$auc <- colMeans(auc)
  }
  grid$se <- apply(auc, 2, sd) / sqrt(k)
  grid$size <- colMeans(sizes)

  # Break near-ties within numerical tolerance for the reference panel
  if (is.null(refinement)) {
    peak <- ave(grid$auc, grid$algo, FUN = max)
    merit <- as.integer(grid$auc >= peak - 1e-12)
  } else {
    merit <- round(grid$auc, 12)
  }
  ord <- order(-merit, -grid$node, grid$mtry, grid$alpha)
  best <- grid[ord, ]
  best <- best[!duplicated(best[c("variant", "algo")]), ]
  if (!is.null(refinement)) best <- refinement$choose(best)
  best
}

# Refit tuned parameters with consistent algorithm column order
predict_panels <- function(x, meta, test, scaler, panels, best, seed, variant) {
  fixed <- best[best$variant == variant, ]
  params <- fixed[match(algos, fixed$algo), ]
  if ("selected" %in% names(best)) {
    chosen <- best[best$selected, ]
    params <- rbind(params, chosen[match(algos, chosen$algo), ])
  }
  p <- score_grid(x, meta, test, scaler, panels, params, seed)
  dimnames(p) <- list(rownames(test), params$algo)
  fixed_idx <- seq_along(algos)
  adaptive_pred <- if (ncol(p) > length(algos)) {
    p[, -fixed_idx, drop = FALSE]
  } else {
    NULL
  }
  list(
    fixed = p[, fixed_idx, drop = FALSE],
    adaptive = adaptive_pred
  )
}

nested_oof <- function(inputs, tier12_ids, refinement = NULL) {
  x <- inputs$x_disc
  meta <- inputs$meta_disc
  fixed <- matrix(0, nrow(x), length(algos), dimnames = list(meta$Sample, algos))
  adaptive <- fixed
  for (r in seq_len(cfg$outer_repeats)) {
    fold <- make_folds(meta, cfg$seed + (r - 1) * 1000000, cfg$outer_folds)
    for (f in seq_len(cfg$outer_folds)) {
      is_train <- fold != f
      seed <- cfg$seed + r * 100000 + f * 1000
      train <- x[is_train, , drop = FALSE]
      meta_tr <- meta[is_train, ]
      best <- tune(train, meta_tr, tier12_ids, seed, refinement)
      sel <- select_features_in_fold(train, meta_tr, tier12_ids, seed + 900)
      panels <- list(Reference = sel$selected)
      variant <- "Reference"
      if (!is.null(refinement)) {
        ranking <- rank_features_shap(train, meta_tr$y, sel, seed + 900 + 33000)
        panels <- refinement$build(ranking)
        variant <- "SHAP_top8"
      }
      pred <- predict_panels(
        train,
        meta_tr,
        x[!is_train, , drop = FALSE],
        sel$scaler,
        panels,
        best,
        seed,
        variant
      )
      fixed[!is_train, ] <- fixed[!is_train, ] + pred$fixed
      if (!is.null(refinement)) {
        adaptive[!is_train, ] <- adaptive[!is_train, ] + pred$adaptive
      }
    }
  }
  list(
    fixed = fixed / cfg$outer_repeats,
    adaptive = adaptive / cfg$outer_repeats
  )
}

# ==================== 4. Stage 1 Execution and External Scoring ====================

if (!isTRUE(get0("stage1_helpers_only", inherits = FALSE))) {
  inputs <- readRDS(file.path(out_dir, "01_inputs.rds"))
  x <- inputs$x_disc
  meta <- inputs$meta_disc
  ann <- inputs$annotation
  tier12_ids <- ann$Feature_ID[ann$Best_Tier %in% 1:2]
  oof <- nested_oof(inputs, tier12_ids)
  best <- tune(x, meta, tier12_ids, cfg$seed + 90000, NULL)
  sel <- select_features_in_fold(x, meta, tier12_ids, cfg$seed + 99000)
  stopifnot(length(sel$selected) == 12)
  panels <- list(Reference = sel$selected)
  ext <- predict_panels(x, meta, inputs$x_ext, sel$scaler, panels, best, cfg$seed, "Reference")
  ranking <- rank_features_shap(x, meta$y, sel, cfg$seed + 33000)
  stage1 <- list(
    panel_12L = sel$selected,
    scaler = sel$scaler,
    shap_12L = ranking,
    parameters = best,
    oof_pred = oof$fixed,
    ext_pred = ext$fixed,
    ext_samples = inputs$meta_ext$Sample
  )
  saveRDS(stage1, file.path(out_dir, "02_stage1_12L.rds"))
  # Stage 1 ranking-forest mean |SHAP| for panel refinement (separate from final model explanation)
  write_csv(ranking, file.path(out_dir, "02_stage1_12L_SHAP.csv"))
  message("Script 02 completed: Stage 1 reference panel = ", length(sel$selected), " lipids")
}
