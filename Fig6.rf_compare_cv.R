# Purpose: compare mom infant species, pathways, ECs in predicting HIV and growth 
# by: Wenjie Ma
# Last update date: 6/11/26
  # nested CV

rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

library(randomForest)
library(caret)

# Define a custom theme for Nature-style plots
theme_nature <- function(base_size = 16, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.6),
      axis.ticks = element_line(colour = "black", linewidth = 0.6),
      axis.text = element_text(size = base_size * 0.9, color = "black"),
      axis.title = element_text(size = base_size, color = "black"),
      plot.title = element_text(size = base_size * 1.2, face = "bold", hjust = 0.5),
      #panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "lightgray",   # << change facet background here
                                      color = "black"),
      legend.position = "none"  # remove legend by default, often redundant
    )
}

theme_set(theme_nature())

### set up dataset ####
infant_species <- read.csv('./mgx/stool/data/Uganda_species_filtered.csv')
rownames(infant_species) <- infant_species$id
infant_species <- infant_species[,-1]
#98

infant_path <- read.csv('./mgx/stool/data/Uganda_path_filtered.csv') # try reduced data? 
rownames(infant_path) <- infant_path$id
infant_path <- infant_path[,-1]
#441

infant_ec <- read.csv('./mgx/stool/data/Uganda_ec_filtered.csv') 
rownames(infant_ec) <- infant_ec$id
infant_ec <- infant_ec[,-1]
#2012

rs_species <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv')
rownames(rs_species) <- rs_species$id
rs_species <- rs_species[,-1]
#795

rs_path <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_path_filtered.csv')
rownames(rs_path) <- rs_path$id
rs_path <- rs_path[,-1]
#461

rs_ec <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_ec_filtered.csv')
rownames(rs_ec) <- rs_ec$id
rs_ec <- rs_ec[,-1]
#2051

infant_viral <- read.csv('./viral/stool/Uganda_VGB_filtered.csv')
rownames(infant_viral) <- infant_viral$id
infant_viral <- infant_viral[,-1]

common_ids <- intersect(rownames(infant_species),rownames(rs_species))
infant_species <- infant_species[common_ids,]
infant_path <- infant_path[common_ids,]
infant_ec <- infant_ec[common_ids,]
rs_species <- rs_species[common_ids,]
rs_path <- rs_path[common_ids,]
rs_ec <- rs_ec[common_ids,]

infant_viral <- infant_viral[common_ids,]

all <- read.csv('./mgx/stool/data/Uganda_all_168.csv')
rownames(all) <- all$id
meta <- all[common_ids,]


# Clean RF comparison framework for many predictors (p >> n)
# - compares predictor sets (e.g., species vs pathways) using *out-of-fold* R2
# - uses nested CV to tune mtry + min.node.size fairly across sets
# - fast RF via ranger

# Packages
library(ranger)

#-----------------------------
# Helpers
#-----------------------------
rsq <- function(y, yhat) {
  ss_tot <- sum((y - mean(y))^2)
  ss_res <- sum((y - yhat)^2)
  1 - ss_res / ss_tot
}

# Stratified folds for continuous outcomes: bin y, then split within bins
make_folds <- function(y, k = 5, seed = 123, n_bins = 5) {
  set.seed(seed)
  # bins by quantiles; fallback if ties
  probs <- seq(0, 1, length.out = n_bins + 1)
  qs <- unique(quantile(y, probs = probs, na.rm = TRUE, type = 7))
  if (length(qs) < 3) {
    # too many ties -> simple random folds
    idx <- sample(seq_along(y))
    return(split(idx, rep(1:k, length.out = length(y))))
  }
  bins <- cut(y, breaks = qs, include.lowest = TRUE)
  folds <- vector("list", k)
  for (b in levels(bins)) {
    ids <- which(bins == b)
    ids <- sample(ids)
    parts <- split(ids, rep(1:k, length.out = length(ids)))
    for (i in 1:k) folds[[i]] <- c(folds[[i]], parts[[i]])
  }
  folds
}

# default mtry grid for "hundreds of features"
default_mtry_grid <- function(p) {
  unique(pmax(1, pmin(p, round(c(sqrt(p), p/10, p/5, p/3, p/2)))))
}

default_nodesize_grid <- function() c(1, 5, 10, 20)

# Fit ranger RF (regression)
fit_rf <- function(train_df, outcome, num.trees, mtry, min.node.size, seed,
                   importance_mode = "none") {
  set.seed(seed)
  ranger(
    formula        = as.formula(paste0(outcome, " ~ .")),
    data           = train_df,
    num.trees      = num.trees,
    mtry           = mtry,
    min.node.size  = min.node.size,
    importance     = importance_mode,
    respect.unordered.factors = "order"
  )
}

# Inner tuning by CV on training fold
tune_rf_nested <- function(train_df, outcome, inner_k, mtry_grid, nodesize_grid, num.trees, seed) {
  y <- train_df[[outcome]]
  inner_folds <- make_folds(y, k = inner_k, seed = seed)
  
  best <- list(score = -Inf, mtry = NA_integer_, min.node.size = NA_integer_)
  
  for (ns in nodesize_grid) {
    for (mt in mtry_grid) {
      preds <- rep(NA_real_, nrow(train_df))
      
      for (i in seq_along(inner_folds)) {
        te <- inner_folds[[i]]
        tr <- setdiff(seq_len(nrow(train_df)), te)
        
        rf <- fit_rf(
          train_df[tr, , drop = FALSE],
          outcome = outcome,
          num.trees = num.trees,
          mtry = mt,
          min.node.size = ns,
          seed = seed + i
        )
        
        preds[te] <- predict(rf, data = train_df[te, , drop = FALSE])$predictions
      }
      
      score <- rsq(y, preds)
      if (is.finite(score) && score > best$score) {
        best <- list(score = score, mtry = mt, min.node.size = ns)
      }
    }
  }
  best
}

# Bootstrap CI for out-of-fold R2
bootstrap_r2_ci <- function(y, yhat, n_boot = 1000, seed = 222) {
  set.seed(seed)
  n <- length(y)
  vals <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, replace = TRUE)
    vals[b] <- rsq(y[idx], yhat[idx])
  }
  mean_r2 <- mean(vals)
  sd_r2   <- sd(vals)
  #lo <- mean_r2 - qnorm(0.975) * (sd_r2 / sqrt(n_boot))
  #hi <- mean_r2 + qnorm(0.975) * (sd_r2 / sqrt(n_boot))
  lo      = quantile(vals, 0.025, na.rm = TRUE)
  hi      = quantile(vals, 0.975, na.rm = TRUE)
  list(mean_r2 = mean_r2, sd_r2 = sd_r2, lo = lo, hi = hi)
}

#-----------------------------
# Main: evaluate one predictor set with provided outer folds (fair comparison)
#-----------------------------
evaluate_predictor_set <- function(
    outcome,
    predictors,          # matrix/data.frame with rownames = IDs
    meta,                # data.frame with ID column and outcome column
    id_col = "id",
    outer_folds,            # <-- precomputed once and reused
    inner_k = 3,
    num.trees = 500,
    mtry_grid = NULL,
    nodesize_grid = default_nodesize_grid(),
    n_boot = 1000,
    seed_outer = 123,
    seed_boot  = 222,
    return_importance = TRUE,
    top_n=20
) {
  # align + build df
  mt <- meta[!is.na(meta[[outcome]]), , drop = FALSE]
  if (!all(mt[[id_col]] %in% rownames(predictors))) {
    stop("Some IDs in meta are not present in predictors rownames.")
  }
  X <- predictors[mt[[id_col]], , drop = FALSE]
  df <- data.frame(y = mt[[outcome]], X, check.names = FALSE)
  names(df)[1] <- outcome
  
  n <- nrow(df)
  p <- ncol(df) - 1
  if (is.null(mtry_grid)) mtry_grid <- default_mtry_grid(p)
  
  outer_k <- length(outer_folds)
  oof_pred <- rep(NA_real_, n)
  chosen   <- data.frame(
    fold = seq_len(outer_k),
    mtry = NA_integer_,
    min.node.size = NA_integer_,
    inner_r2 = NA_real_
  )
  
  # --- NEW: store per-fold permutation importance ---
  imp_mat <- NULL  # rows = folds, cols = predictors
  
  for (f in seq_along(outer_folds)) {
    te <- outer_folds[[f]]
    tr <- setdiff(seq_len(n), te)
    
    train_df <- df[tr, , drop = FALSE]
    test_df  <- df[te, , drop = FALSE]
    
    # tune inside training fold
    best <- tune_rf_nested(
      train_df = train_df,
      outcome = outcome,
      inner_k = inner_k,
      mtry_grid = mtry_grid,
      nodesize_grid = nodesize_grid,
      num.trees = num.trees,
      seed = seed_outer + 1000*f
    )
    
    chosen$mtry[f]         <- best$mtry
    chosen$min.node.size[f]<- best$min.node.size
    chosen$inner_r2[f]     <- best$score
    
    # fit final WITH permutation importance (for this fold)
    rf <- fit_rf(
      train_df,
      outcome = outcome,
      num.trees = num.trees,
      mtry = best$mtry,
      min.node.size = best$min.node.size,
      seed = seed_outer + 2000*f,
      importance_mode = if (return_importance) "permutation" else "none"
    )
    oof_pred[te] <- predict(rf, data = test_df)$predictions
    if (return_importance) {
      imp <- rf$variable.importance
      # ensure consistent column order across folds
      if (is.null(imp_mat)) {
        imp_mat <- matrix(NA_real_, nrow = outer_k, ncol = length(imp))
        colnames(imp_mat) <- names(imp)
      }
      imp_mat[f, colnames(imp_mat)] <- imp[colnames(imp_mat)]
    }
  }
  # metrics
  y <- df[[outcome]]
  r2  <- rsq(y, oof_pred)
  rho <- suppressWarnings(cor(y, oof_pred, method = "spearman"))
  
  ci <- bootstrap_r2_ci(y, oof_pred, n_boot = n_boot, seed = seed_boot)
  
  out <- list(
    metrics = data.frame(
      outcome = outcome,
      n = n,
      p = p,
      R2 = r2,
      Spearman = rho,
      Mean_R2 = ci$mean_r2,
      SD_R2 = ci$sd_r2,
      Lower_CI = ci$lo,
      Upper_CI = ci$hi,
      stringsAsFactors = FALSE
    ),
    chosen_params_by_fold = chosen,
    oof = data.frame(id = mt[[id_col]], y = y, yhat = oof_pred)
  )
  # --- NEW: aggregate importance across folds + top20 ---
  if (return_importance && !is.null(imp_mat)) {
    imp_mean <- colMeans(imp_mat, na.rm = TRUE)
    imp_sd   <- apply(imp_mat, 2, sd, na.rm = TRUE)
    
    imp_df <- data.frame(
      predictor = names(imp_mean),
      importance_mean = as.numeric(imp_mean),
      importance_sd   = as.numeric(imp_sd),
      stringsAsFactors = FALSE
    )
    imp_df <- imp_df[order(-imp_df$importance_mean), , drop = FALSE]
    top_n <- min(top_n, nrow(imp_df))
    
    out$importance_all   <- imp_df
    out$top_importance   <- imp_df[seq_len(top_n), , drop = FALSE]
  }
  
  out
}


#-----------------------------
# Compare multiple predictor sets (species vs pathways)
#-----------------------------
compare_predictor_sets <- function(
    outcome,
    predictor_sets,   # named list: list(species = mat1, pathways = mat2, ...)
    meta,
    id_col = "id",
    outer_k = 5,
    inner_k = 3,
    num.trees = 500,
    mtry_grid = NULL,
    nodesize_grid = default_nodesize_grid(),
    n_boot = 1000,
    seed_outer = 123,
    seed_boot  = 222
) {
  # build outer folds ONCE from outcome (fair across sets)
  mt0 <- meta[!is.na(meta[[outcome]]), , drop = FALSE]
  outer_folds <- make_folds(mt0[[outcome]], k = outer_k, seed = seed_outer)
  
  results <- list()
  summary <- NULL
  
  for (nm in names(predictor_sets)) {
    res <- evaluate_predictor_set(
      outcome = outcome,
      predictors = predictor_sets[[nm]],
      meta = meta,
      id_col = id_col,
      outer_folds = outer_folds,
      inner_k = inner_k,
      num.trees = num.trees,
      mtry_grid = mtry_grid,
      nodesize_grid = nodesize_grid,
      n_boot = n_boot,
      seed_outer = seed_outer,
      seed_boot  = seed_boot
    )
    res$metrics$predictor_set <- nm
    results[[nm]] <- res
    summary <- rbind(summary, res$metrics)
  }
  
  # nicer column order
  summary <- summary[, c("predictor_set","outcome","n","p","R2","Lower_CI","Upper_CI","Spearman","Mean_R2","SD_R2")]
  
  list(summary = summary, details = results)
}


predictor_sets <- list(
  infant_species = infant_species,
  infant_path    = infant_path,
  infant_ec      = infant_ec,
  rs_species     = rs_species,
  rs_path        = rs_path,
  rs_ec          = rs_ec)

out <- compare_predictor_sets(
  outcome = "Slope_length",
  predictor_sets = predictor_sets,
  meta = meta,
  id_col = "id",
  outer_k = 5,
  inner_k = 3,
  num.trees = 500
)
r2 <- out$summary

### add hiv ####
# 1. Make hivstatus a 0/1 numeric predictor (recommended)
meta$hiv_numeric <- ifelse(meta$hivstatus == "Positive", 1,
                           ifelse(meta$hivstatus == "Negative", 0, NA))
meta$hiv_numeric <- as.numeric(meta$hiv_numeric)
# 2. Build predictors data frame with IDs as rownames
pred_hiv <- data.frame(hiv_numeric = meta$hiv_numeric)
rownames(pred_hiv) <- meta$id

predictor_sets <- list(
 pred_hiv = pred_hiv)

out_hiv <- compare_predictor_sets(
  outcome = "Slope_length",
  predictor_sets = predictor_sets,
  meta = meta,
  id_col = "id",
  outer_k = 5,
  inner_k = 3,
  num.trees = 500
)
r2_hiv <- out_hiv$summary

r2_combine <- rbind(r2,r2_hiv)
write.csv(r2_combine,file = "./mgx/full_rectal_swab/results/rf/r2_tuned.csv")

### plot r2####
r2_combine <- read.csv('./mgx/full_rectal_swab/results/rf/r2_tuned.csv')
r2_plot <- r2_combine %>%
  mutate(
    Sample = case_when(
      grepl("rs", predictor_set, ignore.case = TRUE)    ~ "Mother",
      grepl("infant", predictor_set, ignore.case = TRUE) ~ "Infant",
      predictor_set == "pred_hiv"                           ~ "HIV only",
      TRUE                                       ~ "Other"
    ),
    Microbiome = case_when(
      grepl("species", predictor_set, ignore.case = TRUE)  ~ "Species",
      grepl("path", predictor_set, ignore.case = TRUE)  ~ "Pathways",
      grepl("ec", predictor_set, ignore.case = TRUE)  ~ "ECs",
      TRUE                                         ~ "HIV"
    )
  )


library(ggplot2)

r2_plot <- r2_plot %>%
  mutate(Sample = factor(Sample, levels = c("Infant", "Mother","HIV only")),
         Microbiome = factor(Microbiome, levels = c("Species","Pathways","ECs","HIV")))



level_order <- c(
  "HIV",
  "infant_species",
  "infant_path",
  "infant_ec",
  "rs_species",
  "rs_path",
  "rs_ec")


r2_plot <- r2_plot %>%
  mutate(
    predictor_set = factor(predictor_set, levels = level_order)
  )

p_r2_plot <- ggplot(r2_plot,
            aes(x = R2,
                y = Microbiome,
                color = Sample)) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI),
                 width = 0.18, linewidth = 0.7, alpha = 0.9) +
  geom_point(size = 3) +
  scale_y_discrete(limits = rev) +
  scale_color_manual(
    values = c(
      "Infant" = "#1F77B4",   # blue
      "Mother"    = "#B00000",   # red
      "HIV only" = "gray30"   # gray for HIV-only row
    )
  ) +
  facet_wrap(~ Sample, ncol = 1, scales = "free_y") +
  theme_nature() +
  labs(
    x = expression("Cross-validated " * R^2 * " for infant growth rate prediction"),
    y = "",
    color = "Sample"
  )+
  theme(legend.position = "bottom",    
        legend.box = "horizontal",        # <<< STACK LEGENDS VERTICALLY
        legend.direction = "vertical",
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14,face="bold")) 

print(p_r2_plot)
ggsave(filename = "./mgx/full_rectal_swab/results/rf/r2_combine.png", plot = p_r2_plot, width = 8, height = 6, dpi = 300)


### importance for maternal pathways####
top20_rs_path <- out$details$rs_path$top_importance
top20_rs_path


top20_rs_path$predictor <- top20_rs_path$predictor |>
  gsub("\\.\\.", " ", x = _) |>              # ".." → ": "
  gsub("\\.", " ", x = _) |>                  # "." → " "
  gsub(" +", " ", x = _) |>                   # remove trailing white space
  gsub("[[:space:]]+$", "", x = _)            # Trim trailing spaces

top10_rs_path <- top20_rs_path %>%
  slice_max(order_by = importance_mean, n = 10)



p_top10_rs_path <- ggplot(top10_rs_path,
            aes(x = importance_mean,
                y = reorder(predictor, importance_mean))) +
  geom_point(size = 3,color="#B00000") +
  labs(
    x = "Mean permutation importance for infant growth prediction",
    y = NULL,
    title = NULL
  ) +
  theme_nature()
print(p_top10_rs_path)
ggsave(filename = "./mgx/full_rectal_swab/results/rf/rs_path_importance.png", plot = p_top10_rs_path, width = 13, height = 3, dpi = 300)

### importance for infant species####
top20_infant_species <- out$details$infant_species$top_importance
top20_infant_species

top10_infant_species <- top20_infant_species %>%
  slice_max(order_by = importance_mean, n = 10)



p_top10_infant_species <- ggplot(top10_infant_species,
            aes(x = importance_mean,
                y = reorder(predictor, importance_mean))) +
  geom_point(size = 3,color="#1F77B4") +
  labs(
    x = "Mean permutation importance for infant growth prediction",
    y = NULL,
    title = NULL
  ) +
  theme_nature()
print(p_top10_infant_species)
ggsave(filename = "./mgx/full_rectal_swab/results/rf/infant_species_importance.png", plot = p_top10_infant_species, width = 10, height = 3, dpi = 300)



