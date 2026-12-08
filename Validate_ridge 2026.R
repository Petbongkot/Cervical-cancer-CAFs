# =============================================================================
# Section 1: Load Libraries
# =============================================================================
{
  library(survival)
  library(survivalROC)
  library(dplyr)
  library(ggplot2)
  library(caret)
  library(tidyverse)
  library(readxl)
  library(glmnet)
  library(patchwork)
}
# =============================================================================
# Section 2: Load and Filter Data
# =============================================================================
TCGA_data <- read_excel("TCGA-data.xlsx")

# Keep squamous cell carcinoma only
TCGA_data <- TCGA_data[
  grep(
    "squamous cell carcinoma",
    TCGA_data$primary_diagnosis,
    ignore.case = TRUE
  ),
]

# Exclude Stage IVB (distant metastasis)
TCGA_data <- TCGA_data[
  !grepl("IVB", TCGA_data$figo_stage, ignore.case = TRUE),
]

TCGA_data <- TCGA_data %>%
  dplyr::select(
    id = submitter_id,
    stage = figo_stage,
    days_to_last_follow_up,
    days_to_death,
    status = vital_status,
    age = age_at_index,
    Pharmacy_treat = treatments_pharmaceutical_treatment_or_therapy,
    Radiation_treat = treatments_radiation_treatment_or_therapy,
    LAMA4,
    TNFAIP6,
    SULF1,
    ADAM12,
    VCAM1,
    CTHRC1,
    GREM1,
    COL5A2,
    SPARCL1
  )

# =============================================================================
# Section 3: Data Preparation
# =============================================================================
TCGA_data <- TCGA_data %>%
  transmute(
    id,
    stage,
    stage_gr = stage %>%
      str_extract('[IV]+') %>%
      factor(levels = c("I", "II", "III", "IV")),
    across(
      c(
        LAMA4,
        SULF1,
        TNFAIP6,
        ADAM12,
        VCAM1,
        CTHRC1,
        GREM1,
        COL5A2,
        SPARCL1,
        age
      ),
      as.numeric
    ),
    across(c(Pharmacy_treat, Radiation_treat), as.factor),
    duration = coalesce(days_to_death, days_to_last_follow_up) / 365.25,
    status
  ) %>%
  mutate(across(
    c(LAMA4, SULF1, TNFAIP6, ADAM12, VCAM1, CTHRC1, GREM1, COL5A2, SPARCL1),
    ~ log2(. + 1)
  )) %>%
  filter(duration > 0, !is.na(stage_gr))

TCGA_data$status <- ifelse(TCGA_data$status == "Dead", 1, 0)

# =============================================================================
# Section 4: Train-Test Split (70/30)
# =============================================================================
set.seed(123)
split_index <- createDataPartition(
  as.factor(TCGA_data$status),
  times = 1,
  p = 0.7,
  list = FALSE
)

train_df <- TCGA_data[split_index, ]
test_df <- TCGA_data[-split_index, ]

{
  cat("Training set:", nrow(train_df), "patients\n")
  cat("Test set:    ", nrow(test_df), "patients\n")
  cat("Event rate - Train:", mean(train_df$status), "\n")
  cat("Event rate - Test: ", mean(test_df$status), "\n")
}
# =============================================================================
# Section 5: Fit Cox Models
# =============================================================================
genes <- c(
  "LAMA4",
  "SULF1",
  "TNFAIP6",
  "ADAM12",
  "VCAM1",
  "CTHRC1",
  "GREM1",
  "COL5A2",
  "SPARCL1"
)

# Survival outcome
y_train <- Surv(train_df$duration, train_df$status)

# Model matrices — built from training data; test matrix aligned to same columns
f_CAFs <- ~ LAMA4 +
  SULF1 +
  TNFAIP6 +
  ADAM12 +
  VCAM1 +
  CTHRC1 +
  GREM1 +
  COL5A2 +
  SPARCL1 +
  0
f_full <- ~ stage_gr +
  age +
  Pharmacy_treat +
  Radiation_treat +
  LAMA4 +
  SULF1 +
  TNFAIP6 +
  ADAM12 +
  VCAM1 +
  CTHRC1 +
  GREM1 +
  COL5A2 +
  SPARCL1 +
  0

X_train_CAFs <- model.matrix(f_CAFs, data = train_df)
X_train_full <- model.matrix(f_full, data = train_df)

# Align test matrices to training columns (handles missing factor levels in test)
X_test_CAFs <- model.matrix(f_CAFs, data = test_df)[, colnames(X_train_CAFs)]
X_test_full <- model.matrix(f_full, data = test_df)[, colnames(X_train_full)]

# penalty.factor: 1 = penalized (genes), 0 = unpenalized (clinical)
# derived from column names — robust to factor expansion
pf_full <- ifelse(colnames(X_train_full) %in% genes, 1, 0)

# Model matrices for clinical-only ridge
f_clin <- ~ stage_gr + age + Pharmacy_treat + Radiation_treat + 0
X_train_clin <- model.matrix(f_clin, data = train_df)
X_test_clin <- model.matrix(f_clin, data = test_df)[, colnames(X_train_clin)]

# Model 1: Clinical only — ridge Cox
set.seed(123)
cv_clinical <- cv.glmnet(
  X_train_clin,
  y_train,
  family = "cox",
  alpha = 0,
  nfolds = 5
)
ridge_clinical <- glmnet(
  X_train_clin,
  y_train,
  family = "cox",
  alpha = 0,
  lambda = cv_clinical$lambda.min
)

# Model 2: CAFs only — ridge Cox (alpha = 0), lambda by 5-fold CV
set.seed(123)
cv_CAFs <- cv.glmnet(
  X_train_CAFs,
  y_train,
  family = "cox",
  alpha = 0,
  nfolds = 5
)
ridge_CAFs <- glmnet(
  X_train_CAFs,
  y_train,
  family = "cox",
  alpha = 0,
  lambda = cv_CAFs$lambda.min
)

# Model 3: Clinical + CAFs — clinical unpenalized, genes penalized
set.seed(123)
cv_full <- cv.glmnet(
  X_train_full,
  y_train,
  family = "cox",
  alpha = 0,
  nfolds = 5,
  penalty.factor = pf_full
)
ridge_full <- glmnet(
  X_train_full,
  y_train,
  family = "cox",
  alpha = 0,
  lambda = cv_full$lambda.min,
  penalty.factor = pf_full
)

# =============================================================================
# Section 6: Cox PH Assumption Diagnostics
# Note: cox.zph requires a coxph object; fit a standard Cox for diagnostics only
# =============================================================================
cox_clinical_diag <- coxph(
  Surv(duration, status) ~ stage_gr + age + Pharmacy_treat + Radiation_treat,
  data = train_df
)
zph_clinical <- cox.zph(cox_clinical_diag)
print(zph_clinical)
par(mfrow = c(2, 2))
plot(zph_clinical)
par(mfrow = c(1, 1))

# =============================================================================
# Section 7: Predict Risk Scores
# =============================================================================

# Clinical ridge — linear predictor
train_df$risk_clinical <- as.numeric(predict(
  ridge_clinical,
  newx = X_train_clin,
  type = "link"
))
test_df$risk_clinical <- as.numeric(predict(
  ridge_clinical,
  newx = X_test_clin,
  type = "link"
))

# CAFs ridge — linear predictor (log scale, monotone with risk)
train_df$risk_CAFs <- as.numeric(predict(
  ridge_CAFs,
  newx = X_train_CAFs,
  type = "link"
))
test_df$risk_CAFs <- as.numeric(predict(
  ridge_CAFs,
  newx = X_test_CAFs,
  type = "link"
))

# Full ridge
train_df$risk_full <- as.numeric(predict(
  ridge_full,
  newx = X_train_full,
  type = "link"
))
test_df$risk_full <- as.numeric(predict(
  ridge_full,
  newx = X_test_full,
  type = "link"
))

# =============================================================================
# Section 8: Time-dependent ROC per Model (Train vs Test, at 3 years)
# =============================================================================
predict_time <- 3

# --- 8a. Full model (Clinical + CAFs) ---
roc_train_full <- survivalROC(
  Stime = train_df$duration,
  status = train_df$status,
  marker = train_df$risk_full,
  predict.time = predict_time,
  method = "KM"
)
roc_test_full <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_full,
  predict.time = predict_time,
  method = "KM"
)
par(mfrow = c(1, 2))
plot(
  roc_train_full$FP,
  roc_train_full$TP,
  type = "l",
  col = "blue",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Train | Clinical + CAFs (Ridge)\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_train_full$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
plot(
  roc_test_full$FP,
  roc_test_full$TP,
  type = "l",
  col = "red",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Test | Clinical + CAFs (Ridge)\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_test_full$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
par(mfrow = c(1, 1))

# --- 8b. CAFs only ---
roc_train_CAFs <- survivalROC(
  Stime = train_df$duration,
  status = train_df$status,
  marker = train_df$risk_CAFs,
  predict.time = predict_time,
  method = "KM"
)
roc_test_CAFs <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_CAFs,
  predict.time = predict_time,
  method = "KM"
)
par(mfrow = c(1, 2))
plot(
  roc_train_CAFs$FP,
  roc_train_CAFs$TP,
  type = "l",
  col = "blue",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Train | CAFs only (Ridge)\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_train_CAFs$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
plot(
  roc_test_CAFs$FP,
  roc_test_CAFs$TP,
  type = "l",
  col = "red",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Test | CAFs only (Ridge)\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_test_CAFs$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
par(mfrow = c(1, 1))

# --- 8c. Clinical only ---
roc_train_clin <- survivalROC(
  Stime = train_df$duration,
  status = train_df$status,
  marker = train_df$risk_clinical,
  predict.time = predict_time,
  method = "KM"
)
roc_test_clin <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_clinical,
  predict.time = predict_time,
  method = "KM"
)
par(mfrow = c(1, 2))
plot(
  roc_train_clin$FP,
  roc_train_clin$TP,
  type = "l",
  col = "blue",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Train | Clinical only\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_train_clin$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
plot(
  roc_test_clin$FP,
  roc_test_clin$TP,
  type = "l",
  col = "red",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0(
    "Test | Clinical only\n",
    predict_time,
    "-yr OS  AUC = ",
    round(roc_test_clin$AUC, 3)
  )
)
abline(a = 0, b = 1, lty = 2, col = "gray")
par(mfrow = c(1, 1))

# =============================================================================
# Section 9: Compare 3 Models on Test Set (at 5 years)
# =============================================================================
predict_time <- 5

roc_clin <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_clinical,
  predict.time = predict_time,
  method = "KM"
)
roc_CAFS <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_CAFs,
  predict.time = predict_time,
  method = "KM"
)
roc_full <- survivalROC(
  Stime = test_df$duration,
  status = test_df$status,
  marker = test_df$risk_full,
  predict.time = predict_time,
  method = "KM"
)

plot(
  roc_clin$FP,
  roc_clin$TP,
  type = "l",
  col = "blue",
  lwd = 2,
  xlab = "1 - Specificity",
  ylab = "Sensitivity",
  main = paste0("Test Set: ", predict_time, "-Year OS | Comparison of 3 Models")
)
lines(roc_CAFS$FP, roc_CAFS$TP, col = "green", lwd = 2)
lines(roc_full$FP, roc_full$TP, col = "red", lwd = 2)
abline(a = 0, b = 1, lty = 2, col = "gray")
legend(
  "bottomright",
  legend = c(
    paste0("Clinical only   AUC = ", round(roc_clin$AUC, 3)),
    paste0("CAFs only       AUC = ", round(roc_CAFS$AUC, 3)),
    paste0("Clinical + CAFs AUC = ", round(roc_full$AUC, 3))
  ),
  col = c("blue", "green", "red"),
  lwd = 2
)

# =============================================================================
# Section 10: Time-dependent AUC (1-5 years, Train vs Test)
# =============================================================================
time_points <- 1:5

compute_auc_df <- function(df, split_label) {
  do.call(
    rbind,
    lapply(time_points, function(tp) {
      roc_clin <- survivalROC(
        Stime = df$duration,
        status = df$status,
        marker = df$risk_clinical,
        predict.time = tp,
        method = "KM"
      )
      roc_CAFS <- survivalROC(
        Stime = df$duration,
        status = df$status,
        marker = df$risk_CAFs,
        predict.time = tp,
        method = "KM"
      )
      roc_full <- survivalROC(
        Stime = df$duration,
        status = df$status,
        marker = df$risk_full,
        predict.time = tp,
        method = "KM"
      )
      data.frame(
        time = rep(tp, 3),
        model = c("Clinical only", "CAFs only", "Clinical + CAFs"),
        AUC = c(roc_clin$AUC, roc_CAFS$AUC, roc_full$AUC),
        split = split_label
      )
    })
  )
}

auc_df <- rbind(
  compute_auc_df(train_df, "Train"),
  compute_auc_df(test_df, "Test")
)

auc_plot_theme <- list(
  geom_line(linewidth = 1.2),
  geom_point(size = 3),
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray60"),
  scale_x_continuous(breaks = time_points),
  scale_y_continuous(limits = c(0.4, 1)),
  scale_color_manual(
    values = c(
      "Clinical only" = "#1F77B4",
      "CAFs only" = "#2CA02C",
      "Clinical + CAFs" = "#D62728"
    )
  ),
  labs(x = "Time (Years)", y = "AUC", color = "Model"),
  theme_bw(),
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )
)

p_train <- ggplot(
  subset(auc_df, split == "Train"),
  aes(x = time, y = AUC, color = model, group = model)
) +
  auc_plot_theme +
  labs(title = "Time-dependent AUC — Train (Ridge Cox)")

p_test <- ggplot(
  subset(auc_df, split == "Test"),
  aes(x = time, y = AUC, color = model, group = model)
) +
  auc_plot_theme +
  labs(title = "Time-dependent AUC — Test (Ridge Cox)")

p_train +
  p_test +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# =============================================================================
# Section 11: Bootstrap Optimism Correction
# Combined Model (Clinical + CAFs)
# =============================================================================

# -----------------------------------------------------------------------------
# 11.1 Settings
# -----------------------------------------------------------------------------

set.seed(20261203)

B <- 1000
predict_time <- 3
nfolds <- 5

# Use the complete eligible TCGA cohort
bootstrap_data <- TCGA_data

# Define the model matrix using the complete cohort
X_full_template <- model.matrix(
  f_full,
  data = bootstrap_data
)

target_columns <- colnames(X_full_template)

# Clinical variables are unpenalized (0)
# CAF genes are penalized (1)
penalty_full <- ifelse(
  target_columns %in% genes,
  1,
  0
)

# Check missing values before fitting
if (anyNA(bootstrap_data)) {
  stop("Missing values detected. Handle missing data before bootstrap analysis.")
}

# -----------------------------------------------------------------------------
# 11.2 Function to create an aligned model matrix
# -----------------------------------------------------------------------------

make_aligned_matrix <- function(data) {
  
  X <- model.matrix(
    f_full,
    data = data
  )
  
  X_aligned <- matrix(
    0,
    nrow = nrow(X),
    ncol = length(target_columns),
    dimnames = list(NULL, target_columns)
  )
  
  common_columns <- intersect(
    colnames(X),
    target_columns
  )
  
  X_aligned[, common_columns] <- X[, common_columns, drop = FALSE]
  
  return(X_aligned)
}

# -----------------------------------------------------------------------------
# 11.3 Function to fit Ridge Cox with 5-fold CV
# -----------------------------------------------------------------------------

fit_combined_model <- function(data) {
  
  X <- make_aligned_matrix(data)
  
  y <- Surv(
    data$duration,
    data$status
  )
  
  # Stratified 5-fold cross-validation
  foldid <- caret::createFolds(
    factor(data$status),
    k = nfolds,
    list = FALSE
  )
  
  # Select lambda within the current training/resampled dataset
  cv_fit <- cv.glmnet(
    x = X,
    y = y,
    family = "cox",
    alpha = 0,
    nfolds = nfolds,
    foldid = foldid,
    penalty.factor = penalty_full
  )
  
  # Fit the final Ridge Cox model using selected lambda
  final_fit <- glmnet(
    x = X,
    y = y,
    family = "cox",
    alpha = 0,
    lambda = cv_fit$lambda.min,
    penalty.factor = penalty_full
  )
  
  return(list(
    model = final_fit,
    lambda = cv_fit$lambda.min
  ))
}

# -----------------------------------------------------------------------------
# 11.4 Function to calculate 3-year time-dependent AUC
# -----------------------------------------------------------------------------

calculate_auc <- function(data, risk_score) {
  
  roc_result <- survivalROC(
    Stime = data$duration,
    status = data$status,
    marker = risk_score,
    predict.time = predict_time,
    method = "KM"
  )
  
  return(as.numeric(roc_result$AUC))
}

# -----------------------------------------------------------------------------
# 11.5 Apparent AUC using the complete original cohort
# -----------------------------------------------------------------------------

cat("Fitting the original Combined model...\n")

original_fit <- fit_combined_model(bootstrap_data)

X_original <- make_aligned_matrix(bootstrap_data)

risk_original <- as.numeric(
  predict(
    original_fit$model,
    newx = X_original,
    type = "link"
  )
)

apparent_auc <- calculate_auc(
  bootstrap_data,
  risk_original
)

cat("Original lambda:", original_fit$lambda, "\n")
cat("Apparent 3-year AUC:", apparent_auc, "\n")

# -----------------------------------------------------------------------------
# 11.6 Bootstrap resampling
# -----------------------------------------------------------------------------

bootstrap_results <- data.frame(
  iteration = integer(),
  lambda = numeric(),
  bootstrap_auc = numeric(),
  original_auc = numeric(),
  optimism = numeric()
)

cat("\nStarting bootstrap iterations...\n")

for (b in seq_len(B)) {
  
  tryCatch({
    
    # Random sampling with replacement
    set.seed(20261203 + b)
    
    boot_index <- sample(
      seq_len(nrow(bootstrap_data)),
      size = nrow(bootstrap_data),
      replace = TRUE
    )
    
    boot_data <- bootstrap_data[boot_index, , drop = FALSE]
    
    # Refit model and retune lambda in each bootstrap sample
    boot_fit <- fit_combined_model(boot_data)
    
    # AUC evaluated within the bootstrap sample
    X_boot <- make_aligned_matrix(boot_data)
    
    risk_boot <- as.numeric(
      predict(
        boot_fit$model,
        newx = X_boot,
        type = "link"
      )
    )
    
    auc_boot <- calculate_auc(
      boot_data,
      risk_boot
    )
    
    # Evaluate the same bootstrap model in the original cohort
    risk_test <- as.numeric(
      predict(
        boot_fit$model,
        newx = X_original,
        type = "link"
      )
    )
    
    auc_original <- calculate_auc(
      bootstrap_data,
      risk_test
    )
    
    # Calculate optimism
    optimism <- auc_boot - auc_original
    
    bootstrap_results[nrow(bootstrap_results) + 1, ] <- list(
      b,
      boot_fit$lambda,
      auc_boot,
      auc_original,
      optimism
    )
    
  }, error = function(e) {
    
    cat(
      "Iteration", b,
      "failed:", conditionMessage(e), "\n"
    )
    
  })
  
  if (b %% 50 == 0) {
    cat("Completed:", b, "/", B, "\n")
  }
}

# -----------------------------------------------------------------------------
# 11.7 Calculate optimism-corrected AUC
# -----------------------------------------------------------------------------

mean_optimism <- mean(
  bootstrap_results$optimism,
  na.rm = TRUE
)

corrected_auc <- apparent_auc - mean_optimism

# Summary
bootstrap_summary <- data.frame(
  Parameter = c(
    "Apparent AUC",
    "Mean optimism",
    "Optimism-corrected AUC"
  ),
  Value = c(
    apparent_auc,
    mean_optimism,
    corrected_auc
  )
)

cat("\n===== Bootstrap Optimism Correction Results =====\n")

print(bootstrap_summary)

cat(
  "\nSuccessful iterations:",
  nrow(bootstrap_results),
  "/", B, "\n"
)

cat(
  "Failed iterations:",
  B - nrow(bootstrap_results), "\n"
)

# Save results
write.csv(
  bootstrap_results,
  "Bootstrap_Individual_Results.csv",
  row.names = FALSE
)

write.csv(
  bootstrap_summary,
  "Bootstrap_Summary.csv",
  row.names = FALSE
)


# =============================================================================
# Section 12: Paired Bootstrap 95% CI for 3-Year AUC Difference
# Clinical + CAFs vs Clinical-only
# =============================================================================

# -----------------------------------------------------------------------------
# 12.1 Settings
# -----------------------------------------------------------------------------

set.seed(20261204)

B <- 2000
predict_time <- 3

# Use the original test set and fixed risk scores
paired_data <- test_df %>%
  dplyr::select(
    duration,
    status,
    risk_clinical,
    risk_full
  ) %>%
  filter(
    complete.cases(.),
    duration > 0
  )

n_test <- nrow(paired_data)

cat("Test set sample size:", n_test, "\n")
cat("Number of events:", sum(paired_data$status == 1), "\n")

# -----------------------------------------------------------------------------
# 12.2 Function to calculate time-dependent AUC
# -----------------------------------------------------------------------------

calculate_td_auc <- function(data, marker, time_point = 3) {
  
  roc_result <- survivalROC(
    Stime = data$duration,
    status = data$status,
    marker = data[[marker]],
    predict.time = time_point,
    method = "KM"
  )
  
  return(as.numeric(roc_result$AUC))
}

# -----------------------------------------------------------------------------
# 12.3 Original AUCs and observed difference
# -----------------------------------------------------------------------------

auc_clinical_original <- calculate_td_auc(
  paired_data,
  "risk_clinical",
  predict_time
)

auc_combined_original <- calculate_td_auc(
  paired_data,
  "risk_full",
  predict_time
)

observed_difference <- (
  auc_combined_original - auc_clinical_original
)

cat("\n===== Original Test Set Results =====\n")

cat("Clinical-only AUC:",
    auc_clinical_original, "\n")

cat("Combined model AUC:",
    auc_combined_original, "\n")

cat("Observed AUC difference:",
    observed_difference, "\n")

# -----------------------------------------------------------------------------
# 12.4 Paired bootstrap resampling
# -----------------------------------------------------------------------------

bootstrap_auc_results <- data.frame(
  iteration = integer(),
  auc_clinical = numeric(),
  auc_combined = numeric(),
  auc_difference = numeric()
)

set.seed(20261204)

for (b in seq_len(B)) {
  
  tryCatch({
    
    # Sample the same patients for both models
    boot_index <- sample.int(
      n = n_test,
      size = n_test,
      replace = TRUE
    )
    
    boot_data <- paired_data[
      boot_index,
      ,
      drop = FALSE
    ]
    
    # Clinical-only AUC
    auc_clin <- calculate_td_auc(
      boot_data,
      "risk_clinical",
      predict_time
    )
    
    # Combined model AUC
    auc_comb <- calculate_td_auc(
      boot_data,
      "risk_full",
      predict_time
    )
    
    # Paired difference
    auc_diff <- auc_comb - auc_clin
    
    if (
      all(is.finite(c(auc_clin, auc_comb, auc_diff)))
    ) {
      
      bootstrap_auc_results[
        nrow(bootstrap_auc_results) + 1,
      ] <- list(
        b,
        auc_clin,
        auc_comb,
        auc_diff
      )
    }
    
  }, error = function(e) {
    
    # Skip unsuccessful bootstrap samples
    
  })
  
  if (b %% 100 == 0) {
    cat("Completed:", b, "/", B, "\n")
  }
}

# -----------------------------------------------------------------------------
# 12.5 Calculate 95% Bootstrap Confidence Interval
# -----------------------------------------------------------------------------

valid_bootstrap <- bootstrap_auc_results$auc_difference

if (length(valid_bootstrap) < 100) {
  stop("Too few successful bootstrap iterations.")
}

bootstrap_CI <- quantile(
  valid_bootstrap,
  probs = c(0.025, 0.975),
  na.rm = TRUE,
  names = FALSE
)

mean_bootstrap_difference <- mean(
  valid_bootstrap,
  na.rm = TRUE
)

# -----------------------------------------------------------------------------
# 12.6 Final Summary
# -----------------------------------------------------------------------------

paired_bootstrap_summary <- data.frame(
  Parameter = c(
    "Clinical-only AUC",
    "Combined model AUC",
    "Observed AUC difference",
    "Mean bootstrap AUC difference",
    "95% CI lower limit",
    "95% CI upper limit"
  ),
  
  Value = c(
    auc_clinical_original,
    auc_combined_original,
    observed_difference,
    mean_bootstrap_difference,
    bootstrap_CI[1],
    bootstrap_CI[2]
  )
)

cat("\n===== Paired Bootstrap Results =====\n")

print(paired_bootstrap_summary)

cat(
  "\nSuccessful bootstrap iterations:",
  length(valid_bootstrap), "/", B, "\n"
)

cat(
  "Failed bootstrap iterations:",
  B - length(valid_bootstrap), "\n"
)

# -----------------------------------------------------------------------------
# 12.7 Interpretation
# -----------------------------------------------------------------------------

if (bootstrap_CI[1] > 0) {
  
  cat(
    "\nThe 95% bootstrap CI excludes zero.",
    "\nThe combined model demonstrates higher 3-year AUC",
    "than the clinical-only model in this test set.\n"
  )
  
} else if (bootstrap_CI[2] < 0) {
  
  cat(
    "\nThe 95% bootstrap CI is below zero.",
    "\nThe combined model has lower 3-year AUC",
    "than the clinical-only model in this test set.\n"
  )
  
} else {
  
  cat(
    "\nThe 95% bootstrap CI includes zero.",
    "\nThe improvement in 3-year AUC is not",
    "conclusively demonstrated.\n"
  )
}

# -----------------------------------------------------------------------------
# 12.8 Save Results
# -----------------------------------------------------------------------------

write.csv(
  bootstrap_auc_results,
  "Paired_Bootstrap_AUC_Individual_Results.csv",
  row.names = FALSE
)

write.csv(
  paired_bootstrap_summary,
  "Paired_Bootstrap_AUC_Summary.csv",
  row.names = FALSE
)



# =============================================================================
# Section 13: 3-Year Calibration Assessment and IPCW Brier Score
# Clinical-only vs Clinical + CAFs
# =============================================================================

# -----------------------------------------------------------------------------
# 13.1 Settings and data preparation
# -----------------------------------------------------------------------------

set.seed(20261205)

calibration_time <- 3
B_calibration <- 2000
B_brier <- 2000

# Use the original training and test sets
calibration_train <- train_df
calibration_test <- test_df

# Check required variables
required_train <- c(
  "duration", "status", "risk_clinical", "risk_full"
)

required_test <- c(
  "duration", "status", "risk_clinical", "risk_full"
)

if (!all(required_train %in% names(calibration_train))) {
  stop("Required variables are missing from calibration_train.")
}

if (!all(required_test %in% names(calibration_test))) {
  stop("Required variables are missing from calibration_test.")
}

if (
  anyNA(calibration_train[, required_train]) ||
  anyNA(calibration_test[, required_test])
) {
  stop("Missing values detected in calibration data.")
}

if (
  !all(calibration_train$status %in% c(0, 1)) ||
  !all(calibration_test$status %in% c(0, 1))
) {
  stop("Status must be coded as 0 = censored and 1 = event.")
}

if (max(calibration_train$duration) < calibration_time) {
  stop("Training follow-up does not reach 3 years.")
}

# -----------------------------------------------------------------------------
# 13.2 Estimate baseline cumulative hazard using Breslow estimator
# -----------------------------------------------------------------------------

# This function estimates the baseline cumulative hazard at a specified time.
# The linear predictor is centered using the maximum training LP to avoid
# numerical overflow. The same centering constant is applied to test LPs.

estimate_breslow_H0 <- function(time, status, lp, t0) {
  
  center_value <- max(lp)
  
  lp_centered <- lp - center_value
  
  event_times <- sort(unique(
    time[status == 1 & time <= t0]
  ))
  
  if (length(event_times) == 0) {
    stop("No events occurred before the prediction time.")
  }
  
  cumulative_hazard <- 0
  
  for (event_time in event_times) {
    
    d_t <- sum(
      time == event_time & status == 1
    )
    
    risk_set <- time >= event_time
    
    denominator <- sum(
      exp(lp_centered[risk_set])
    )
    
    if (!is.finite(denominator) || denominator <= 0) {
      stop("Invalid Breslow risk-set denominator.")
    }
    
    cumulative_hazard <- cumulative_hazard +
      d_t / denominator
  }
  
  return(list(
    H0 = cumulative_hazard,
    center = center_value
  ))
}

# -----------------------------------------------------------------------------
# 13.3 Calculate predicted 3-year survival probabilities
# -----------------------------------------------------------------------------

predict_survival_3yr <- function(
    train_time,
    train_status,
    train_lp,
    test_lp,
    t0
) {
  
  baseline <- estimate_breslow_H0(
    time = train_time,
    status = train_status,
    lp = train_lp,
    t0 = t0
  )
  
  test_lp_centered <- test_lp - baseline$center
  
  predicted_survival <- exp(
    -baseline$H0 * exp(test_lp_centered)
  )
  
  return(list(
    survival = predicted_survival,
    baseline_hazard = baseline$H0
  ))
}

# Clinical-only model
pred_clinical <- predict_survival_3yr(
  train_time = calibration_train$duration,
  train_status = calibration_train$status,
  train_lp = calibration_train$risk_clinical,
  test_lp = calibration_test$risk_clinical,
  t0 = calibration_time
)

# Combined clinical + CAF model
pred_combined <- predict_survival_3yr(
  train_time = calibration_train$duration,
  train_status = calibration_train$status,
  train_lp = calibration_train$risk_full,
  test_lp = calibration_test$risk_full,
  t0 = calibration_time
)

# Store predictions
calibration_test$pred_clinical <- pred_clinical$survival
calibration_test$pred_combined <- pred_combined$survival

# Check predicted probabilities
if (
  any(!is.finite(calibration_test$pred_clinical)) ||
  any(!is.finite(calibration_test$pred_combined)) ||
  any(calibration_test$pred_clinical < 0 |
      calibration_test$pred_clinical > 1) ||
  any(calibration_test$pred_combined < 0 |
      calibration_test$pred_combined > 1)
) {
  stop("Invalid predicted survival probabilities.")
}

cat("\n===== Baseline Cumulative Hazard at 3 Years =====\n")
cat("Clinical-only:", pred_clinical$baseline_hazard, "\n")
cat("Clinical + CAFs:", pred_combined$baseline_hazard, "\n")

# -----------------------------------------------------------------------------
# 13.4 Function to estimate observed survival using Kaplan-Meier
# -----------------------------------------------------------------------------

get_km_survival <- function(data, t0) {
  
  km_fit <- survfit(
    Surv(duration, status) ~ 1,
    data = data,
    conf.type = "log-log"
  )
  
  km_summary <- summary(
    km_fit,
    times = t0,
    extend = TRUE
  )
  
  if (length(km_summary$surv) == 0) {
    return(NA_real_)
  }
  
  return(as.numeric(km_summary$surv[1]))
}

# -----------------------------------------------------------------------------
# 13.5 Grouped calibration with bootstrap uncertainty
# -----------------------------------------------------------------------------

# Patients are divided into four groups according to predicted survival.
# Group 1 = lowest predicted survival.
# Group 4 = highest predicted survival.
#
# Bootstrap confidence intervals are calculated separately for:
# 1. Mean predicted survival
# 2. Observed Kaplan-Meier survival

calculate_grouped_calibration <- function(
    data,
    prediction_variable,
    model_name,
    t0,
    B
) {
  
  calibration_data <- data %>%
    dplyr::select(
      duration,
      status,
      predicted = all_of(prediction_variable)
    ) %>%
    mutate(
      group = dplyr::ntile(predicted, 4)
    )
  
  results <- list()
  
  for (g in 1:4) {
    
    group_data <- calibration_data %>%
      filter(group == g)
    
    n_group <- nrow(group_data)
    
    if (n_group < 2) {
      stop("A calibration group contains fewer than 2 patients.")
    }
    
    # Original estimates
    predicted_mean <- mean(group_data$predicted)
    
    observed_km <- get_km_survival(
      group_data,
      t0
    )
    
    # Bootstrap estimates
    boot_predicted <- numeric(B)
    boot_observed <- numeric(B)
    
    for (b in seq_len(B)) {
      
      boot_index <- sample.int(
        n = n_group,
        size = n_group,
        replace = TRUE
      )
      
      boot_data <- group_data[
        boot_index,
        ,
        drop = FALSE
      ]
      
      boot_predicted[b] <- mean(
        boot_data$predicted
      )
      
      boot_observed[b] <- get_km_survival(
        boot_data,
        t0
      )
    }
    
    # Percentile bootstrap confidence intervals
    predicted_ci <- quantile(
      boot_predicted,
      probs = c(0.025, 0.975),
      na.rm = TRUE,
      names = FALSE
    )
    
    observed_ci <- quantile(
      boot_observed,
      probs = c(0.025, 0.975),
      na.rm = TRUE,
      names = FALSE
    )
    
    results[[g]] <- data.frame(
      model = model_name,
      group = g,
      n = n_group,
      predicted = predicted_mean,
      predicted_lower = predicted_ci[1],
      predicted_upper = predicted_ci[2],
      observed = observed_km,
      observed_lower = observed_ci[1],
      observed_upper = observed_ci[2]
    )
  }
  
  return(bind_rows(results))
}

# Clinical-only calibration
calibration_clinical <- calculate_grouped_calibration(
  data = calibration_test,
  prediction_variable = "pred_clinical",
  model_name = "Clinical-only",
  t0 = calibration_time,
  B = B_calibration
)

# Combined model calibration
calibration_combined <- calculate_grouped_calibration(
  data = calibration_test,
  prediction_variable = "pred_combined",
  model_name = "Clinical + CAFs",
  t0 = calibration_time,
  B = B_calibration
)

calibration_results <- bind_rows(
  calibration_clinical,
  calibration_combined
)

cat("\n===== 3-Year Grouped Calibration Results =====\n")
print(calibration_results)

write.csv(
  calibration_results,
  "Three_Year_Calibration_Results.csv",
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 13.6 Calibration plot
# -----------------------------------------------------------------------------

calibration_plot <- ggplot(
  calibration_results,
  aes(
    x = predicted,
    y = observed
  )
) +
  
  # Perfect calibration reference line
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  
  # Horizontal confidence intervals for predicted survival
  geom_segment(
    aes(
      x = predicted_lower,
      xend = predicted_upper,
      y = observed,
      yend = observed
    ),
    linewidth = 0.7,
    color = "#1F77B4"
  ) +
  
  # Vertical confidence intervals for observed survival
  geom_errorbar(
    aes(
      ymin = observed_lower,
      ymax = observed_upper
    ),
    width = 0.015,
    linewidth = 0.7,
    color = "#1F77B4"
  ) +
  
  geom_point(
    size = 3,
    color = "#D62728"
  ) +
  
  geom_text(
    aes(label = paste0("Q", group)),
    nudge_y = 0.035,
    size = 3.5
  ) +
  
  facet_wrap(~ model) +
  
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  
  coord_equal() +
  
  labs(
    title = "3-Year Calibration Plot",
    x = "Predicted 3-Year Overall Survival",
    y = "Observed 3-Year Overall Survival"
  ) +
  
  theme_bw() +
  
  theme(
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    ),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    strip.text = element_text(
      size = 11,
      face = "bold"
    )
  )

print(calibration_plot)

ggsave(
  "Three_Year_Calibration_Plot.png",
  calibration_plot,
  width = 9,
  height = 5,
  dpi = 300
)

# -----------------------------------------------------------------------------
# 13.7 Estimate censoring distribution from training set
# -----------------------------------------------------------------------------

# Censoring is treated as the event in the reverse Kaplan-Meier estimator.
# G(t) represents the probability of remaining uncensored beyond time t.

get_censoring_survival <- function(
    time,
    status,
    t0,
    left_limit = FALSE
) {
  
  censoring_times <- sort(unique(time))
  
  G <- 1
  
  for (u in censoring_times) {
    
    include_time <- if (left_limit) {
      u < t0
    } else {
      u <= t0
    }
    
    if (!include_time) {
      break
    }
    
    n_risk <- sum(time >= u)
    
    d_censor <- sum(
      time == u & status == 0
    )
    
    if (n_risk > 0) {
      G <- G * (1 - d_censor / n_risk)
    }
  }
  
  return(G)
}

# Censoring survival probability at 3 years
G_3yr <- get_censoring_survival(
  time = calibration_train$duration,
  status = calibration_train$status,
  t0 = calibration_time,
  left_limit = FALSE
)

if (!is.finite(G_3yr) || G_3yr <= 0) {
  stop("Censoring survival probability at 3 years is zero or invalid.")
}

cat("\nCensoring survival probability at 3 years:", G_3yr, "\n")

# -----------------------------------------------------------------------------
# 13.8 Calculate IPCW Brier score
# -----------------------------------------------------------------------------

calculate_ipcw_brier <- function(
    data,
    prediction_variable,
    train_data,
    t0
) {
  
  predicted <- data[[prediction_variable]]
  
  # Censoring probability immediately before each observed event time
  G_event <- vapply(
    data$duration,
    function(u) {
      get_censoring_survival(
        time = train_data$duration,
        status = train_data$status,
        t0 = u,
        left_limit = TRUE
      )
    },
    numeric(1)
  )
  
  # Censoring probability at the prediction time
  G_t <- get_censoring_survival(
    time = train_data$duration,
    status = train_data$status,
    t0 = t0,
    left_limit = FALSE
  )
  
  if (
    any(!is.finite(G_event[data$status == 1 &
                           data$duration <= t0])) ||
    any(G_event[data$status == 1 &
                data$duration <= t0] <= 0) ||
    !is.finite(G_t) ||
    G_t <= 0
  ) {
    stop("Invalid censoring weights. IPCW Brier score cannot be estimated.")
  }
  
  # Individuals who experienced the event by t0
  event_by_t <- (
    data$status == 1 &
      data$duration <= t0
  )
  
  # Individuals known to be alive beyond t0
  alive_beyond_t <- data$duration > t0
  
  # Censored before or at t0: outcome is unknown and contribution is zero
  brier_contribution <- rep(0, nrow(data))
  
  # Event by t0: observed survival status = 0
  brier_contribution[event_by_t] <-
    predicted[event_by_t]^2 /
    G_event[event_by_t]
  
  # Alive beyond t0: observed survival status = 1
  brier_contribution[alive_beyond_t] <-
    (1 - predicted[alive_beyond_t])^2 /
    G_t
  
  return(mean(brier_contribution))
}

# Original test-set Brier scores
brier_clinical <- calculate_ipcw_brier(
  data = calibration_test,
  prediction_variable = "pred_clinical",
  train_data = calibration_train,
  t0 = calibration_time
)

brier_combined <- calculate_ipcw_brier(
  data = calibration_test,
  prediction_variable = "pred_combined",
  train_data = calibration_train,
  t0 = calibration_time
)

# -----------------------------------------------------------------------------
# 13.9 Bootstrap 95% CI for IPCW Brier scores
# -----------------------------------------------------------------------------

set.seed(20261205)

bootstrap_brier <- function(
    data,
    prediction_variable,
    train_data,
    t0,
    B
) {
  
  n <- nrow(data)
  
  bootstrap_scores <- numeric(B)
  
  for (b in seq_len(B)) {
    
    boot_index <- sample.int(
      n = n,
      size = n,
      replace = TRUE
    )
    
    boot_data <- data[
      boot_index,
      ,
      drop = FALSE
    ]
    
    bootstrap_scores[b] <- calculate_ipcw_brier(
      data = boot_data,
      prediction_variable = prediction_variable,
      train_data = train_data,
      t0 = t0
    )
  }
  
  return(bootstrap_scores)
}

boot_brier_clinical <- bootstrap_brier(
  data = calibration_test,
  prediction_variable = "pred_clinical",
  train_data = calibration_train,
  t0 = calibration_time,
  B = B_brier
)

boot_brier_combined <- bootstrap_brier(
  data = calibration_test,
  prediction_variable = "pred_combined",
  train_data = calibration_train,
  t0 = calibration_time,
  B = B_brier
)

# Calculate percentile confidence intervals
brier_clinical_ci <- quantile(
  boot_brier_clinical,
  probs = c(0.025, 0.975),
  na.rm = TRUE,
  names = FALSE
)

brier_combined_ci <- quantile(
  boot_brier_combined,
  probs = c(0.025, 0.975),
  na.rm = TRUE,
  names = FALSE
)

# -----------------------------------------------------------------------------
# 13.10 Final Brier score summary
# -----------------------------------------------------------------------------

brier_summary <- data.frame(
  Model = c(
    "Clinical-only",
    "Clinical + CAFs"
  ),
  
  Brier_Score = c(
    brier_clinical,
    brier_combined
  ),
  
  CI_lower = c(
    brier_clinical_ci[1],
    brier_combined_ci[1]
  ),
  
  CI_upper = c(
    brier_clinical_ci[2],
    brier_combined_ci[2]
  )
)

cat("\n===== 3-Year IPCW Brier Score Results =====\n")
print(brier_summary)

write.csv(
  brier_summary,
  "Three_Year_IPCW_Brier_Score.csv",
  row.names = FALSE
)

cat("\nSection 13 completed successfully.\n")

# =============================================================================
# Export Calibration Results as CSV
# =============================================================================

write.csv(
  calibration_results,
  "Three_Year_Calibration_Results.csv",
  row.names = FALSE
)

write.csv(
  brier_summary,
  "Three_Year_IPCW_Brier_Score.csv",
  row.names = FALSE
)

cat("CSV files exported to:", getwd(), "\n")