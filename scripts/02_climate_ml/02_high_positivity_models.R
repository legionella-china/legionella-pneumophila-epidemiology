# ==============================================================================
# Machine-learning classification of city-specific high-positivity months
# ==============================================================================
# REGION and THRESHOLD are controlled through R/00_config.R environment variables.

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(ranger)
library(xgboost)
library(lightgbm)
library(glmnet)
library(catboost)
library(pROC)
library(fastshap)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))
source(here::here("R", "02_constants.R"))

df_raw <- read_input_table("summary_by_Province_City_Month.xlsx") %>%
  mutate(
    positive_rate = as.numeric(positive_rate),
    Year = as.numeric(Year),
    Month = as.numeric(Month)
  )

if (REGION == "north") {
  df_raw <- df_raw %>% filter(Province %in% NORTH_PROVINCES)
} else if (REGION == "south") {
  df_raw <- df_raw %>% filter(!Province %in% NORTH_PROVINCES)
}

thresholds <- df_raw %>%
  filter(!is.na(positive_rate)) %>%
  group_by(City) %>%
  summarise(threshold = quantile(positive_rate, probs = as.numeric(sub("p", "", THRESHOLD)) / 100),
            .groups = "drop")

model_df <- df_raw %>%
  filter(!is.na(total_tests)) %>%
  left_join(thresholds, by = "City") %>%
  mutate(
    City = as.factor(City),
    high_positivity = as.integer(!is.na(positive_rate) & positive_rate >= threshold),
    log_total_tests = log(total_tests)
  ) %>%
  filter(!is.na(high_positivity)) %>%
  select(-threshold)

stopifnot(length(unique(model_df$high_positivity)) == 2)

features <- intersect(CORE_CLASSIFICATION_FEATURES, names(model_df))

evaluate_class <- function(pred_prob, actual) {
  pred_class <- as.integer(pred_prob > 0.5)
  TP <- sum(pred_class == 1 & actual == 1)
  TN <- sum(pred_class == 0 & actual == 0)
  FP <- sum(pred_class == 1 & actual == 0)
  FN <- sum(pred_class == 0 & actual == 1)
  sens <- TP / (TP + FN)
  spec <- TN / (TN + FP)
  prec <- ifelse(TP + FP > 0, TP / (TP + FP), NA_real_)
  f1 <- ifelse(!is.na(prec) && !is.na(sens) && (prec + sens) > 0,
               2 * prec * sens / (prec + sens), NA_real_)
  data.frame(
    AUC = as.numeric(pROC::auc(pROC::roc(actual, pred_prob, quiet = TRUE))),
    Sensitivity = sens, Specificity = spec, Precision = prec, F1 = f1
  )
}

results_all <- list()
cb_auc <- numeric(N_REPEATS)
cb_models <- vector("list", N_REPEATS)
cb_X_test <- vector("list", N_REPEATS)
cb_y_test <- vector("list", N_REPEATS)
shap_means <- vector("list", N_REPEATS)

for (i in seq_len(N_REPEATS)) {
  set.seed(i)
  unique_cities <- unique(model_df$City)
  n_cities <- length(unique_cities)

  train_cities <- sample(unique_cities, size = floor(0.8 * n_cities))
  remaining <- setdiff(unique_cities, train_cities)
  val_cities <- sample(remaining, size = floor(0.1 * n_cities))
  test_cities <- setdiff(remaining, val_cities)

  train_data <- model_df %>% filter(City %in% train_cities)
  val_data <- model_df %>% filter(City %in% val_cities)
  test_data <- model_df %>% filter(City %in% test_cities)

  X_train <- as.matrix(train_data[, features])
  X_val <- as.matrix(val_data[, features])
  X_test <- as.matrix(test_data[, features])

  y_train <- train_data$high_positivity
  y_val <- val_data$high_positivity
  y_test <- test_data$high_positivity

  pos_count <- sum(y_train == 1)
  neg_count <- sum(y_train == 0)
  if (pos_count == 0 || neg_count == 0) stop("Training set contains only one class.")
  scale_pos_weight <- neg_count / pos_count

  # Random Forest
  rf_model <- ranger(
    x = X_train, y = as.factor(y_train), num.trees = 500,
    mtry = floor(sqrt(ncol(X_train))), probability = TRUE, verbose = FALSE
  )
  pred_rf <- predict(rf_model, data = X_test)$predictions[, "1"]

  # XGBoost
  dtrain <- xgb.DMatrix(data = X_train, label = y_train)
  dval <- xgb.DMatrix(data = X_val, label = y_val)
  dtest <- xgb.DMatrix(data = X_test, label = y_test)
  xgb_model <- xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "auc",
                  max_depth = 6, eta = 0.05, subsample = 0.8,
                  colsample_bytree = 0.8, scale_pos_weight = scale_pos_weight),
    data = dtrain, nrounds = 1000,
    watchlist = list(train = dtrain, val = dval),
    early_stopping_rounds = 20, verbose = 0
  )
  pred_xgb <- predict(xgb_model, dtest)

  # LightGBM
  lgb_train <- lgb.Dataset(data = X_train, label = y_train)
  lgb_val <- lgb.Dataset(data = X_val, label = y_val)
  lgb_model <- lgb.train(
    params = list(objective = "binary", metric = "auc", boosting = "gbdt",
                  num_leaves = 31, learning_rate = 0.05, feature_fraction = 0.8,
                  scale_pos_weight = scale_pos_weight, verbosity = -1),
    data = lgb_train, valids = list(val = lgb_val), nrounds = 500,
    early_stopping_rounds = 20, verbose = -1
  )
  pred_lgb <- predict(lgb_model, X_test)

  # Elastic Net
  cv_glmnet <- cv.glmnet(
    x = X_train, y = y_train, alpha = 0.5, family = "binomial", nfolds = 5,
    weights = ifelse(y_train == 1, scale_pos_weight, 1)
  )
  pred_glmnet <- predict(cv_glmnet, newx = X_test, s = "lambda.min", type = "response")[, 1]

  # CatBoost
  train_pool <- catboost.load_pool(data = X_train, label = y_train)
  val_pool <- catboost.load_pool(data = X_val, label = y_val)
  test_pool <- catboost.load_pool(data = X_test, label = y_test)
  cb_model <- catboost.train(
    learn_pool = train_pool, test_pool = val_pool,
    params = list(loss_function = "Logloss", eval_metric = "AUC",
                  iterations = 1000, learning_rate = 0.03, depth = 6,
                  class_weights = c(1, scale_pos_weight),
                  random_seed = 2024, use_best_model = TRUE, verbose = 0)
  )
  pred_cb <- catboost.predict(cb_model, test_pool, prediction_type = "Probability")

  results_all[[i]] <- bind_rows(
    evaluate_class(pred_rf, y_test) %>% mutate(Model = "Random Forest", Seed = i),
    evaluate_class(pred_xgb, y_test) %>% mutate(Model = "XGBoost", Seed = i),
    evaluate_class(pred_lgb, y_test) %>% mutate(Model = "LightGBM", Seed = i),
    evaluate_class(pred_glmnet, y_test) %>% mutate(Model = "Elastic Net", Seed = i),
    evaluate_class(pred_cb, y_test) %>% mutate(Model = "CatBoost", Seed = i)
  )

  cb_auc[i] <- as.numeric(pROC::auc(pROC::roc(y_test, pred_cb, quiet = TRUE)))
  cb_models[[i]] <- cb_model
  cb_X_test[[i]] <- X_test
  cb_y_test[[i]] <- y_test

  set.seed(2024 + i)
  predict_wrapper <- function(model, newdata) {
    pool <- catboost.load_pool(data = as.matrix(newdata))
    catboost.predict(model, pool, prediction_type = "Probability")
  }
  shap_i <- fastshap::explain(
    object = cb_model, X = X_test, pred_wrapper = predict_wrapper, nsim = SHAP_NSIM
  )
  shap_means[[i]] <- colMeans(abs(shap_i))
}

summary_stats <- bind_rows(results_all) %>%
  group_by(Model) %>%
  summarise(
    AUC_mean = mean(AUC, na.rm = TRUE),
    AUC_sd = sd(AUC, na.rm = TRUE),
    Sensitivity_mean = mean(Sensitivity, na.rm = TRUE),
    Specificity_mean = mean(Specificity, na.rm = TRUE),
    Precision_mean = mean(Precision, na.rm = TRUE),
    F1_mean = mean(F1, na.rm = TRUE),
    .groups = "drop"
  )

best_idx <- which.min(abs(cb_auc - mean(cb_auc)))
predict_wrapper <- function(model, newdata) {
  pool <- catboost.load_pool(data = as.matrix(newdata))
  catboost.predict(model, pool, prediction_type = "Probability")
}
set.seed(2024 + best_idx)
shap_values_best <- fastshap::explain(
  object = cb_models[[best_idx]], X = cb_X_test[[best_idx]],
  pred_wrapper = predict_wrapper, nsim = SHAP_NSIM
)

shap_mat <- do.call(rbind, shap_means)
shap_summary <- data.frame(
  Feature = colnames(shap_mat),
  Mean_MeanAbsSHAP = colMeans(shap_mat, na.rm = TRUE),
  SD_MeanAbsSHAP = apply(shap_mat, 2, sd, na.rm = TRUE)
) %>% arrange(desc(Mean_MeanAbsSHAP))

shap_contribution <- shap_summary %>%
  filter(Feature != "log_total_tests") %>%
  mutate(Percentage = Mean_MeanAbsSHAP / sum(Mean_MeanAbsSHAP) * 100) %>%
  arrange(desc(Percentage))

tag <- run_tag()
write_xlsx(summary_stats, output_path(paste0("ml_classification_summary_", tag, ".xlsx")))
write_xlsx(shap_summary, output_path(paste0("shap_summary_", tag, ".xlsx")))
write_xlsx(shap_contribution, output_path(paste0("shap_contribution_", tag, ".xlsx")))
write_xlsx(data.frame(Feature = colnames(shap_values_best), check.names = FALSE),
           output_path(paste0("shap_matrix_columns_", tag, ".xlsx")))
catboost.save_model(cb_models[[best_idx]], output_path(paste0("catboost_best_", tag, ".cbm")))
saveRDS(shap_values_best, output_path(paste0("shap_values_best_", tag, ".rds")))

print(summary_stats)
print(shap_contribution)
