# ==============================================================================
# Machine-learning prediction of continuous monthly positivity rates
# ==============================================================================
# Five algorithms: Random Forest, XGBoost, LightGBM, Elastic Net and CatBoost.
# The original analysis showed negative R2 for all models; therefore the main
# manuscript uses binary classification of high-positivity months instead.

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(tidyr)
library(ranger)
library(xgboost)
library(lightgbm)
library(glmnet)
library(catboost)
library(fastshap)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))
source(here::here("R", "02_constants.R"))

df_clean <- read_input_table("summary_by_Province_City_Month.xlsx") %>%
  filter(!is.na(total_tests), !is.na(positive_rate))

model_df <- df_clean %>%
  mutate(
    City = as.factor(City),
    log_total_tests = log(total_tests)
  )

# Set LEGIONELLA_INCLUDE_HUMIDITY=1 to add lagged relative humidity predictors.
include_humidity <- identical(Sys.getenv("LEGIONELLA_INCLUDE_HUMIDITY", "0"), "1")
selected_features <- if (include_humidity) {
  c(METEO_LAGS, "log_total_tests")
} else {
  c(TEMPERATURE_LAGS, "log_total_tests")
}

features <- intersect(selected_features, names(model_df))
stopifnot(length(features) > 0)

evaluate_reg <- function(pred, actual) {
  pred <- pmin(pmax(pred, 0), 1)
  data.frame(
    RMSE = sqrt(mean((pred - actual)^2)),
    MAE = mean(abs(pred - actual)),
    R2 = 1 - sum((pred - actual)^2) / sum((actual - mean(actual))^2)
  )
}

results_all <- list()
shap_means_list <- list()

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

  y_train <- train_data$positive_rate
  y_val <- val_data$positive_rate
  y_test <- test_data$positive_rate

  # Random Forest
  rf_model <- ranger(
    x = X_train, y = y_train, num.trees = 500,
    mtry = floor(sqrt(ncol(X_train))), importance = "impurity", verbose = FALSE
  )
  pred_rf <- predict(rf_model, data = X_test)$predictions

  # XGBoost
  dtrain <- xgb.DMatrix(data = X_train, label = y_train)
  dval <- xgb.DMatrix(data = X_val, label = y_val)
  dtest <- xgb.DMatrix(data = X_test, label = y_test)
  xgb_model <- xgb.train(
    params = list(objective = "reg:squarederror", eval_metric = "rmse",
                  max_depth = 6, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8),
    data = dtrain, nrounds = 1000,
    watchlist = list(train = dtrain, val = dval),
    early_stopping_rounds = 20, verbose = 0
  )
  pred_xgb <- predict(xgb_model, dtest)

  # LightGBM
  lgb_train <- lgb.Dataset(data = X_train, label = y_train)
  lgb_val <- lgb.Dataset(data = X_val, label = y_val)
  lgb_model <- lgb.train(
    params = list(objective = "regression", metric = "rmse", boosting = "gbdt",
                  num_leaves = 31, learning_rate = 0.05, feature_fraction = 0.8,
                  verbosity = -1),
    data = lgb_train, valids = list(val = lgb_val), nrounds = 500,
    early_stopping_rounds = 20, verbose = -1
  )
  pred_lgb <- predict(lgb_model, X_test)

  # Elastic Net
  cv_glmnet <- cv.glmnet(x = X_train, y = y_train, alpha = 0.5,
                         family = "gaussian", nfolds = 5)
  pred_glmnet <- predict(cv_glmnet, newx = X_test, s = "lambda.min", type = "response")[, 1]

  # CatBoost
  train_pool <- catboost.load_pool(data = X_train, label = y_train)
  val_pool <- catboost.load_pool(data = X_val, label = y_val)
  test_pool <- catboost.load_pool(data = X_test, label = y_test)
  cb_model <- catboost.train(
    learn_pool = train_pool, test_pool = val_pool,
    params = list(loss_function = "RMSE", eval_metric = "RMSE",
                  iterations = 1000, learning_rate = 0.03, depth = 6,
                  random_seed = 2024, use_best_model = TRUE, verbose = 0)
  )
  pred_cb <- catboost.predict(cb_model, test_pool)

  results_all[[i]] <- bind_rows(
    evaluate_reg(pred_rf, y_test) %>% mutate(Model = "Random Forest", Seed = i),
    evaluate_reg(pred_xgb, y_test) %>% mutate(Model = "XGBoost", Seed = i),
    evaluate_reg(pred_lgb, y_test) %>% mutate(Model = "LightGBM", Seed = i),
    evaluate_reg(pred_glmnet, y_test) %>% mutate(Model = "Elastic Net", Seed = i),
    evaluate_reg(pred_cb, y_test) %>% mutate(Model = "CatBoost", Seed = i)
  )

  # Mean absolute SHAP values for the CatBoost model
  set.seed(2024 + i)
  predict_wrapper <- function(model, newdata) {
    pool <- catboost.load_pool(data = as.matrix(newdata))
    catboost.predict(model, pool)
  }
  shap_i <- fastshap::explain(
    object = cb_model, X = X_test, pred_wrapper = predict_wrapper, nsim = SHAP_NSIM
  )
  shap_means_list[[i]] <- colMeans(abs(shap_i))
}

summary_results <- bind_rows(results_all) %>%
  group_by(Model) %>%
  summarise(
    Mean_RMSE = mean(RMSE, na.rm = TRUE),
    Mean_MAE = mean(MAE, na.rm = TRUE),
    Mean_R2 = mean(R2, na.rm = TRUE),
    .groups = "drop"
  )

shap_mat <- do.call(rbind, shap_means_list)
shap_summary <- data.frame(
  Feature = colnames(shap_mat),
  Mean_MeanAbsSHAP = colMeans(shap_mat, na.rm = TRUE)
) %>% arrange(desc(Mean_MeanAbsSHAP))

tag <- paste0("continuous_", if (include_humidity) "temp_humidity" else "temp", "_", REGION)
write_xlsx(summary_results, output_path(paste0(tag, "_model_summary.xlsx")))
write_xlsx(shap_summary, output_path(paste0(tag, "_shap_summary.xlsx")))

print(summary_results)
print(shap_summary)
