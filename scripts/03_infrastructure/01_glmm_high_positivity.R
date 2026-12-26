# ==============================================================================
# Binomial GLMM: socioeconomic and household infrastructure correlates of
# city-specific high-positivity months
# ==============================================================================
# Odds ratios are reported per 1-SD increase for standardised predictors.
# Expected English column names in the input workbook:
#   male_rate, elderly_ratio, urban_rate, tap_water_ratio, bath_facility_ratio,
#   house_before_2000_ratio, heating_area_per_capita, positive_rate, City,
#   temperature_c_lag0, relative_humidity_pct_lag3 (plus high_positivity or
#   positivity_rate, normalised by normalise_high_positivity()).

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(lme4)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

df <- read_input_table("summary_by_Province_City_Month.xlsx") %>%
  normalise_high_positivity() %>%
  filter(!is.na(high_positivity), !is.na(positive_rate))

zscale <- function(x) as.numeric(scale(x))

vars_to_scale <- c(
  "temperature_c_lag0", "relative_humidity_pct_lag3",
  "male_rate", "elderly_ratio", "urban_rate", "tap_water_ratio",
  "bath_facility_ratio", "house_before_2000_ratio", "heating_area_per_capita"
)

for (v in vars_to_scale) {
  df[[v]] <- zscale(df[[v]])
}

base_formula <- high_positivity ~ temperature_c_lag0 + relative_humidity_pct_lag3 + (1 | City)
base_model <- glmer(base_formula, data = df, family = binomial)

extract_or <- function(model, label) {
  fe <- fixef(model)
  se <- sqrt(diag(vcov(model)))
  data.frame(
    Model = label,
    Variable = names(fe),
    OR = exp(fe),
    CI_lower = exp(fe - 1.96 * se),
    CI_upper = exp(fe + 1.96 * se),
    P_value = 2 * pnorm(-abs(fe / se)),
    row.names = NULL
  )
}

results <- list(extract_or(base_model, "Base model"))
delta_aic <- list(data.frame(Model = "Base model", Delta_AIC = 0))

candidate_vars <- c(
  "elderly_ratio", "male_rate", "urban_rate", "tap_water_ratio",
  "bath_facility_ratio", "house_before_2000_ratio", "heating_area_per_capita"
)

for (v in candidate_vars) {
  # Central heating is only available for cities with central heating systems.
  if (v == "heating_area_per_capita") {
    sub_df <- df %>% filter(!is.na(.data[[v]]) & .data[[v]] > 0)
    sub_base <- glmer(base_formula, data = sub_df, family = binomial)
    f <- as.formula(paste0("high_positivity ~ temperature_c_lag0 + relative_humidity_pct_lag3 + ",
                           v, " + (1 | City)"))
    m <- glmer(f, data = sub_df, family = binomial)
    daic <- AIC(m) - AIC(sub_base)
    results[[length(results) + 1]] <- extract_or(m, paste0("Add ", v))
  } else {
    f <- update(base_formula, as.formula(paste0(". ~ . + ", v)))
    m <- glmer(f, data = df, family = binomial)
    daic <- AIC(m) - AIC(base_model)
    results[[length(results) + 1]] <- extract_or(m, paste0("Add ", v))
  }
  delta_aic[[length(delta_aic) + 1]] <- data.frame(Model = paste0("Add ", v), Delta_AIC = daic)
}

full_formula <- high_positivity ~ temperature_c_lag0 + relative_humidity_pct_lag3 +
  urban_rate + bath_facility_ratio + (1 | City)
full_model <- glmer(full_formula, data = df, family = binomial)
results[[length(results) + 1]] <- extract_or(full_model, "Full model: urban + bathing")
delta_aic[[length(delta_aic) + 1]] <- data.frame(
  Model = "Full model: urban + bathing", Delta_AIC = AIC(full_model) - AIC(base_model)
)

or_table <- bind_rows(results) %>%
  left_join(bind_rows(delta_aic), by = "Model")

write_xlsx(or_table, output_path("glmm_infrastructure_results.xlsx"))
print(or_table)
