# ==============================================================================
# Beta-regression GAMs: exposure-response relationships with continuous
# monthly L. pneumophila positivity rates
# ==============================================================================
# The RH lag used in the original GAM code is lag1. Set
# LEGIONELLA_GAM_RH_LAG=lag3 to run the sensitivity specification described in
# the manuscript Methods.
# Expected English column names in the input workbook:
#   male_rate, urban_rate, elderly_ratio, tap_water_ratio, bath_facility_ratio,
#   house_before_2000_ratio, heating_area_per_capita, positive_rate, City,
#   temperature_c_lag0 and relative_humidity_pct_<lag>.

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(mgcv)
library(glmmTMB)

source(here::here("R", "00_config.R"))

rh_lag <- Sys.getenv("LEGIONELLA_GAM_RH_LAG", "lag1")
stopifnot(rh_lag %in% c("lag0", "lag1", "lag2", "lag3"))
rh_var <- paste0("relative_humidity_pct_", rh_lag)

df <- read_input_table("summary_by_Province_City_Month.xlsx") %>%
  mutate(City = as.factor(City)) %>%
  filter(!is.na(positive_rate))

candidate_vars <- c(
  "male_rate", "urban_rate", "elderly_ratio", "tap_water_ratio",
  "house_before_2000_ratio", "bath_facility_ratio", "heating_area_per_capita"
)

fit_one <- function(var, data) {
  f <- as.formula(paste0(
    "positive_rate ~ s(", var, ") + s(temperature_c_lag0, k = 3) + s(",
    rh_var, ", k = 3) + s(City, bs = 're')"
  ))
  m <- gam(f, data = data, family = betar(link = "logit"), method = "REML")
  st <- as.data.frame(summary(m)$s.table)
  data.frame(
    Variable = var,
    edf = st[1, "edf"],
    Chi_sq = st[1, "Chi.sq"],
    P_value = st[1, "p-value"],
    RH_lag = rh_lag,
    row.names = NULL
  )
}

gam_results <- lapply(candidate_vars, function(v) {
  if (v == "heating_area_per_capita") {
    sub_df <- df %>% filter(!is.na(.data[[v]]))
    fit_one(v, sub_df)
  } else {
    fit_one(v, df)
  }
}) %>% bind_rows()

write_xlsx(gam_results, output_path("gam_infrastructure_results.xlsx"))
print(gam_results)
