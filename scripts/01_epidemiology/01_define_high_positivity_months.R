# ==============================================================================
# Define city-specific high-positivity months using percentile thresholds
# ==============================================================================
# Output label: high_positivity (1 = above city-specific threshold, 0 = otherwise)

library(here)
library(readxl)
library(writexl)
library(dplyr)

source(here::here("R", "00_config.R"))

df_raw <- read_input_table("summary_by_Province_City_Month.xlsx")

df <- df_raw %>%
  mutate(
    positive_rate = as.numeric(positive_rate),
    Year = as.numeric(Year),
    Month = as.numeric(Month)
  )

thresholds <- df %>%
  filter(!is.na(positive_rate)) %>%
  group_by(City) %>%
  summarise(
    p60 = quantile(positive_rate, probs = 0.60, na.rm = TRUE),
    p75 = quantile(positive_rate, probs = 0.75, na.rm = TRUE),
    p90 = quantile(positive_rate, probs = 0.90, na.rm = TRUE),
    n_valid_months = n(),
    .groups = "drop"
  )

# Use the threshold selected through LEGIONELLA_THRESHOLD (default: p75).
threshold_value <- if (THRESHOLD == "p75") "p75" else if (THRESHOLD == "p60") "p60" else "p90"

df_labeled <- df %>%
  left_join(thresholds, by = "City") %>%
  mutate(
    high_positivity = ifelse(!is.na(positive_rate) & positive_rate >= .data[[threshold_value]], 1L, 0L)
  )

write_xlsx(
  df_labeled,
  output_path(paste0("city_month_labels_", run_tag(), ".xlsx"))
)

summary_labels <- df_labeled %>%
  filter(!is.na(positive_rate)) %>%
  summarise(
    threshold = threshold_value,
    valid_city_months = n(),
    high_positivity_months = sum(high_positivity),
    pct_high_positivity = mean(high_positivity) * 100
  )

print(summary_labels)
