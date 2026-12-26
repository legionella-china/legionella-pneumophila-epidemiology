# ==============================================================================
# Associations of macroclimatic variables with virulence-associated features
# in environmental isolates, with and without PC1-PC4 adjustment
# ==============================================================================

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(tidyr)
library(mgcv)
library(car)

source(here::here("R", "00_config.R"))

df <- read_input_table("virulence_climate_merged.xlsx") %>%
  mutate(
    Year = as.numeric(Year),
    lat = as.numeric(lat),
    long = as.numeric(long)
  ) %>%
  drop_na(`Effector delivery system`, avg_temp, avg_RH, Year, lat, long)

extract_linear_term <- function(model, term, outcome, label) {
  s <- summary(model)$coefficients
  row <- s[term, ]
  tcrit <- qt(0.975, df.residual(model))
  data.frame(
    Outcome = outcome, Model = label, Term = term,
    Measure = "Beta", Estimate = row["Estimate"],
    CI_lower = row["Estimate"] - tcrit * row["Std. Error"],
    CI_upper = row["Estimate"] + tcrit * row["Std. Error"],
    P_value = row["Pr(>|t|)"], AIC = AIC(model),
    row.names = NULL
  )
}

extract_logistic_term <- function(model, term, outcome, label) {
  s <- summary(model)$coefficients
  row <- s[term, ]
  data.frame(
    Outcome = outcome, Model = label, Term = term,
    Measure = "Odds ratio", Estimate = exp(row["Estimate"]),
    CI_lower = exp(row["Estimate"] - 1.96 * row["Std. Error"]),
    CI_upper = exp(row["Estimate"] + 1.96 * row["Std. Error"]),
    P_value = row["Pr(>|z|)"], AIC = AIC(model),
    row.names = NULL
  )
}

linear_outcomes <- c("Effector delivery system", "Immune modulation")
linear_results <- lapply(linear_outcomes, function(outcome) {
  f_unadj <- as.formula(paste0("`", outcome, "` ~ avg_temp + avg_RH + Year"))
  f_adj <- as.formula(paste0("`", outcome, "` ~ avg_temp + avg_RH + Year + PC1 + PC2 + PC3 + PC4"))
  m_unadj <- lm(f_unadj, data = df)
  m_adj <- lm(f_adj, data = df)
  bind_rows(
    extract_linear_term(m_unadj, "avg_temp", outcome, "Unadjusted (Without PCs)"),
    extract_linear_term(m_unadj, "avg_RH", outcome, "Unadjusted (Without PCs)"),
    extract_linear_term(m_adj, "avg_temp", outcome, "Adjusted (With PC1-PC4)"),
    extract_linear_term(m_adj, "avg_RH", outcome, "Adjusted (With PC1-PC4)")
  )
}) %>% bind_rows()

# Sensitivity models for nonlinear temperature/rh effects (effector delivery system).
m_quad <- lm(`Effector delivery system` ~ avg_temp + I(avg_temp^2) + avg_RH + Year,
             data = df)
m_gam <- gam(`Effector delivery system` ~ s(avg_temp, k = 3) + s(avg_RH, k = 3) + Year,
             data = df, method = "REML")
model_comparison <- data.frame(
  Model = c("Linear", "Quadratic", "GAM"),
  AIC = c(AIC(lm(`Effector delivery system` ~ avg_temp + avg_RH + Year, data = df)),
          AIC(m_quad), AIC(m_gam))
)

df_logistic <- df %>%
  mutate(RtxA_Status = as.factor(ifelse(Exotoxin == 1, "Carriage", "No_carriage")))

m_rtx_unadj <- glm(RtxA_Status ~ avg_temp + avg_RH + Year,
                   data = df_logistic, family = binomial)
m_rtx_adj <- glm(RtxA_Status ~ avg_temp + avg_RH + Year + PC1 + PC2 + PC3 + PC4,
                 data = df_logistic, family = binomial)

logistic_results <- bind_rows(
  extract_logistic_term(m_rtx_unadj, "avg_temp", "Exotoxin", "Unadjusted (Without PCs)"),
  extract_logistic_term(m_rtx_unadj, "avg_RH", "Exotoxin", "Unadjusted (Without PCs)"),
  extract_logistic_term(m_rtx_adj, "avg_temp", "Exotoxin", "Adjusted (With PC1-PC4)"),
  extract_logistic_term(m_rtx_adj, "avg_RH", "Exotoxin", "Adjusted (With PC1-PC4)")
)

climate_results <- bind_rows(linear_results, logistic_results)
write_xlsx(climate_results, output_path("climate_virulence_estimates.xlsx"))
write_xlsx(model_comparison, output_path("climate_virulence_model_comparison.xlsx"))

print(climate_results)
print(model_comparison)
