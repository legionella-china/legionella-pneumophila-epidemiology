# ==============================================================================
# Source-associated virulence-associated features before and after adjustment
# for genomic population structure (PC1-PC4)
# ==============================================================================

library(here)
library(readxl)
library(writexl)
library(dplyr)

source(here::here("R", "00_config.R"))

analysis_data <- read_excel(output_path("analysis_data.xlsx"))
analysis_data$Origin <- factor(analysis_data$Origin, levels = c("Environment", "Human"))

extract_linear <- function(model, outcome, label) {
  s <- summary(model)$coefficients
  row <- s["OriginHuman", ]
  df_res <- df.residual(model)
  tcrit <- qt(0.975, df_res)
  data.frame(
    Outcome = outcome,
    Model = label,
    Measure = "Mean difference",
    Term = "OriginHuman",
    Estimate = row["Estimate"],
    SE = row["Std. Error"],
    CI_lower = row["Estimate"] - tcrit * row["Std. Error"],
    CI_upper = row["Estimate"] + tcrit * row["Std. Error"],
    P_value = row["Pr(>|t|)"],
    row.names = NULL
  )
}

extract_logistic <- function(model, outcome, label) {
  s <- summary(model)$coefficients
  row <- s["OriginHuman", ]
  data.frame(
    Outcome = outcome,
    Model = label,
    Measure = "Odds ratio",
    Term = "OriginHuman",
    Estimate = exp(row["Estimate"]),
    SE = row["Std. Error"],
    CI_lower = exp(row["Estimate"] - 1.96 * row["Std. Error"]),
    CI_upper = exp(row["Estimate"] + 1.96 * row["Std. Error"]),
    P_value = row["Pr(>|z|)"],
    row.names = NULL
  )
}

linear_outcomes <- c("Effector delivery system", "Immune modulation")

linear_results <- lapply(linear_outcomes, function(outcome) {
  f_unadj <- as.formula(paste0("`", outcome, "` ~ Origin"))
  f_adj <- as.formula(paste0("`", outcome, "` ~ Origin + PC1 + PC2 + PC3 + PC4"))
  bind_rows(
    extract_linear(lm(f_unadj, data = analysis_data), outcome, "Unadjusted"),
    extract_linear(lm(f_adj, data = analysis_data), outcome, "Adjusted")
  )
}) %>% bind_rows()

logistic_results <- bind_rows(
  extract_logistic(
    glm(Exotoxin ~ Origin, data = analysis_data, family = binomial(link = "logit")),
    "Exotoxin", "Unadjusted"
  ),
  extract_logistic(
    glm(Exotoxin ~ Origin + PC1 + PC2 + PC3 + PC4,
        data = analysis_data, family = binomial(link = "logit")),
    "Exotoxin", "Adjusted"
  )
)

source_results <- bind_rows(linear_results, logistic_results)
write_xlsx(source_results, output_path("source_virulence_estimates.xlsx"))
print(source_results)
