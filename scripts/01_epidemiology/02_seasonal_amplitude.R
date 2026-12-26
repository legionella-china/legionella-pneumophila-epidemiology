# ==============================================================================
# Provincial seasonal amplitude from harmonic regression
# ==============================================================================
# amp_annual = sqrt(beta_sin_ann^2 + beta_cos_ann^2)
# This is the amplitude of the annual harmonic (half its peak-to-trough range).
# amp_semi is the analogous amplitude of the semiannual harmonic.

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(tibble)
library(purrr)
library(tidyr)
library(broom)

source(here::here("R", "00_config.R"))

province_df <- read_input_table("summary_by_Province_Month.xlsx") %>%
  rename(positive_rate = positivity_rate) %>%
  mutate(
    positive_rate = as.numeric(positive_rate),
    year = as.numeric(year),
    month = as.numeric(month)
  ) %>%
  filter(!is.na(positive_rate))

get_seasonal_amplitude <- function(x) {
  x <- x %>% arrange(year, month)

  fail <- function(msg) {
    tibble(
      amp_annual = NA_real_, amp_semi = NA_real_, p_annual = NA_real_,
      n_months = nrow(x), error_msg = msg
    )
  }

  if (nrow(x) < 12) return(fail("Fewer than 12 months"))
  if (sum(x$positive_rate > 0) < 3) return(fail("Fewer than 3 positive months"))

  x <- x %>%
    mutate(
      sin_ann = sin(2 * pi * month / 12),
      cos_ann = cos(2 * pi * month / 12),
      sin_semi = sin(4 * pi * month / 12),
      cos_semi = cos(4 * pi * month / 12)
    )

  model <- tryCatch(
    glm(
      positive_rate ~ factor(year) + sin_ann + cos_ann + sin_semi + cos_semi,
      data = x,
      family = gaussian
    ),
    error = function(e) NULL
  )

  if (is.null(model)) return(fail("Model did not converge"))

  coefs <- coef(model)
  required <- c("sin_ann", "cos_ann", "sin_semi", "cos_semi")
  if (!all(required %in% names(coefs))) return(fail("Missing harmonic coefficients"))

  amp_annual <- sqrt(coefs["sin_ann"]^2 + coefs["cos_ann"]^2)
  amp_semi <- sqrt(coefs["sin_semi"]^2 + coefs["cos_semi"]^2)

  mod_reduced <- tryCatch(update(model, . ~ . - sin_ann - cos_ann), error = function(e) NULL)
  p_annual <- if (!is.null(mod_reduced)) {
    anova(mod_reduced, model, test = "Chisq")[2, "Pr(>Chi)"]
  } else {
    NA_real_
  }

  tibble(
    amp_annual = as.numeric(amp_annual),
    amp_semi = as.numeric(amp_semi),
    p_annual = as.numeric(p_annual),
    n_months = nrow(x),
    error_msg = ""
  )
}

seasonal_amplitudes <- province_df %>%
  group_by(province) %>%
  group_modify(~ get_seasonal_amplitude(.x)) %>%
  ungroup()

write_xlsx(seasonal_amplitudes, output_path("seasonal_amplitudes.xlsx"))
print(seasonal_amplitudes)
