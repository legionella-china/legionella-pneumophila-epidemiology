# ==============================================================================
# Plot GAM exposure-response curves for urbanization rate and household
# bathing facility coverage
# ==============================================================================

library(here)
library(readxl)
library(dplyr)
library(mgcv)
library(glmmTMB)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

rh_lag <- Sys.getenv("LEGIONELLA_GAM_RH_LAG", "lag1")
rh_var <- paste0("relative_humidity_pct_", rh_lag)

df <- read_input_table("summary_by_Province_City_Month.xlsx") %>%
  mutate(City = as.factor(City)) %>%
  filter(!is.na(positive_rate))

base_terms <- paste0("s(temperature_c_lag0, k = 3) + s(", rh_var, ", k = 3) + s(City, bs = 're')")

gam_urban <- gam(
  as.formula(paste0("positive_rate ~ s(urban_rate) + ", base_terms)),
  data = df, family = betar(link = "logit"), method = "REML"
)

gam_bath <- gam(
  as.formula(paste0("positive_rate ~ s(bath_facility_ratio) + ", base_terms)),
  data = df, family = betar(link = "logit"), method = "REML"
)

grDevices::tiff(figure_path("Combined_GAM_Plot.tiff"),
                width = 19, height = 8, units = "cm", res = 300, compression = "none")
par(family = "Arial", mar = c(2, 5.1, 1, 1), cex.lab = 0.8, cex.axis = 0.8)
layout(matrix(c(1, 2), nrow = 1, byrow = TRUE), widths = c(1, 1))

ylab_text <- expression(atop(Partial~effect~on~log~odds~of~italic("L. pneumophila"),
                             positivity~rate))

plot(gam_urban, select = 1, shade = TRUE, rug = FALSE, lwd = 2,
     col = "#A05251", shade.col = adjustcolor("#A05251", 0.25),
     xlab = "Urbanization rate (%)", ylab = ylab_text, main = "", mgp = c(2, 1, 0))

plot(gam_bath, select = 1, shade = TRUE, rug = FALSE, lwd = 2,
     col = "#4A7A8C", shade.col = adjustcolor("#4A7A8C", 0.25),
     xlab = "Household bathing facility coverage rate (%)",
     ylab = ylab_text, main = "", mgp = c(2, 1, 0))

grDevices::dev.off()
