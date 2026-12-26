# ==============================================================================
# Forest plot for the jointly adjusted GLMM infrastructure associations
# ==============================================================================

library(here)
library(readxl)
library(ggplot2)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

or_table <- read_excel(output_path("glmm_infrastructure_results.xlsx"))

plot_data <- or_table %>%
  filter(Model == "Full model: urban + bathing",
         Variable %in% c("urban_rate", "bath_facility_ratio")) %>%
  mutate(
    Label = recode(
      Variable,
      urban_rate = "Urbanization rate",
      bath_facility_ratio = "Household bathing facility\ncoverage rate"
    )
  )

p <- ggplot(plot_data, aes(x = OR, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.05, linewidth = 1) +
  geom_point(size = 4, color = "black") +
  scale_x_continuous(limits = c(0.95, 1.35), breaks = c(1.0, 1.1, 1.2, 1.3)) +
  labs(x = "Odds ratio (95% CI)", y = NULL) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 12)
  )

print(p)
save_figure(p, "p_logi.pdf", width = 17, height = 5)
save_figure(p, "p_logi.tiff", width = 17, height = 5)
