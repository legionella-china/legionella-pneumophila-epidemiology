# ==============================================================================
# Forest plot for unadjusted climatic associations with rtxA carriage
# ==============================================================================

library(here)
library(readxl)
library(ggplot2)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

est <- read_excel(output_path("climate_virulence_estimates.xlsx")) %>%
  filter(Outcome == "Exotoxin", Measure == "Odds ratio",
         Model == "Unadjusted (Without PCs)",
         Term %in% c("avg_temp", "avg_RH")) %>%
  mutate(
    Label = recode(Term, avg_temp = "Average temperature", avg_RH = "Relative humidity")
  )

p <- ggplot(est, aes(x = Estimate, y = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.05, linewidth = 1.5) +
  geom_point(size = 3, color = "black") +
  scale_x_continuous(limits = c(0.5, 1.25), breaks = c(0.6, 0.8, 1.0, 1.2)) +
  labs(x = expression("Odds ratio for " * italic("rtxA") * " carriage (95% CI)"),
       y = NULL) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11)
  )

print(p)
save_figure(p, "p_logi_climate.tiff", width = 18.8, height = 5)
