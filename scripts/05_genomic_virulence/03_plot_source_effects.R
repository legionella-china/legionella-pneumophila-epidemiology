# ==============================================================================
# Plot source-associated effect estimates before and after PC adjustment
# ==============================================================================

library(here)
library(readxl)
library(ggplot2)
library(patchwork)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

est <- read_excel(output_path("source_virulence_estimates.xlsx")) %>%
  mutate(Model = factor(Model, levels = c("Unadjusted", "Adjusted")))

make_linear_panel <- function(outcome, y_label, y_limits) {
  d <- est %>% filter(Outcome == outcome)
  ggplot(d, aes(x = Model, y = Estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.1,
                  color = "black", linewidth = 0.6) +
    geom_point(aes(color = Model), size = 4) +
    scale_color_manual(values = c("Unadjusted" = "#0072B2", "Adjusted" = "#D7263D")) +
    scale_y_continuous(limits = y_limits) +
    labs(x = NULL, y = y_label) +
    theme_classic() +
    theme(
      text = element_text(family = "Arial"),
      axis.text = element_text(size = 12, color = "black"),
      axis.title.y = element_text(size = 12),
      legend.position = "none"
    )
}

p_effect <- make_linear_panel(
  "Effector delivery system",
  "Difference in effector delivery system\n(Human vs. Environment)",
  c(-5, 20)
)

p_immune <- make_linear_panel(
  "Immune modulation",
  "Difference in immune modulation\n(Human vs. Environment)",
  c(-6, 10)
)

d_or <- est %>% filter(Outcome == "Exotoxin")
p_rtxA <- ggplot(d_or, aes(x = Model, y = Estimate)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.1,
                color = "black", linewidth = 0.6) +
  geom_point(aes(color = Model), size = 4) +
  scale_color_manual(values = c("Unadjusted" = "#0072B2", "Adjusted" = "#D7263D")) +
  scale_y_log10(limits = c(0.01, 1.5), breaks = c(0.05, 0.1, 0.25, 0.5, 1.0)) +
  labs(x = NULL, y = "Odds ratio for exotoxin carriage\n(Human vs. Environment)") +
  theme_classic() +
  theme(
    text = element_text(family = "Arial"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 12),
    legend.position = "none"
  )

combined_plot <- (p_effect + p_immune + p_rtxA) &
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12,
                                   color = "black"))

print(combined_plot)
save_figure(combined_plot, "Combined_Effects_Row.tiff", width = 19, height = 9)
