# ==============================================================================
# Plot annual amplitude against latitude and test the linear association
# ==============================================================================

library(here)
library(readxl)
library(ggplot2)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

data <- read_input_table("seasonality result.xlsx")

p <- ggplot(data, aes(x = amp_annual, y = lat)) +
  geom_point(
    aes(size = positive_rate),
    color = "red",
    alpha = 0.5,
    shape = 16,
    show.legend = FALSE
  ) +
  scale_size_continuous(range = c(3, 12), name = "Positive rate") +
  geom_smooth(method = "lm", color = "blue", se = FALSE, linewidth = 1) +
  labs(x = "Annual amplitude", y = "Latitude") +
  scale_y_continuous(limits = c(10, 50), breaks = seq(10, 50, 10)) +
  scale_x_continuous(limits = c(0, 1.5), breaks = seq(0, 1.5, 0.3)) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black", linewidth = 1),
    axis.title = element_text(family = "Arial", size = 21),
    axis.text = element_text(family = "Arial", size = 21, color = "black"),
    legend.text = element_text(family = "Arial", size = 8),
    legend.title = element_text(family = "Arial", size = 8),
    axis.ticks.length = unit(0.2, "cm")
  )

print(p)
save_figure(p, "Legionella_point.tiff", width = 18, height = 10)

model <- lm(amp_annual ~ lat, data = data)
print(summary(model))
