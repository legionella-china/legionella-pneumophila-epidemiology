# ==============================================================================
# Distance-stratified cgMLST allelic differences
# ==============================================================================

library(here)
library(readxl)
library(dplyr)
library(ggplot2)
library(writexl)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

df <- read_input_table("distance_matrix.xlsx")

df_dist_grouped <- df %>%
  mutate(
    Distance_Group = cut(
      geo_km,
      breaks = c(-1, 500, 1000, 1500, Inf),
      labels = c("0-500 km", "500-1000 km", "1000-1500 km", ">1500 km")
    )
  ) %>%
  filter(!is.na(Distance_Group))

summary_distance <- df_dist_grouped %>%
  group_by(Distance_Group) %>%
  summarise(
    Count = n(),
    Mean = mean(cgmlst_diff, na.rm = TRUE),
    Median = median(cgmlst_diff, na.rm = TRUE),
    SD = sd(cgmlst_diff, na.rm = TRUE),
    IQR = IQR(cgmlst_diff, na.rm = TRUE),
    .groups = "drop"
  )

write_xlsx(summary_distance, output_path("distance_grouped_summary.xlsx"))
print(summary_distance)

p_dist <- ggplot(df_dist_grouped,
                 aes(x = Distance_Group, y = cgmlst_diff, fill = Distance_Group)) +
  geom_boxplot(width = 0.4, linewidth = 0.6, staplewidth = 0.3,
               staplecolor = "black", outlier.shape = NA, alpha = 0.7, color = "black") +
  scale_fill_manual(values = c("0-500 km" = "#E0F3F8", "500-1000 km" = "#ABD9E9",
                               "1000-1500 km" = "#74A9CF", ">1500 km" = "#2B8CBE")) +
  scale_x_discrete(labels = c("0-500", "500-1000", "1000-1500", ">1500")) +
  theme_classic() +
  labs(x = "Geographic distance (km)", y = "cgMLST allelic differences") +
  theme(
    text = element_text(family = "Arial"),
    axis.text.x = element_text(size = 12, color = "black", angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12),
    legend.position = "none"
  )

print(p_dist)
save_figure(p_dist, "Distance_Group_Boxplot.tiff", width = 8, height = 7.5)
