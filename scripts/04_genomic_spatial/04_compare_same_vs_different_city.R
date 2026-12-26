# ==============================================================================
# Compare cgMLST allelic differences between same-city and different-city pairs
# ==============================================================================

library(here)
library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

df <- read_input_table("distance_matrix.xlsx") %>%
  mutate(City_Group = ifelse(city1 == city2, "Same City", "Different City"))

set.seed(123)
n_perm <- MANTEL_PERMUTATIONS
obs_diff <- mean(df$cgmlst_diff[df$City_Group == "Different City"]) -
  mean(df$cgmlst_diff[df$City_Group == "Same City"])

perm_diffs <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  perm_labels <- sample(df$City_Group)
  perm_diffs[i] <- mean(df$cgmlst_diff[perm_labels == "Different City"]) -
    mean(df$cgmlst_diff[perm_labels == "Same City"])
}
p_perm <- (sum(perm_diffs >= obs_diff) + 1) / (n_perm + 1)
cat("Permutation test empirical P value =", p_perm, "\n")

p <- ggplot(df, aes(x = City_Group, y = cgmlst_diff, fill = City_Group)) +
  geom_boxplot(width = 0.4, linewidth = 0.6, staplewidth = 0.3,
               staplecolor = "black", outlier.shape = NA, alpha = 0.6, color = "black") +
  scale_fill_manual(values = c("Same City" = "#80B1D3", "Different City" = "#FB8072")) +
  stat_compare_means(
    comparisons = list(c("Same City", "Different City")),
    method = "wilcox.test", label = NULL, size = 0,
    bracket.size = 0.8, tip.length = 0.02,
    label.y = max(df$cgmlst_diff, na.rm = TRUE) + 30
  ) +
  theme_classic() +
  labs(x = NULL, y = "cgMLST allelic differences") +
  theme(
    text = element_text(family = "Arial"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 12),
    legend.position = "none"
  )

print(p)
save_figure(p, "df_grouped.tiff", width = 8, height = 5.5)

wilcox_res <- wilcox.test(
  df$cgmlst_diff[df$City_Group == "Same City"],
  df$cgmlst_diff[df$City_Group == "Different City"],
  exact = FALSE
)
print(wilcox_res)
