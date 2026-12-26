# ==============================================================================
# Global Mantel test between cgMLST allelic differences and geographic distance
# ==============================================================================

library(here)
library(readxl)
library(ggplot2)
library(vegan)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

pair_result <- read_input_table("distance_matrix.xlsx")

dup_count <- sum(duplicated(paste(pair_result$sample1, pair_result$sample2)))
if (dup_count > 0) {
  warning("Duplicate sample pairs detected; check the input table before interpreting the Mantel test.")
}

sample_names <- unique(c(pair_result$sample1, pair_result$sample2))
n <- length(sample_names)

geo_dist_mat <- matrix(0, nrow = n, ncol = n, dimnames = list(sample_names, sample_names))
cgmlst_dist_mat <- matrix(0, nrow = n, ncol = n, dimnames = list(sample_names, sample_names))

for (i in seq_len(nrow(pair_result))) {
  s1 <- pair_result$sample1[i]
  s2 <- pair_result$sample2[i]
  geo_dist_mat[s1, s2] <- geo_dist_mat[s2, s1] <- pair_result$geo_km[i]
  cgmlst_dist_mat[s1, s2] <- cgmlst_dist_mat[s2, s1] <- pair_result$cgmlst_diff[i]
}

diag(geo_dist_mat) <- 0
diag(cgmlst_dist_mat) <- 0

set.seed(123)
mantel_res <- mantel(
  geo_dist_mat, cgmlst_dist_mat,
  method = "spearman", permutations = MANTEL_PERMUTATIONS
)
print(mantel_res)

p_mantel <- ggplot(pair_result, aes(x = geo_km, y = cgmlst_diff)) +
  geom_point(alpha = 0.1, size = 1, color = "#4A7A8C") +
  geom_smooth(method = "lm", color = "#E63946", fill = "grey75", linewidth = 1) +
  labs(x = "Geographic distance (km)", y = "cgMLST allelic differences") +
  theme_classic() +
  theme(
    text = element_text(family = "Arial"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12)
  )

print(p_mantel)
save_figure(p_mantel, "p_mantel.tiff", width = 8, height = 5.6)
