# ==============================================================================
# PCoA of cgMLST allelic distances to derive population-structure coordinates
# ==============================================================================

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(ggplot2)
library(ape)

source(here::here("R", "00_config.R"))
source(here::here("R", "01_utils.R"))

setup_plot_fonts()

raw_data <- read_input_table("cgmlst_allelic_distance.xlsx")
strain_names <- as.character(raw_data[[1]])
dist_mat <- as.matrix(raw_data[, -1])
rownames(dist_mat) <- strain_names
colnames(dist_mat) <- strain_names

# Symmetrise and zero the diagonal to correct minor Excel floating-point error.
dist_mat <- (dist_mat + t(dist_mat)) / 2
diag(dist_mat) <- 0
stopifnot(all(diag(dist_mat) == 0))

meta <- read_input_table("isolate_metadata.xlsx")
meta$ID <- as.character(meta$ID)

common_ids <- intersect(rownames(dist_mat), meta$ID)
cat("Number of common IDs:", length(common_ids), "\n")
stopifnot(length(common_ids) > 0)

dist_mat <- dist_mat[common_ids, common_ids]
meta <- meta[match(common_ids, meta$ID), ]
stopifnot(all(meta$ID == rownames(dist_mat)))

meta$Origin <- factor(meta$Origin, levels = c("Environment", "Human"))
print(table(meta$Origin))

# Cailliez correction via cmdscale(add = TRUE) handles negative eigenvalues.
pcoa_res <- cmdscale(as.dist(dist_mat), k = 10, eig = TRUE, add = TRUE)
pcoa_scores <- as.data.frame(pcoa_res$points)
colnames(pcoa_scores) <- paste0("PC", seq_len(ncol(pcoa_scores)))
pcoa_scores$ID <- rownames(pcoa_res$points)

analysis_data <- meta %>%
  left_join(pcoa_scores, by = "ID")

write_xlsx(analysis_data, output_path("analysis_data.xlsx"))

positive_eig <- pcoa_res$eig[pcoa_res$eig > 0]
variance_pct <- (pcoa_res$eig / sum(positive_eig)) * 100
df_scree <- data.frame(
  PC = paste0("PC", 1:10),
  Variance = variance_pct[1:10],
  stringsAsFactors = FALSE
)
print(round(df_scree$Variance, 2))

p_PCoA <- ggplot(df_scree, aes(x = factor(PC, levels = PC), y = Variance)) +
  geom_bar(stat = "identity", fill = "#2C5F73", color = NA, width = 0.6) +
  geom_line(aes(group = 1), color = "#D55E00", linewidth = 1) +
  geom_point(color = "#D55E00", size = 3) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 40)) +
  theme_classic() +
  labs(x = "Principal coordinates", y = "Variance explained (%)") +
  theme(
    text = element_text(family = "Arial"),
    axis.title = element_text(size = 12),
    axis.text = element_text(family = "Arial", size = 10),
    axis.line = element_line(color = "black", linewidth = 0.6)
  )

print(p_PCoA)
save_figure(p_PCoA, "p_PCoA.tiff", width = 18.4, height = 8.7)
