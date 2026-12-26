# ==============================================================================
# Match city-level geographic distances onto pairwise cgMLST comparisons
# ==============================================================================

library(here)
library(readxl)
library(writexl)
library(dplyr)
library(geosphere)

source(here::here("R", "00_config.R"))
source(here::here("R", "02_constants.R"))

geo_dist_mat <- distm(CITY_COORDS[, c("lon", "lat")], fun = distHaversine) / 1000
rownames(geo_dist_mat) <- CITY_COORDS$city
colnames(geo_dist_mat) <- CITY_COORDS$city

pair_result <- read_input_table("distance_matrix.xlsx")

pair_city <- pair_result %>%
  filter(city1 %in% CITY_COORDS$city, city2 %in% CITY_COORDS$city) %>%
  filter(!is.na(city1), !is.na(city2)) %>%
  mutate(geo_dist_km = geo_dist_mat[cbind(city1, city2)])

write_xlsx(pair_city, output_path("pair_city.xlsx"))
print(summary(pair_city$geo_dist_km))
