# ==============================================================================
# Compute pairwise Haversine distances (km) among sampling cities
# ==============================================================================

library(here)
library(writexl)
library(geosphere)

source(here::here("R", "00_config.R"))
source(here::here("R", "02_constants.R"))

geo_dist_mat <- distm(CITY_COORDS[, c("lon", "lat")], fun = distHaversine) / 1000
rownames(geo_dist_mat) <- CITY_COORDS$city
colnames(geo_dist_mat) <- CITY_COORDS$city

geo_df <- tibble::rownames_to_column(as.data.frame(geo_dist_mat), var = "city")
write_xlsx(geo_df, output_path("geo_dist_mat.xlsx"))
print(geo_dist_mat[1:5, 1:5])
