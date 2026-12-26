# ==============================================================================
# Geographic definitions used for regional analyses
# ==============================================================================
# Province and city names in the input files are expected in English, matching
# the labels below (e.g., "Beijing", "Zhejiang", "Ningbo").

NORTH_PROVINCES <- c(
  "Heilongjiang", "Jilin", "Liaoning", "Inner Mongolia",
  "Xinjiang", "Qinghai", "Gansu", "Ningxia", "Shaanxi",
  "Shanxi", "Hebei", "Beijing", "Tianjin", "Shandong", "Henan"
)

# Standard feature sets for the meteorological models.
METEO_LAGS <- c(
  "temperature_c_lag0", "temperature_c_lag1", "temperature_c_lag2", "temperature_c_lag3",
  "relative_humidity_pct_lag0", "relative_humidity_pct_lag1",
  "relative_humidity_pct_lag2", "relative_humidity_pct_lag3"
)

TEMPERATURE_LAGS <- c(
  "temperature_c_lag0", "temperature_c_lag1", "temperature_c_lag2", "temperature_c_lag3"
)

CORE_CLASSIFICATION_FEATURES <- c(METEO_LAGS, "log_total_tests")

# Sampling-city coordinates used for Haversine geographic distances (km).
CITY_COORDS <- data.frame(
  city = c(
    "Shenzhen", "Beijing", "Chengdu", "Shanghai",
    "Wuxi", "Jinan", "Yinchuan", "Nanchang",
    "Qinhuangdao", "Chongqing", "Hangzhou", "Hohhot",
    "Hefei", "Shenyang", "Wenzhou", "Shijiazhuang", "Ningbo"
  ),
  lat = c(
    22.5431, 39.9042, 30.5728, 31.2304,
    31.4912, 36.6512, 38.4872, 28.6820,
    39.9354, 29.5630, 30.2741, 40.8426,
    31.8206, 41.8057, 27.9943, 38.0428, 29.8683
  ),
  lon = c(
    114.0579, 116.4074, 104.0668, 121.4737,
    120.3119, 117.1201, 106.2309, 115.8579,
    119.5996, 106.5516, 120.1551, 111.7492,
    117.2272, 123.4315, 120.6994, 114.5149, 121.5440
  ),
  stringsAsFactors = FALSE
)
