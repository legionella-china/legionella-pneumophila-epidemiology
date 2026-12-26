# Input data folder

This folder is intentionally empty in the public repository.

Raw clinical, meteorological, socioeconomic and isolate-level data are not included because of patient privacy and institutional data-sharing policies.

To reproduce the analyses locally, place the input files in `data/raw/` or set `LEGIONELLA_DATA_DIR` to the directory containing them.

## Expected input files

| File | Default worksheet index | Used by |
|---|---:|---|
| `summary_by_Province_City_Month.xlsx` | 7 | High-positivity labels, machine learning, GLMM/GAM infrastructure models |
| `summary_by_Province_Month.xlsx` | 3 | Seasonal amplitude calculation |
| `seasonality result.xlsx` | 3 | Seasonal-amplitude latitude plot |
| `distance_matrix.xlsx` | 4 | cgMLST pairwise genetic and geographic distance analyses |
| `cgmlst_allelic_distance.xlsx` | 5 | cgMLST allelic-distance matrix for PCoA |
| `isolate_metadata.xlsx` | 1 | Isolate metadata for PCoA and virulence models |
| `virulence_climate_merged.xlsx` | 4 | Virulence-associated features matched with climate |

All scripts assume English column names and English province/city labels in the input files. For `summary_by_Province_City_Month.xlsx`, the expected demographic and infrastructure columns are `male_rate`, `elderly_ratio`, `urban_rate`, `tap_water_ratio`, `bath_facility_ratio`, `house_before_2000_ratio` and `heating_area_per_capita`. Province and city labels should follow the standard English names used in `R/02_constants.R` (for example `Beijing`, `Zhejiang`, `Ningbo`). Rename the corresponding columns and values in your local input files before running the scripts.

Worksheet indices are centralised in `INPUT_SHEETS` in `R/00_config.R`, and all input tables are loaded through `read_input_table()`. If you save each target worksheet as a single-sheet workbook under the same filename, remove the corresponding entry from `INPUT_SHEETS` (or set it to `NULL`); `read_input_table()` then calls `read_excel()` without a `sheet` argument and reads the first worksheet. No analysis script hard-codes a worksheet index.

Generated outputs are written to `results/` by default. Both `data/raw/` and `results/` are excluded by `.gitignore`.
