# ==============================================================================
# Central configuration for the Legionella pneumophila analysis repository
# ==============================================================================
# Set environment variables before running scripts, for example:
#
#   Sys.setenv(LEGIONELLA_DATA_DIR = "D:/private_project_data")
#   Sys.setenv(LEGIONELLA_OUTPUT_DIR = "D:/private_project_results")
#
# If unset, the default locations are ./data/raw and ./results.
# Do NOT commit raw clinical data, isolate-level metadata, or generated outputs.

.env <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

DATA_DIR <- .env("LEGIONELLA_DATA_DIR", file.path("data", "raw"))
OUTPUT_DIR <- .env("LEGIONELLA_OUTPUT_DIR", "results")
FIGURE_DIR <- .env("LEGIONELLA_FIGURE_DIR", file.path(OUTPUT_DIR, "figures"))

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

input_path <- function(filename) {
  file.path(DATA_DIR, filename)
}

# Worksheet indices of the target tables inside the multi-sheet input workbooks.
# To use single-sheet input files instead, comment out or remove the entry for that
# file (or set it to NULL): read_input_table() then omits the sheet argument and
# reads the first (only) worksheet.
INPUT_SHEETS <- list(
  "summary_by_Province_City_Month.xlsx" = 7L,
  "summary_by_Province_Month.xlsx"      = 3L,
  "seasonality result.xlsx"             = 3L,
  "distance_matrix.xlsx"                = 4L,
  "cgmlst_allelic_distance.xlsx"        = 5L,
  "isolate_metadata.xlsx"               = 1L,
  "virulence_climate_merged.xlsx"       = 4L
)

read_input_table <- function(filename, ...) {
  path <- input_path(filename)
  sheet <- INPUT_SHEETS[[filename]]
  if (is.null(sheet)) {
    readxl::read_excel(path, ...)
  } else {
    readxl::read_excel(path, sheet = sheet, ...)
  }
}

output_path <- function(filename) {
  dir.create(dirname(file.path(OUTPUT_DIR, filename)), recursive = TRUE, showWarnings = FALSE)
  file.path(OUTPUT_DIR, filename)
}

figure_path <- function(filename) {
  dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
  file.path(FIGURE_DIR, filename)
}

# Common parameters ------------------------------------------------------------
N_REPEATS <- as.integer(.env("LEGIONELLA_N_REPEATS", "20"))
SHAP_NSIM <- as.integer(.env("LEGIONELLA_SHAP_NSIM", "100"))
MANTEL_PERMUTATIONS <- as.integer(.env("LEGIONELLA_MANTEL_PERMUTATIONS", "9999"))

# Region and high-positivity threshold used by the machine-learning scripts
# REGION: "national", "north", or "south"
REGION <- .env("LEGIONELLA_REGION", "national")
# THRESHOLD: "p75", "p60", or "p90"
THRESHOLD <- .env("LEGIONELLA_THRESHOLD", "p75")

stopifnot(REGION %in% c("national", "north", "south"))
stopifnot(THRESHOLD %in% c("p75", "p60", "p90"))
