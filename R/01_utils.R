# ==============================================================================
# Shared helper functions
# ==============================================================================

# Configure Arial on Windows and fall back safely on other systems.
setup_plot_fonts <- function() {
  if (.Platform$OS.type == "windows" && exists("windowsFonts", mode = "function")) {
    grDevices::windowsFonts(
      Arial = grDevices::windowsFont("Arial"),
      RMN = grDevices::windowsFont("Times New Roman")
    )
  }
  invisible(NULL)
}

# Save a ggplot object as a 300-dpi TIFF by default.
save_figure <- function(plot, filename, width = 18, height = 9, units = "cm", dpi = 300) {
  args <- list(
    filename = figure_path(filename),
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi
  )
  if (grepl("\\.tiff?$", filename, ignore.case = TRUE)) {
    args$compression <- "none"
  }
  do.call(ggplot2::ggsave, args)
}

# Standardise the high-positivity label name across scripts.
normalise_high_positivity <- function(df) {
  if (!"high_positivity" %in% names(df) && "high_incidence" %in% names(df)) {
    df <- dplyr::rename(df, high_positivity = high_incidence)
  }
  df
}

# Create a short suffix for region/threshold-specific output files.
run_tag <- function() {
  paste0(REGION, "_", THRESHOLD)
}
