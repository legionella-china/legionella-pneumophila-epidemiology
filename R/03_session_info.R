# Generate a reproducible R session record for the repository.
session_info_file <- file.path("results", "sessionInfo.txt")
dir.create("results", recursive = TRUE, showWarnings = FALSE)

sink(session_info_file)
cat("R version and installed package versions\n")
cat("=========================================\n")
print(utils::sessionInfo())
sink()

cat("Saved:", session_info_file, "\n")
