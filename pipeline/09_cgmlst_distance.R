# ==============================================================================
# Step 9: cgST assignment and pairwise cgMLST allelic-distance matrix
# ==============================================================================
# Methods: identical 1,274-locus allelic profiles were assigned the same cgST;
# pairwise cgMLST allelic differences were used for Mantel tests, geographic
# comparisons and PCoA-based population-structure adjustment.
#
# Input : cgmlst_profiles.tsv (from 08_cgmlst_chewbbaca.sh)
# Output: cgmlst_allelic_distance.tsv, cgst_assignments.tsv, cgst_summary.tsv

.env <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

WORKDIR <- .env("LEGIONELLA_GENOME_WORKDIR", file.path("data", "genomes"))
OUT_DIR <- file.path(WORKDIR, "upstream_results")
EXPECTED_LOCI <- as.integer(.env("LEGIONELLA_CGMLST_EXPECTED_LOCI", "1274"))

prof <- read.delim(file.path(OUT_DIR, "cgmlst_profiles.tsv"), check.names = FALSE,
                   stringsAsFactors = FALSE, colClasses = "character")
ids <- trimws(prof[[1]])
loci <- colnames(prof)[-1]
stopifnot(length(loci) == EXPECTED_LOCI)
mat <- as.matrix(prof[, loci, drop = FALSE])
mat <- gsub("^INF-", "", trimws(mat))
mat[mat %in% c("", "0", "NA", "NIPH", "NIPHEM", "ASM", "ALM", "PLOT3", "PLOT5", "LOTSC", "PAMA")] <- NA_character_
dimnames(mat) <- list(ids, loci)

n_missing <- sum(is.na(mat))
if (n_missing > 0L) {
  warning("Found ", n_missing, " missing/non-exact allele calls; pairwise distances count ",
          "differing loci among loci valid in both isolates.")
}

# Exact profile matching -> cgST (local numbering; map to published cgST IDs if available)
profile_key <- apply(mat, 1, paste, collapse = ":")
local_cgst <- paste0("cgST", match(profile_key, unique(profile_key)))
cgst_map_file <- .env("LEGIONELLA_CGST_MAP", "")
if (nzchar(cgst_map_file) && file.exists(cgst_map_file)) {
  mp <- read.delim(cgst_map_file, stringsAsFactors = FALSE, colClasses = "character")
  stopifnot(all(c("profile_key", "cgST") %in% colnames(mp)))
  idx <- match(profile_key, mp$profile_key)
  local_cgst[!is.na(idx)] <- mp$cgST[idx]
}
assign_df <- data.frame(assembly = ids, cgST = local_cgst, stringsAsFactors = FALSE)
write.table(assign_df, file.path(OUT_DIR, "cgst_assignments.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

tab <- sort(table(local_cgst), decreasing = TRUE)
write.table(data.frame(cgST = names(tab), n = as.integer(tab)),
            file.path(OUT_DIR, "cgst_summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# Pairwise allelic distances
n <- length(ids)
dist_mat <- matrix(NA_integer_, nrow = n, ncol = n, dimnames = list(ids, ids))
diag(dist_mat) <- 0L
for (i in seq_len(n - 1L)) {
  for (j in (i + 1L):n) {
    both_valid <- !is.na(mat[i, ]) & !is.na(mat[j, ])
    dist_mat[i, j] <- sum(mat[i, both_valid] != mat[j, both_valid])
    dist_mat[j, i] <- dist_mat[i, j]
  }
}
out_df <- data.frame(assembly = ids, as.data.frame(dist_mat, check.names = FALSE),
                     check.names = FALSE)
write.table(out_df, file.path(OUT_DIR, "cgmlst_allelic_distance.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

if (tolower(.env("LEGIONELLA_EXPORT_DOWNSTREAM_XLSX", "FALSE")) == "true") {
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(out_df, file.path(WORKDIR, "cgmlst_allelic_distance.xlsx"))
  } else {
    warning("Install 'writexl' to export cgmlst_allelic_distance.xlsx for downstream scripts")
  }
}

cat("Isolates:", n, " Core loci:", EXPECTED_LOCI, " Distinct cgST:", length(tab), "\n")
cat("Singleton profiles:", sum(tab == 1), "\n")
print(head(tab, 10))
cat("Next: bash pipeline/10_vfdb_blast.sh\n")
