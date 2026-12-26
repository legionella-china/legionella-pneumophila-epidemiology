# ==============================================================================
# Step 7: classify MLST assignments (known / novel / MD- / MA-)
# ==============================================================================
# Methods: incomplete profiles -> MD-; multiple alleles at one or more loci ->
# MA-; complete seven-locus profiles absent from the reference database -> novel STs.
#
# Input : mlst_raw.tsv (from 06_mlst_el_gato.sh) and optionally the el_gato
#         allele-profile-to-ST mapping file (LEGIONELLA_EL_GATO_PROFILE).
# Output: mlst_profiles.tsv, mlst_summary.tsv

.env <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

WORKDIR <- .env("LEGIONELLA_GENOME_WORKDIR", file.path("data", "genomes"))
OUT_DIR <- file.path(WORKDIR, "upstream_results")
LOCI <- c("flaA", "pilE", "asd", "mip", "mompS", "proA", "neuA_neuAH")

mlst <- read.delim(file.path(OUT_DIR, "mlst_raw.tsv"), check.names = FALSE,
                   stringsAsFactors = FALSE, colClasses = "character")
# Accept either neuA_neuAH or neuA as the seventh column
if (!"neuA_neuAH" %in% colnames(mlst) && "neuA" %in% colnames(mlst)) {
  mlst$neuA_neuAH <- mlst$neuA
}
stopifnot(all(LOCI %in% colnames(mlst)))

norm <- function(x) {
  x <- trimws(as.character(x))
  x[grepl("^(NA|N/A|-|\\?|0|)$", x)] <- NA_character_
  x
}
mlst$ST <- norm(mlst$ST)
for (l in LOCI) mlst[[l]] <- norm(mlst[[l]])

is_missing <- function(x) is.na(x)
is_ambiguous <- function(x) {
  !is.na(x) & (grepl("[,;/|[:space:]]", x) |
                 grepl("multiple|hetero|ambiguous|^MA", x, ignore.case = TRUE))
}

missing_flag <- apply(mlst[, LOCI, drop = FALSE], 1, function(r) any(is_missing(r)))
ambig_flag   <- apply(mlst[, LOCI, drop = FALSE], 1, function(r) any(is_ambiguous(r)))

# Load reference allele-profile -> ST mapping if provided
ref_key <- character(0)
ref_st  <- character(0)
profile_file <- .env("LEGIONELLA_EL_GATO_PROFILE", "")
if (nzchar(profile_file) && file.exists(profile_file)) {
  ref <- read.delim(profile_file, header = FALSE, check.names = FALSE,
                    colClasses = "character", comment.char = "")
  header_row <- which(trimws(ref[[1]]) == "ST")[1]
  if (!is.na(header_row)) {
    colnames(ref) <- trimws(unlist(ref[header_row, , drop = TRUE]))
    ref <- ref[(header_row + 1):nrow(ref), , drop = FALSE]
  }
  if (all(LOCI %in% colnames(ref))) {
    ref_key <- do.call(paste, c(lapply(LOCI, function(l) norm(ref[[l]])), sep = ":"))
    ref_st  <- trimws(ref$ST)
  } else {
    warning("Could not find all seven locus columns in ", profile_file)
  }
}

profile_key <- do.call(paste, c(lapply(LOCI, function(l) norm(mlst[[l]])), sep = ":"))
known_idx <- match(profile_key, ref_key)

mlst$ST_class <- "known"
mlst$ST_class[missing_flag | grepl("^MD-", mlst$ST, na.rm = FALSE)] <- "MD-"
mlst$ST_class[ambig_flag | grepl("^MA-", mlst$ST, na.rm = FALSE)] <- "MA-"
# novel ST only when complete, unambiguous and absent from reference database
novel <- !missing_flag & !ambig_flag & length(ref_key) > 0 & is.na(known_idx)
mlst$ST_class[novel] <- "novel"
mlst$ST_assigned <- ifelse(mlst$ST_class %in% c("known", "novel"), mlst$ST, mlst$ST_class)
mlst$ST_assigned[novel] <- "NOVEL"

write.table(mlst, file.path(OUT_DIR, "mlst_profiles.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

confirmed <- mlst[mlst$ST_class %in% c("known", "novel"), ]
summary_tab <- sort(table(confirmed$ST_assigned), decreasing = TRUE)
write.table(data.frame(ST = names(summary_tab), n = as.integer(summary_tab)),
            file.path(OUT_DIR, "mlst_summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("Total isolates :", nrow(mlst), "\n")
print(table(mlst$ST_class))
cat("Distinct confirmed STs:", length(unique(confirmed$ST_assigned)), "\n")
print(head(summary_tab, 10))
cat("Next: bash pipeline/08_cgmlst_chewbbaca.sh\n")
