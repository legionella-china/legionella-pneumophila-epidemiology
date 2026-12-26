# ==============================================================================
# Step 3: assembly quality filtering (MIMAG-adapted criteria from Methods)
# ==============================================================================
# Inputs : $OUT_DIR/checkm_qa.tsv and FASTA files in $ASSEMBLY_DIR
# Outputs: qc_report.tsv, qc_passed.tsv, copies of passing FASTAs to assemblies_qc_passed/
#
# Criteria (adapted from MIMAG):
#   completeness >= 90%, contamination <= 5%, strain heterogeneity <= 50%,
#   contigs <= 500, genome size 3.0-4.2 Mb, GC 37.5-39.5%,
#   CheckM marker lineage assignment to Gammaproteobacteria.

.env <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

WORKDIR   <- .env("LEGIONELLA_GENOME_WORKDIR", file.path("data", "genomes"))
ASSEMBLY_DIR <- .env("LEGIONELLA_ASSEMBLY_DIR", file.path(WORKDIR, "assemblies_raw"))
QC_PASS_DIR  <- file.path(WORKDIR, "assemblies_qc_passed")
OUT_DIR      <- file.path(WORKDIR, "upstream_results")
FASTA_EXT    <- .env("LEGIONELLA_FASTA_EXT", "fasta")
dir.create(QC_PASS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

min_completeness <- as.numeric(.env("LEGIONELLA_MIN_COMPLETENESS", "90"))
max_contam       <- as.numeric(.env("LEGIONELLA_MAX_CONTAMINATION", "5"))
max_heterogeneity<- as.numeric(.env("LEGIONELLA_MAX_STRAIN_HETEROGENEITY", "50"))
max_contigs      <- as.integer(.env("LEGIONELLA_MAX_CONTIGS", "500"))
min_size_mb      <- as.numeric(.env("LEGIONELLA_MIN_GENOME_MB", "3.0"))
max_size_mb      <- as.numeric(.env("LEGIONELLA_MAX_GENOME_MB", "4.2"))
min_gc           <- as.numeric(.env("LEGIONELLA_MIN_GC_PCT", "37.5"))
max_gc           <- as.numeric(.env("LEGIONELLA_MAX_GC_PCT", "39.5"))
required_lineage <- .env("LEGIONELLA_CHECKM_MARKER_LINEAGE", "Gammaproteobacteria")

fasta_stats <- function(path) {
  lines <- readLines(path, warn = FALSE)
  is_header <- startsWith(lines, ">")
  n_contigs <- sum(is_header)
  if (n_contigs == 0L) stop("No FASTA records in ", path)
  seq_lines <- lines[!is_header]
  seq_lines <- gsub("\\s+", "", seq_lines)
  n_bp <- nchar(seq_lines)
  gc_bp <- sum(nchar(gsub("[^GCgc]", "", seq_lines)))
  n50 <- NA_integer_
  if (n_contigs > 0L) {
    lens <- as.integer(rapply(split(seq_lines, cumsum(is_header)[!is_header]), function(x) sum(nchar(x))))
    lens <- sort(lens, decreasing = TRUE)
    cum <- cumsum(lens)
    n50 <- lens[which(cum >= sum(lens) / 2)[1]]
  }
  data.frame(
    assembly = sub(paste0("\\.", FASTA_EXT, "$"), "", basename(path)),
    fasta_file = path,
    contigs = n_contigs,
    genome_mb = sum(n_bp) / 1e6,
    gc_pct = 100 * gc_bp / max(sum(n_bp), 1),
    n50 = n50,
    stringsAsFactors = FALSE
  )
}

# --- Read CheckM QA table -----------------------------------------------------
qa_lines <- readLines(file.path(OUT_DIR, "checkm_qa.tsv"), warn = FALSE)
header_idx <- grep("Bin Id" , qa_lines, fixed = TRUE)[1]
if (is.na(header_idx)) stop("Could not locate 'Bin Id' header in checkm_qa.tsv")
qa <- read.delim(
  text = paste(qa_lines[header_idx:length(qa_lines)], collapse = "\n"),
  check.names = FALSE, stringsAsFactors = FALSE
)
needed <- c("Bin Id", "Completeness", "Contamination", "Strain heterogeneity")
missing_cols <- setdiff(needed, colnames(qa))
if (length(missing_cols) > 0L) stop("Missing CheckM columns: ", paste(missing_cols, collapse = ", "))
qa <- qa[, c("Bin Id", grep("lineage", colnames(qa), value = TRUE),
             "Completeness", "Contamination", "Strain heterogeneity")]
colnames(qa)[1] <- "assembly"
for (cc in c("Completeness", "Contamination", "Strain heterogeneity")) {
  qa[[cc]] <- suppressWarnings(as.numeric(qa[[cc]]))
}
lineage_col <- grep("lineage", colnames(qa), value = TRUE)[1]

# --- Read assembly statistics -------------------------------------------------
fasta_files <- list.files(ASSEMBLY_DIR, pattern = paste0("\\.", FASTA_EXT, "$"), full.names = TRUE)
if (length(fasta_files) == 0L) stop("No FASTA files in ", ASSEMBLY_DIR)
stats <- do.call(rbind, lapply(fasta_files, fasta_stats))

qc <- merge(stats, qa, by = "assembly", all.x = TRUE)
qc$pass_completeness <- !is.na(qc$Completeness) & qc$Completeness >= min_completeness
qc$pass_contamination <- !is.na(qc$Contamination) & qc$Contamination <= max_contam
qc$pass_heterogeneity <- !is.na(qc[["Strain heterogeneity"]]) & qc[["Strain heterogeneity"]] <= max_heterogeneity
qc$pass_contigs <- qc$contigs <= max_contigs
qc$pass_size <- qc$genome_mb >= min_size_mb & qc$genome_mb <= max_size_mb
qc$pass_gc <- qc$gc_pct >= min_gc & qc$gc_pct <= max_gc
qc$pass_lineage <- !is.na(qc[[lineage_col]]) & grepl(required_lineage, qc[[lineage_col]], fixed = TRUE)

flag_cols <- grep("^pass_", colnames(qc), value = TRUE)
qc$pass_qc <- rowSums(!qc[, flag_cols], na.rm = TRUE) == 0L
qc$fail_reasons <- apply(!qc[, flag_cols], 1, function(x) {
  r <- gsub("^pass_", "", flag_cols[x])
  if (length(r) == 0L) "" else paste(r, collapse = ";")
})

write.table(qc, file.path(OUT_DIR, "qc_report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
passed <- qc[qc$pass_qc, ]
write.table(passed[, c("assembly", "fasta_file", "Completeness", "Contamination",
                       "Strain heterogeneity", "contigs", "genome_mb", "gc_pct", "n50")],
            file.path(OUT_DIR, "qc_passed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

for (f in passed$fasta_file) {
  file.copy(f, file.path(QC_PASS_DIR, basename(f)), overwrite = TRUE)
}

cat("Total assemblies :", nrow(qc), "\n")
cat("Failed QC        :", sum(!qc$pass_qc), "\n")
cat("Passed QC        :", nrow(passed), "\n")
print(table(qc$fail_reasons[qc$fail_reasons != ""]))
cat("Next: bash pipeline/04_nucmer_snp_pairs.sh\n")
