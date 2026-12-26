# ==============================================================================
# Step 5: metadata-supported SNP dereplication
# ==============================================================================
# Methods: isolates differing by fewer than 10 SNPs were clustered as potential
# duplicates only when metadata supported the duplicate call (identical strain
# names or matching isolation years and locations). One representative per group
# was selected by metadata completeness, then assembly quality (lowest
# contamination, highest completeness, fewest contigs, highest N50).
#
# Inputs : pair_snp_counts.tsv, qc_report.tsv, isolate_metadata.tsv,
#          FASTA files in assemblies_qc_passed/
# Outputs: derep_groups.tsv, derep_representatives.tsv, snp_matrix.tsv,
#          derep_report.tsv, FASTA copies in assemblies_final/

.env <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

WORKDIR      <- .env("LEGIONELLA_GENOME_WORKDIR", file.path("data", "genomes"))
QC_PASS_DIR  <- file.path(WORKDIR, "assemblies_qc_passed")
FINAL_DIR    <- file.path(WORKDIR, "assemblies_final")
OUT_DIR      <- file.path(WORKDIR, "upstream_results")
FASTA_EXT    <- .env("LEGIONELLA_FASTA_EXT", "fasta")
SNP_CUTOFF   <- as.numeric(.env("LEGIONELLA_SNP_DUPLICATE_CUTOFF", "10"))
dir.create(FINAL_DIR, recursive = TRUE, showWarnings = FALSE)

pairs     <- read.delim(file.path(OUT_DIR, "pair_snp_counts.tsv"), stringsAsFactors = FALSE)
qc        <- read.delim(file.path(OUT_DIR, "qc_report.tsv"), stringsAsFactors = FALSE)
meta_file <- .env("LEGIONELLA_ISOLATE_METADATA", file.path(WORKDIR, "isolate_metadata.tsv"))
meta      <- read.delim(meta_file, stringsAsFactors = FALSE, check.names = FALSE)

# The metadata table may contain all downloaded isolates (e.g. 289) or only
# QC-passed isolates (expected 272). Align it to the QC report automatically.
# It must not be restricted to the final dereplicated set (expected 215).
qc$assembly <- as.character(qc$assembly)
meta$assembly <- as.character(meta$assembly)
if (anyDuplicated(meta$assembly)) {
  stop("Duplicate assembly values in isolate_metadata.tsv")
}
ids <- sort(unique(c(qc$assembly, pairs$assembly1, pairs$assembly2)))
stopifnot(length(ids) == nrow(qc))
missing_metadata <- setdiff(ids, meta$assembly)
if (length(missing_metadata) > 0L) {
  stop("Missing metadata for ", length(missing_metadata),
       " QC-passed assemblies; isolate_metadata.tsv must cover all genomes ",
       "before dereplication (not only the final representatives). ",
       "First missing assembly: ", missing_metadata[1])
}

# --- Symmetric SNP matrix -----------------------------------------------------
snp_mat <- matrix(NA_real_, nrow = length(ids), ncol = length(ids),
                  dimnames = list(ids, ids))
diag(snp_mat) <- 0
snp_mat[cbind(pairs$assembly1, pairs$assembly2)] <- pairs$snps
snp_mat[cbind(pairs$assembly2, pairs$assembly1)] <- pairs$snps
if (anyNA(snp_mat)) stop("Missing pairwise SNP values; check pair_snp_counts.tsv")
write.table(as.data.frame(snp_mat), file.path(OUT_DIR, "snp_matrix.tsv"),
            sep = "\t", quote = FALSE, col.names = TRUE)

# --- Metadata-supported duplicate definition ---------------------------------
nonempty <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
rownames(meta) <- meta$assembly
meta <- meta[ids, , drop = FALSE]

same_name <- function(a, b) {
  v1 <- meta[a, "strain_name"]; v2 <- meta[b, "strain_name"]
  nonempty(v1) && nonempty(v2) && identical(trimws(as.character(v1)), trimws(as.character(v2)))
}
same_year_place <- function(a, b) {
  fields <- intersect(c("isolation_year", "province", "city"), colnames(meta))
  all(vapply(fields, function(f) {
    v1 <- meta[a, f]; v2 <- meta[b, f]
    nonempty(v1) && nonempty(v2) && identical(trimws(as.character(v1)), trimws(as.character(v2)))
  }, logical(1)))
}
metadata_supported <- function(a, b) same_name(a, b) || same_year_place(a, b)

cand <- pairs[pairs$snps < SNP_CUTOFF, , drop = FALSE]
cand$supported <- mapply(metadata_supported, cand$assembly1, cand$assembly2)
cand <- cand[cand$supported, , drop = FALSE]
cand <- cand[order(cand$snps, cand$assembly1, cand$assembly2), , drop = FALSE]

# --- Greedy single-linkage clustering (union-find) ----------------------------
parent <- setNames(seq_along(ids), ids)
find <- function(x) {
  r <- x
  while (parent[r] != r) r <- parent[r]
  while (parent[x] != r) { nxt <- parent[x]; parent[x] <<- r; x <- nxt }
  r
}
union <- function(a, b) {
  ra <- find(a); rb <- find(b)
  if (ra != rb) parent[rb] <<- ra
}
for (k in seq_len(nrow(cand))) {
  union(cand$assembly1[k], cand$assembly2[k])
}
groups <- split(ids, vapply(ids, find, character(1)))

# --- Representative selection -------------------------------------------------
qc$assembly <- as.character(qc$assembly)
rownames(qc) <- qc$assembly
qc <- qc[ids, , drop = FALSE]

meta_fields <- intersect(c("strain_name", "isolation_year", "province", "city", "isolation_source"),
                         colnames(meta))
metadata_completeness <- rowSums(vapply(meta_fields, function(f) as.integer(nonempty(meta[[f]])),
                                        integer(length(ids))))
names(metadata_completeness) <- ids

rank_rows <- lapply(groups, function(g) {
  g <- sort(g)
  ord <- order(
    -metadata_completeness[g],
    qc[g, "Contamination"],
    -qc[g, "Completeness"],
    qc[g, "contigs"],
    -qc[g, "n50"],
    g
  )
  sub <- snp_mat[g, g, drop = FALSE]
  min_snp <- if (length(g) > 1L) min(sub[upper.tri(sub)], na.rm = TRUE) else NA_real_
  data.frame(
    assembly = g,
    representative = g == g[ord[1]],
    n_snp_min = min_snp,
    stringsAsFactors = FALSE
  )
})
# Stable group numbering by first member
rank_rows <- rank_rows[order(vapply(rank_rows, function(x) x$assembly[1], character(1))), ]
for (i in seq_along(rank_rows)) rank_rows[[i]]$group_id <- sprintf("dup_%03d", i)
group_df <- do.call(rbind, rank_rows)[, c("group_id", "assembly", "representative", "n_snp_min")]
write.table(group_df, file.path(OUT_DIR, "derep_groups.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

reps <- group_df$assembly[group_df$representative]
stopifnot(length(reps) == length(groups))
group_sizes <- table(group_df$group_id)
rep_df <- data.frame(
  assembly = reps,
  group_id = group_df$group_id[group_df$representative],
  n_members = as.integer(group_sizes[group_df$group_id[group_df$representative]]),
  stringsAsFactors = FALSE
)
write.table(rep_df, file.path(OUT_DIR, "derep_representatives.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

for (r in reps) {
  src <- file.path(QC_PASS_DIR, paste0(r, ".", FASTA_EXT))
  if (file.exists(src)) file.copy(src, file.path(FINAL_DIR, paste0(r, ".", FASTA_EXT)), overwrite = TRUE)
}

report <- data.frame(
  step = c("input_assemblies_after_qc", "candidate_pairs_snp_lt_cutoff",
           "metadata_supported_pairs", "duplicate_groups", "removed_duplicates",
           "retained_genomes"),
  value = c(length(ids), sum(pairs$snps < SNP_CUTOFF), nrow(cand),
            length(groups), length(ids) - length(reps), length(reps)),
  stringsAsFactors = FALSE
)
write.table(report, file.path(OUT_DIR, "derep_report.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(report)
cat("Next: bash pipeline/06_mlst_el_gato.sh ; bash pipeline/08_cgmlst_chewbbaca.sh ; bash pipeline/10_vfdb_blast.sh\n")
