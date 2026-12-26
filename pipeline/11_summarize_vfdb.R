# ==============================================================================
# Step 11: VFDB hit filtering and virulence-feature copy-number summarisation
# ==============================================================================
# Methods: hits positive at >=70% nucleotide identity and >=70% reference
# coverage; copy number = count of qualifying BLAST hits per strain; 27 gene
# categories grouped into 10 functional groups; group copy numbers summed.
# The three focal groups are effector delivery system, exotoxin and immune modulation.
#
# Inputs : vfdb_blast.tsv and VFDB_category_groups.tsv (category -> functional group)
# Outputs: vfdb_hits_filtered.tsv, vfdb_copy_numbers.tsv,
#          vfdb_group_totals.tsv, vfdb_summary.tsv

.env <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

WORKDIR <- .env("LEGIONELLA_GENOME_WORKDIR", file.path("data", "genomes"))
OUT_DIR <- file.path(WORKDIR, "upstream_results")
MAP_FILE <- .env("LEGIONELLA_VFDB_CATEGORY_MAP",
                 file.path("pipeline", "templates", "VFDB_category_groups.tsv"))
MIN_ID <- as.numeric(.env("LEGIONELLA_VFDB_MIN_IDENTITY_PCT", "70"))
MIN_REF_COV <- as.numeric(.env("LEGIONELLA_VFDB_MIN_REF_COVERAGE_PCT", "70"))

hits <- read.delim(file.path(OUT_DIR, "vfdb_blast.tsv"), stringsAsFactors = FALSE,
                   check.names = FALSE)
hits$strain <- sub(paste0("\\.", .env("LEGIONELLA_FASTA_EXT", "fasta"), "$"), "", basename(hits$qseqid))
hits$ref_coverage_pct <- 100 * hits$length / hits$slen
hits <- hits[hits$pident >= MIN_ID & hits$ref_coverage_pct >= MIN_REF_COV, , drop = FALSE]
hits <- hits[order(hits$strain, hits$sseqid, -hits$bitscore), , drop = FALSE]

# Map VFDB reference sequences to gene categories and functional groups.
# Supported identifier columns in the mapping file: sseqid, vfg_id, vf_id, or keyword.
# vf_id matches the VFDB class code in the subject title, e.g. VF0156.
map_lines <- readLines(MAP_FILE, warn = FALSE)
map_lines <- map_lines[!startsWith(trimws(map_lines), "#") & nzchar(trimws(map_lines))]
cmap <- read.delim(text = paste(map_lines, collapse = "\n"), stringsAsFactors = FALSE,
                   check.names = FALSE)
stopifnot(all(c("category", "functional_group") %in% colnames(cmap)))
if (anyDuplicated(cmap$category)) stop("Duplicate categories in ", MAP_FILE)

extract_pattern <- function(x, pattern) {
  out <- rep(NA_character_, length(x))
  m <- regexpr(pattern, x, perl = TRUE)
  ok <- which(m > 0)
  if (length(ok) > 0L) out[ok] <- regmatches(x, m)
  out
}

if ("sseqid" %in% colnames(cmap)) {
  idx <- match(hits$sseqid, cmap$sseqid)
} else if ("vfg_id" %in% colnames(cmap)) {
  vfg <- extract_pattern(hits$sseqid, "VFG[0-9]+")
  if (anyNA(vfg)) {
    vfg_title <- extract_pattern(hits$stitle, "VFG[0-9]+")
    vfg[is.na(vfg)] <- vfg_title[is.na(vfg)]
  }
  idx <- match(vfg, cmap$vfg_id)
} else if ("vf_id" %in% colnames(cmap)) {
  vf <- extract_pattern(hits$stitle, "VF[0-9]{4}")
  if (anyNA(vf)) {
    vf_sseq <- extract_pattern(hits$sseqid, "VF[0-9]{4}")
    vf[is.na(vf)] <- vf_sseq[is.na(vf)]
  }
  idx <- match(vf, cmap$vf_id)
} else if ("keyword" %in% colnames(cmap)) {
  idx <- rep(NA_integer_, nrow(hits))
  for (k in seq_len(nrow(cmap))) {
    hit_kw <- grepl(cmap$keyword[k], hits$stitle, ignore.case = TRUE, fixed = TRUE)
    idx[is.na(idx) & hit_kw] <- k
  }
} else {
  stop("Mapping file must contain one of: sseqid, vfg_id, vf_id, keyword")
}
unmapped <- sum(is.na(idx))
if (unmapped > 0L) warning(unmapped, " filtered BLAST hits could not be mapped to a VFDB category")
hits$category <- cmap$category[idx]
hits$functional_group <- cmap$functional_group[idx]
hits <- hits[!is.na(hits$category), , drop = FALSE]

write.table(hits, file.path(OUT_DIR, "vfdb_hits_filtered.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# Copy numbers as defined in Methods: number of qualifying BLAST hits per strain.
# A best-hit-per-reference sensitivity column is also provided (one hit per sseqid).
hits$best_hit_per_ref <- !duplicated(hits[, c("strain", "sseqid")])
cat_counts <- as.data.frame(table(hits$strain, hits$category))
colnames(cat_counts) <- c("strain", "category", "copy_number")
cat_best <- as.data.frame(table(hits$strain[hits$best_hit_per_ref], hits$category[hits$best_hit_per_ref]))
colnames(cat_best) <- c("strain", "category", "copy_number_best_hit")
copy_df <- merge(cat_counts, cat_best, by = c("strain", "category"), all.x = TRUE)
copy_df$copy_number_best_hit[is.na(copy_df$copy_number_best_hit)] <- 0L
copy_df <- merge(copy_df, cmap[, c("category", "functional_group")], by = "category", all.x = TRUE)
write.table(copy_df, file.path(OUT_DIR, "vfdb_copy_numbers.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

group_counts <- as.data.frame(table(hits$strain, hits$functional_group))
colnames(group_counts) <- c("strain", "functional_group", "total_copy_number")
group_counts$exotoxin_carriage <- as.integer(
  group_counts$functional_group == "exotoxin" & group_counts$total_copy_number > 0
)
write.table(group_counts, file.path(OUT_DIR, "vfdb_group_totals.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

summary_tab <- data.frame(
  metric = c("strains_with_hits", "filtered_hits", "gene_categories", "functional_groups"),
  value = c(length(unique(hits$strain)), nrow(hits),
            length(unique(copy_df$category)), length(unique(group_counts$functional_group)))
)
write.table(summary_tab, file.path(OUT_DIR, "vfdb_summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(summary_tab)
cat("Focal groups present:",
    paste(intersect(c("effector delivery system", "exotoxin", "immune modulation"),
                    unique(group_counts$functional_group)), collapse = "; "), "\n")
