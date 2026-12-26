#!/usr/bin/env bash
# ==============================================================================
# Step 10: nucleotide BLAST against VFDB core curated dataset (setA)
# ==============================================================================
# Methods: "Nucleotide BLAST was used to compare the assembled L. pneumophila
# genomes with virulence factor sequences in the core curated dataset (setA) of
# the Virulence Factor Database (VFDB). Hits were considered positive if
# nucleotide identity and reference coverage were both >= 70%."
#
# Requires LEGIONELLA_VFDB_SET_A pointing to the VFDB setA nucleotide FASTA.
# Output: $OUT_DIR/vfdb_blast.tsv (BLAST outfmt 6 with slen for reference coverage)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

if [[ -z "$VFDB_SET_A_FASTA" || ! -f "$VFDB_SET_A_FASTA" ]]; then
  echo "ERROR: set LEGIONELLA_VFDB_SET_A to the VFDB setA nucleotide FASTA" >&2
  exit 1
fi

mapfile -t FASTAS < <(find "$FINAL_DIR" -maxdepth 1 -type f -name "*.${FASTA_EXT}" | sort)
if [[ "${#FASTAS[@]}" -eq 0 ]]; then
  echo "ERROR: no assemblies in $FINAL_DIR" >&2
  exit 1
fi

DB_DIR="$WORKDIR/vfdb_blastdb"
mkdir -p "$DB_DIR"
"$MAKEBLASTDB_BIN" -in "$VFDB_SET_A_FASTA" -dbtype nucl -out "$DB_DIR/VFDB_setA"

export BLASTN_BIN DB_DIR OUT_DIR VFDB_EVALUE
export BLAST_FMT='6 qseqid sseqid pident length slen qcovs bitscore evalue stitle'

blast_one() {
  local f="$1"
  local sample prefix
  sample="$(basename "$f" ".${FASTA_EXT}")"
  prefix="$OUT_DIR/vfdb_hits_${sample}.tsv"
  "$BLASTN_BIN" -query "$f" \
    -db "$DB_DIR/VFDB_setA" \
    -task blastn \
    -evalue "$VFDB_EVALUE" \
    -max_target_seqs 5000 \
    -num_threads 1 \
    -outfmt "$BLAST_FMT" \
    -out "$prefix"
}
export -f blast_one

echo "Running blastn against VFDB setA for ${#FASTAS[@]} assemblies (jobs=$PARALLEL_JOBS)"
printf '%s\n' "${FASTAS[@]}" | xargs -d '\n' -P "$PARALLEL_JOBS" -I F bash -c 'blast_one "$1"' _ F

{
  printf 'qseqid\tsseqid\tpident\tlength\tslen\tqcovs\tbitscore\tevalue\tstitle\n'
  cat "$OUT_DIR"/vfdb_hits_*.tsv
} > "$OUT_DIR/vfdb_blast.tsv"

rm -f "$OUT_DIR"/vfdb_hits_*.tsv
echo "Raw BLAST hits written to: $OUT_DIR/vfdb_blast.tsv"
echo "Next: Rscript pipeline/11_summarize_vfdb.R"
