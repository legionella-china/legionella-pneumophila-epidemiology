#!/usr/bin/env bash
# ==============================================================================
# Step 4: pairwise whole-genome SNP distances with NUCmer (MUMmer v4.x)
# ==============================================================================
# Methods: "pairwise whole-genome alignment using NUCmer in the MUMmer package
# (v4.x; default parameters). Non-unique matches were removed using delta-filter,
# and pairwise SNP differences were extracted using show-snps."
#
# Output: $OUT_DIR/pair_snp_counts.tsv (assembly1, assembly2, snps)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

mapfile -t FASTAS < <(find "$QC_PASS_DIR" -maxdepth 1 -type f -name "*.${FASTA_EXT}" | sort)
N="${#FASTAS[@]}"
if [[ "$N" -lt 2 ]]; then
  echo "ERROR: need at least 2 QC-passed assemblies in $QC_PASS_DIR" >&2
  exit 1
fi

TMP_DIR="$WORKDIR/nucmer_tmp"
RES_DIR="$TMP_DIR/results"
mkdir -p "$RES_DIR"
rm -f "$RES_DIR"/*.tsv

export NUCMER_BIN DELTA_FILTER_BIN SHOW_SNPS_BIN FASTA_EXT RES_DIR TMP_DIR

run_pair() {
  local f1="$1" f2="$2"
  local a1 a2 prefix snps
  a1="$(basename "$f1" ".${FASTA_EXT}")"
  a2="$(basename "$f2" ".${FASTA_EXT}")"
  prefix="$TMP_DIR/${a1}__${a2}"
  "$NUCMER_BIN" -p "$prefix" "$f1" "$f2" >/dev/null 2>&1
  "$DELTA_FILTER_BIN" -1 "$prefix.delta" > "$prefix.filtered.delta"
  "$SHOW_SNPS_BIN" -ClrTH "$prefix.filtered.delta" > "$prefix.snps"
  snps="$(awk 'NF > 0 {c++} END {print c + 0}' "$prefix.snps")"
  printf '%s\t%s\t%s\n' "$a1" "$a2" "$snps" > "$RES_DIR/${a1}__${a2}.tsv"
  rm -f "$prefix.delta" "$prefix.filtered.delta" "$prefix.snps"
}
export -f run_pair

PAIR_LIST="$TMP_DIR/pairs.tsv"
: > "$PAIR_LIST"
for ((i = 0; i < N; i++)); do
  for ((j = i + 1; j < N; j++)); do
    printf '%s\t%s\n' "${FASTAS[$i]}" "${FASTAS[$j]}" >> "$PAIR_LIST"
  done
done

echo "Computing SNP distances for $((N * (N - 1) / 2)) pairs (jobs=$PARALLEL_JOBS)"
xargs -d '\n' -P "$PARALLEL_JOBS" -I LINE bash -c '
  IFS=$'"'"'\t'"'"' read -r f1 f2 <<< "$1"
  run_pair "$f1" "$f2"
' _ LINE < "$PAIR_LIST"

{
  printf 'assembly1\tassembly2\tsnps\n'
  cat "$RES_DIR"/*.tsv
} > "$OUT_DIR/pair_snp_counts.tsv"

echo "Pairwise SNP counts written to: $OUT_DIR/pair_snp_counts.tsv"
echo "Next: Rscript pipeline/05_dereplicate_genomes.R"
