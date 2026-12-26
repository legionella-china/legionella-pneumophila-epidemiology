#!/usr/bin/env bash
# ==============================================================================
# Step 8: cgMLST allele calling with chewBBACA v3
# ==============================================================================
# Methods: chewBBACA v3; BLAST Score Ratio algorithm; gene prediction with
# Pyrodigal; coding-sequence dereplication; 1,274 core-gene loci; identical
# allelic profiles assigned the same cgST (no missing calls).
#
# Requires LEGIONELLA_CGMLST_SCHEMA pointing to the 1,274-locus schema directory.
# Output: $OUT_DIR/cgmlst_profiles.tsv (cgMLST100 allelic profiles)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

if [[ -z "$CGMLST_SCHEMA" || ! -d "$CGMLST_SCHEMA" ]]; then
  echo "ERROR: set LEGIONELLA_CGMLST_SCHEMA to the chewBBACA schema directory" >&2
  exit 1
fi

CHEWIE_DIR="$WORKDIR/chewbbaca"
mkdir -p "$CHEWIE_DIR"

opt_args=(--cpu "$THREADS")
if [[ -n "$CGMLST_PTF" ]]; then opt_args+=(--ptf "$CGMLST_PTF"); fi
if [[ -n "$CGMLST_BSR" ]]; then opt_args+=(--bsr "$CGMLST_BSR"); fi

echo "Running chewBBACA AlleleCall on $FINAL_DIR"
"$CHEWBBACA_BIN" AlleleCall \
  -i "$FINAL_DIR" \
  -g "$CGMLST_SCHEMA" \
  -o "$CHEWIE_DIR" \
  "${opt_args[@]}"

ALLELES_TSV="$(find "$CHEWIE_DIR" -type f -name 'results_alleles.tsv' | sort | tail -n 1)"
if [[ -z "$ALLELES_TSV" ]]; then
  echo "ERROR: results_alleles.tsv not found under $CHEWIE_DIR" >&2
  exit 1
fi
echo "Allele profiles: $ALLELES_TSV"

CORE_DIR="$OUT_DIR/cgmlst_core"
"$CHEWBBACA_BIN" ExtractCgMLST -i "$ALLELES_TSV" -o "$CORE_DIR" --cpu "$THREADS"

CG100="$(find "$CORE_DIR" -type f -name 'cgMLST100.tsv' | head -n 1)"
if [[ -z "$CG100" ]]; then
  echo "ERROR: cgMLST100.tsv not found under $CORE_DIR" >&2
  exit 1
fi
cp "$CG100" "$OUT_DIR/cgmlst_profiles.tsv"

N_LOCI="$(awk -F'\t' 'NR==1 {print NF-1}' "$OUT_DIR/cgmlst_profiles.tsv")"
echo "Core loci in cgMLST100: $N_LOCI (expected $CGMLST_EXPECTED_LOCI)"
if [[ "$N_LOCI" -ne "$CGMLST_EXPECTED_LOCI" ]]; then
  echo "WARNING: locus count differs from the manuscript's $CGMLST_EXPECTED_LOCI loci." >&2
fi
echo "Next: Rscript pipeline/09_cgmlst_distance.R"
