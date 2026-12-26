#!/usr/bin/env bash
# ==============================================================================
# Step 2: assembly quality assessment with CheckM
# ==============================================================================
# Methods: "Assembly quality was assessed using CheckM and assembly statistics."
# Outputs: $OUT_DIR/checkm_qa.tsv (CheckM QA -o 2 table, used by 03_filter_assemblies.R)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

N_FASTA="$(find "$ASSEMBLY_DIR" -maxdepth 1 -type f -name "*.${FASTA_EXT}" | wc -l)"
if [[ "$N_FASTA" -eq 0 ]]; then
  echo "ERROR: no *.${FASTA_EXT} files found in $ASSEMBLY_DIR" >&2
  exit 1
fi

CHECKM_DIR="$WORKDIR/checkm"
mkdir -p "$CHECKM_DIR"

echo "Running CheckM lineage_wf on $N_FASTA assemblies (threads=$THREADS)"
"$CHECKM_BIN" lineage_wf \
  -t "$THREADS" \
  -x "$FASTA_EXT" \
  "$ASSEMBLY_DIR" \
  "$CHECKM_DIR"

"$CHECKM_BIN" qa -o 2 "$CHECKM_DIR/lineage.ms" "$CHECKM_DIR" > "$OUT_DIR/checkm_qa.tsv"

echo "CheckM QA written to: $OUT_DIR/checkm_qa.tsv"
echo "Next: Rscript pipeline/03_filter_assemblies.R"
