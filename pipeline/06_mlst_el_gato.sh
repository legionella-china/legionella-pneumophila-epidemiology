#!/usr/bin/env bash
# ==============================================================================
# Step 6: seven-locus MLST (SBT) with el_gato v1.22.0
# ==============================================================================
# Methods: el_gato v1.22.0; seven-locus L. pneumophila SBT scheme
# (flaA, pilE, asd, mip, mompS, proA, neuA/neuAh), including optimisations for
# multicopy mompS and the neuA/neuAh locus.
#
# Output: $OUT_DIR/mlst_raw.tsv (merged possible_mlsts.txt from all isolates)

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

mapfile -t FASTAS < <(find "$FINAL_DIR" -maxdepth 1 -type f -name "*.${FASTA_EXT}" | sort)
if [[ "${#FASTAS[@]}" -eq 0 ]]; then
  echo "ERROR: no assemblies in $FINAL_DIR; run 05_dereplicate_genomes.R first" >&2
  exit 1
fi

EL_GATO_ROOT="$WORKDIR/el_gato"
mkdir -p "$EL_GATO_ROOT"

opt_args=()
if [[ -n "$EL_GATO_DB" ]]; then opt_args+=(--sbt "$EL_GATO_DB"); fi
if [[ -n "$EL_GATO_PROFILE" ]]; then opt_args+=(--profile "$EL_GATO_PROFILE"); fi

printf 'Sample\tST\tflaA\tpilE\tasd\tmip\tmompS\tproA\tneuA_neuAH\n' > "$OUT_DIR/mlst_raw.tsv"
: > "$OUT_DIR/el_gato_stdout.tsv"

echo "Running el_gato on ${#FASTAS[@]} assemblies"
for f in "${FASTAS[@]}"; do
  sample="$(basename "$f" ".${FASTA_EXT}")"
  out_sample="$EL_GATO_ROOT/$sample"
  "$EL_GATO_BIN" --assembly "$f" --out "$EL_GATO_ROOT" --sample "$sample" \
    --header --overwrite "${opt_args[@]+"${opt_args[@]}"}" >> "$OUT_DIR/el_gato_stdout.tsv"
  if [[ -f "$out_sample/possible_mlsts.txt" ]]; then
    tail -n +2 "$out_sample/possible_mlsts.txt" >> "$OUT_DIR/mlst_raw.tsv"
  else
    echo "WARNING: no possible_mlsts.txt for $sample" >&2
  fi
done

echo "MLST profiles written to: $OUT_DIR/mlst_raw.tsv"
echo "Next: Rscript pipeline/07_summarize_mlst.R"
