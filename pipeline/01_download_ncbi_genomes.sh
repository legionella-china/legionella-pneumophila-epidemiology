#!/usr/bin/env bash
# ==============================================================================
# Step 1 (optional): download L. pneumophila assemblies from NCBI
# ==============================================================================
# Input: one NCBI assembly accession (GCA_...) per line in $ACCESSION_LIST.
# Output: one genome FASTA per assembly in $ASSEMBLY_DIR.
# Isolation province, city and source are extracted from NCBI BioSample records
# and should be curated into $METADATA_TSV (see templates/isolate_metadata.tsv).

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

if [[ ! -f "$ACCESSION_LIST" ]]; then
  echo "ERROR: accession list not found: $ACCESSION_LIST" >&2
  echo "Set LEGIONELLA_ACCESSION_LIST to a file containing one GCA_ accession per line." >&2
  exit 1
fi

echo "Accessions: $(grep -cve '^[[:space:]]*$' "$ACCESSION_LIST")"
echo "Downloading to: $WORKDIR"

"$DATASETS_BIN" download genome accession \
  --inputfile "$ACCESSION_LIST" \
  --include genome,assembly-stat \
  --filename "$WORKDIR/ncbi_genomes.zip"

unzip -oq "$WORKDIR/ncbi_genomes.zip" -d "$WORKDIR/ncbi_download"

find "$WORKDIR/ncbi_download" -type f -name '*.fna' -print0 |
  while IFS= read -r -d '' fna; do
    acc="$(basename "$(dirname "$(dirname "$fna")")")"
    cp "$fna" "$ASSEMBLY_DIR/${acc}.${FASTA_EXT}"
  done

echo "Downloaded FASTA files: $(find "$ASSEMBLY_DIR" -maxdepth 1 -type f -name "*.${FASTA_EXT}" | wc -l)"
echo "Next: curate $METADATA_TSV from NCBI BioSample attributes, then run 02_checkm_qc.sh"
