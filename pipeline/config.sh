#!/usr/bin/env bash
# ==============================================================================
# Shared configuration for the upstream genome-analysis pipeline
# ==============================================================================
# All parameters below mirror the Methods section of the manuscript. They can be
# overridden through environment variables, for example:
#
#   export LEGIONELLA_GENOME_WORKDIR=/data/legionella_genomes
#   export LEGIONELLA_CGMLST_SCHEMA=/db/legionella_cgmlst_1274
#   export LEGIONELLA_VFDB_SET_A=/db/VFDB_setA_nucleotide.fna
#   bash pipeline/02_checkm_qc.sh
#
# Reference databases and external tools are NOT distributed in this repository.

PIPELINE_ROOT="${LEGIONELLA_PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
REPO_ROOT="$(cd "$PIPELINE_ROOT/.." && pwd)"
WORKDIR="${LEGIONELLA_GENOME_WORKDIR:-$REPO_ROOT/data/genomes}"
ASSEMBLY_DIR="${LEGIONELLA_ASSEMBLY_DIR:-$WORKDIR/assemblies_raw}"
QC_PASS_DIR="$WORKDIR/assemblies_qc_passed"
FINAL_DIR="$WORKDIR/assemblies_final"
OUT_DIR="$WORKDIR/upstream_results"

mkdir -p "$WORKDIR" "$ASSEMBLY_DIR" "$QC_PASS_DIR" "$FINAL_DIR" "$OUT_DIR"

FASTA_EXT="${LEGIONELLA_FASTA_EXT:-fasta}"
THREADS="${LEGIONELLA_THREADS:-8}"
PARALLEL_JOBS="${LEGIONELLA_PARALLEL_JOBS:-4}"

# ------------------------------------------------------------------------------
# External tools (override if not on PATH)
# ------------------------------------------------------------------------------
CHECKM_BIN="${LEGIONELLA_CHECKM:-checkm}"
NUCMER_BIN="${LEGIONELLA_NUCMER:-nucmer}"
DELTA_FILTER_BIN="${LEGIONELLA_DELTA_FILTER:-delta-filter}"
SHOW_SNPS_BIN="${LEGIONELLA_SHOW_SNPS:-show-snps}"
EL_GATO_BIN="${LEGIONELLA_EL_GATO:-el_gato.py}"
CHEWBBACA_BIN="${LEGIONELLA_CHEWBBACA:-chewBBACA.py}"
MAKEBLASTDB_BIN="${LEGIONELLA_MAKEBLASTDB:-makeblastdb}"
BLASTN_BIN="${LEGIONELLA_BLASTN:-blastn}"
DATASETS_BIN="${LEGIONELLA_DATASETS:-datasets}"

# ------------------------------------------------------------------------------
# Reference databases (must be provided locally)
# ------------------------------------------------------------------------------
ACCESSION_LIST="${LEGIONELLA_ACCESSION_LIST:-$WORKDIR/accessions.txt}"
METADATA_TSV="${LEGIONELLA_ISOLATE_METADATA:-$WORKDIR/isolate_metadata.tsv}"
EL_GATO_DB="${LEGIONELLA_EL_GATO_DB:-}"              # optional: el_gato --sbt
EL_GATO_PROFILE="${LEGIONELLA_EL_GATO_PROFILE:-}"    # optional: el_gato --profile
CGMLST_SCHEMA="${LEGIONELLA_CGMLST_SCHEMA:-}"        # 1,274-locus chewBBACA schema
CGMLST_PTF="${LEGIONELLA_CGMLST_PTF:-}"              # optional Prodigal training file
CGMLST_BSR="${LEGIONELLA_CGMLST_BSR:-}"              # optional; default from schema config
CGMLST_EXPECTED_LOCI="${LEGIONELLA_CGMLST_EXPECTED_LOCI:-1274}"
VFDB_SET_A_FASTA="${LEGIONELLA_VFDB_SET_A:-}"        # VFDB core curated setA nucleotide FASTA
VFDB_CATEGORY_MAP="${LEGIONELLA_VFDB_CATEGORY_MAP:-$PIPELINE_ROOT/templates/VFDB_category_groups.tsv}"

# ------------------------------------------------------------------------------
# Thresholds from the manuscript Methods
# ------------------------------------------------------------------------------
MIN_COMPLETENESS="${LEGIONELLA_MIN_COMPLETENESS:-90}"
MAX_CONTAMINATION="${LEGIONELLA_MAX_CONTAMINATION:-5}"
MAX_STRAIN_HETEROGENEITY="${LEGIONELLA_MAX_STRAIN_HETEROGENEITY:-50}"
MAX_CONTIGS="${LEGIONELLA_MAX_CONTIGS:-500}"
MIN_GENOME_MB="${LEGIONELLA_MIN_GENOME_MB:-3.0}"
MAX_GENOME_MB="${LEGIONELLA_MAX_GENOME_MB:-4.2}"
MIN_GC_PCT="${LEGIONELLA_MIN_GC_PCT:-37.5}"
MAX_GC_PCT="${LEGIONELLA_MAX_GC_PCT:-39.5}"
CHECKM_MARKER_LINEAGE="${LEGIONELLA_CHECKM_MARKER_LINEAGE:-Gammaproteobacteria}"
SNP_DUPLICATE_CUTOFF="${LEGIONELLA_SNP_DUPLICATE_CUTOFF:-10}"
VFDB_MIN_IDENTITY_PCT="${LEGIONELLA_VFDB_MIN_IDENTITY_PCT:-70}"
VFDB_MIN_REF_COVERAGE_PCT="${LEGIONELLA_VFDB_MIN_REF_COVERAGE_PCT:-70}"
VFDB_EVALUE="${LEGIONELLA_VFDB_EVALUE:-1e-5}"
