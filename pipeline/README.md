# Upstream genome-analysis pipeline

This directory contains executable implementations of the upstream genome analyses described in the Methods section of the manuscript: assembly quality control and dereplication, seven-locus MLST, cgMLST, and VFDB virulence-factor annotation. They are provided so that the repository covers the complete analytical workflow rather than only downstream secondary analyses.

> **Reproducibility note:** These scripts implement the tools, versions and thresholds stated in the manuscript. They require the external command-line tools and reference databases listed below, which are not redistributed here. Please run them on the original inputs and verify that the outputs reproduce the tables and figures in the submitted manuscript before making the repository public.

## Tools and reference databases

| Step | Tool (version in manuscript) | Reference data (not included) |
|---|---|---|
| QC | CheckM (`lineage_wf`, `qa -o 2`) | CheckM marker-gene data |
| Dereplication | MUMmer v4.x (`nucmer`, `delta-filter -1`, `show-snps`) | isolate metadata (strain name, year, province, city, source) |
| MLST | `el_gato` v1.22.0 | seven-locus *L. pneumophila* SBT allele/ST database |
| cgMLST | `chewBBACA` v3 (Pyrodigal, BLAST Score Ratio) | 1,274-locus core-gene schema + Prodigal training file |
| Virulence factors | NCBI BLAST+ (`makeblastdb`, `blastn`) | VFDB core curated dataset (setA), nucleotide FASTA |

Input genomes: 289 *L. pneumophila* assemblies from China downloaded from NCBI; isolate province, city and source extracted from NCBI BioSample records.

## Configuration

Edit `config.sh` or export environment variables before running any step:

```bash
export LEGIONELLA_GENOME_WORKDIR=/data/legionella_genomes
export LEGIONELLA_THREADS=8
export LEGIONELLA_PARALLEL_JOBS=4
export LEGIONELLA_ISOLATE_METADATA=/data/isolate_metadata.tsv
export LEGIONELLA_CGMLST_SCHEMA=/db/legionella_cgmlst_1274
export LEGIONELLA_VFDB_SET_A=/db/VFDB_setA_nucleotide.fna
export LEGIONELLA_VFDB_CATEGORY_MAP=pipeline/templates/VFDB_category_groups.tsv
```

See `templates/isolate_metadata.tsv` for the required metadata columns. `isolate_metadata.tsv` may contain all downloaded isolates (expected 289 rows) or only QC-passed isolates (expected 272 rows); step 05 aligns it automatically to `qc_report.tsv`. It must cover every genome entering SNP dereplication and must not be restricted to the final 215 representatives. The repository includes a populated `templates/isolate_metadata.tsv` covering all 289 genomes; Province and City are in English, `isolation_source` is the standardised source, and the original source description and source type are retained in `isolation_source_original` and `isolation_source_type`. See also `templates/VFDB_category_groups.tsv` for the category-to-functional-group mapping. The populated mapping file covers all 27 VFDB virulence-factor classes (`vf_id`, e.g. `VF0156`) and the 10 functional groups reported in Table S3. Step 11 extracts the VF ID from the BLAST subject title and maps it to `category` and `functional_group`; this is more robust than gene-name keyword matching. Functional group names `effector delivery system`, `exotoxin` and `immune modulation` are required by the downstream virulence models.

## Execution order

Run from the repository root:

```bash
bash pipeline/01_download_ncbi_genomes.sh      # optional: requires accession list
bash pipeline/02_checkm_qc.sh
Rscript pipeline/03_filter_assemblies.R
bash pipeline/04_nucmer_snp_pairs.sh
Rscript pipeline/05_dereplicate_genomes.R

bash pipeline/06_mlst_el_gato.sh
Rscript pipeline/07_summarize_mlst.R

bash pipeline/08_cgmlst_chewbbaca.sh
Rscript pipeline/09_cgmlst_distance.R

bash pipeline/10_vfdb_blast.sh
Rscript pipeline/11_summarize_vfdb.R
```

## Parameters implemented from the Methods

- **Assembly QC (MIMAG-adapted):** completeness ≥90%, contamination ≤5%, strain heterogeneity ≤50%, ≤500 contigs, genome size 3.0–4.2 Mb, GC 37.5–39.5%, CheckM marker lineage Gammaproteobacteria. Expected: 17 excluded from 289 → 272 retained.
- **Dereplication:** pairwise NUCmer (default parameters) → `delta-filter -1` → `show-snps`; <10 SNPs **and** metadata support (identical strain names or matching isolation years and locations); representative chosen by metadata completeness, then lowest contamination, highest completeness, fewest contigs, highest N50. Expected: 34 duplicate groups, 57 removed → 215 genomes.
- **MLST:** `el_gato` v1.22.0, seven loci (`flaA`, `pilE`, `asd`, `mip`, `mompS`, `proA`, `neuA/neuAh`); `MD-` for incomplete profiles, `MA-` for ambiguous multi-allele calls, `NOVEL` for complete profiles absent from the reference database.
- **cgMLST:** `chewBBACA` v3, 1,274 loci, `cgMLST100` profiles (no missing calls), exact profile matching for cgST assignment.
- **VFDB:** `blastn` against VFDB setA, ≥70% nucleotide identity and ≥70% reference coverage (`100 × length / slen`); copy number = number of qualifying BLAST hits per strain; 27 categories summed into 10 functional groups. `copy_number_best_hit` is additionally reported as a sensitivity check against multiple BLAST hits per reference gene.

## Link to downstream scripts

| Upstream output | Used by |
|---|---|
| `upstream_results/derep_representatives.tsv` + `assemblies_final/` | isolate set for all downstream genomic analyses |
| `upstream_results/mlst_profiles.tsv` | ST distribution, Fig. 5A |
| `upstream_results/cgmlst_profiles.tsv` / `cgst_assignments.tsv` | cgST summary and phylogenetic tree, Fig. 5B |
| `upstream_results/cgmlst_allelic_distance.tsv` | `scripts/04_genomic_spatial/*` and `scripts/05_genomic_virulence/01_pcoa_population_structure.R` (set `LEGIONELLA_EXPORT_DOWNSTREAM_XLSX=TRUE` in step 09 to write `cgmlst_allelic_distance.xlsx` directly) |
| `upstream_results/vfdb_copy_numbers.tsv` / `vfdb_group_totals.tsv` | `scripts/05_genomic_virulence/02_source_virulence_models.R` and `04_climate_virulence_models.R` |

Note: cgST numeric identifiers in `09_cgmlst_distance.R` are local sequential IDs by default. If the published cgST numbering is required, supply a `profile_key → cgST` mapping via `LEGIONELLA_CGST_MAP`.
