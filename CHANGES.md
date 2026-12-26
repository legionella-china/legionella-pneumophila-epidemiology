# Reorganisation notes

The original analysis code was supplied as a single Word document containing concatenated scripts. The following changes were made for public release:

1. Split the document into thematic, runnable R scripts.
2. Replaced hard-coded absolute Windows paths (`F:/...`, `G:/...`) with `R/00_config.R` environment-variable configuration.
3. Replaced hard-coded plot numbers with estimates computed from model objects where feasible.
4. Removed local font assumptions from non-Windows environments via `setup_plot_fonts()`.
5. Standardised the high-positivity label name from `high_incidence` to `high_positivity` while retaining backward compatibility.
6. Removed duplicate `library()` calls, obsolete commented-out exploratory code, and unfinished exploratory blocks that depended on undefined objects.
7. Added `README.md`, `ANALYSIS_PROVENANCE.md`, `.gitignore`, and `data/README.md`.
8. Added `pipeline/` with executable implementations of the upstream genome workflow described in Methods (CheckM QC and MIMAG-adapted filtering, NUCmer SNP dereplication, el_gato MLST, chewBBACA cgMLST, VFDB BLAST and feature summarisation), together with configuration and mapping templates; updated `README.md` and `ANALYSIS_PROVENANCE.md` accordingly.
9. Removed Chinese column-name remapping from `01_glmm_high_positivity.R`, `03_gam_continuous_positivity.R` and `04_plot_gam_curves.R`; scripts now assume English column names in the input workbook (documented in `data/README.md`).
10. Replaced remaining Chinese identifiers in code: province/city labels in `R/02_constants.R` and input filenames (`cgmlst_allelic_distance.xlsx`, `isolate_metadata.xlsx`, `virulence_climate_merged.xlsx`) across `scripts/`, `pipeline/` and `data/README.md`. Removed UTF-8 BOM from template TSV files.

11. Centralised all input-workbook worksheet indices in `INPUT_SHEETS` (`R/00_config.R`) and introduced `read_input_table()`; removed `sheet = N` arguments from the 15 `read_excel()` calls in `scripts/`. Setting an `INPUT_SHEETS` entry to `NULL` (or removing it) loads a single-sheet workbook with no `sheet` argument.

12. Made `pipeline/05_dereplicate_genomes.R` accept metadata for either all downloaded genomes (expected 289) or all QC-passed genomes (expected 272), automatically aligning rows to `qc_report.tsv`; missing or duplicate assembly identifiers now produce explicit errors. Documented that metadata must not be restricted to the final 215 dereplicated representatives.

13. Populated `pipeline/templates/isolate_metadata.tsv` with all 289 genome records from the study metadata workbook. Mapped `ID` to `assembly`, joined `strain` from the first worksheet, translated Province/City to English, standardised `isolation_source` while retaining the original description, and lower-cased source type (`environment`/`human`/`unspecified`). Added a `.gitignore` exception so the two public TSV templates are tracked while other TSV data remain ignored.

14. Populated `pipeline/templates/VFDB_category_groups.tsv` with the complete 27-class VFDB mapping and 10 functional groups from the study virulence classification. Extended `pipeline/11_summarize_vfdb.R` to support a `vf_id` identifier, extracting `VFxxxx` codes from BLAST subject titles (with `sseqid` fallback); also hardened `vfg_id` extraction. Updated `pipeline/README.md` accordingly.

All statistical choices, model structures and thresholds were kept aligned with the manuscript. Before making the repository public, please run the scripts on the original input files and verify that generated tables and figures reproduce the submitted results.

## Points to verify before submission

1. The original GAM code used `relative_humidity_pct_lag1`, whereas the current manuscript Methods state lag 3. The default in `scripts/03_infrastructure/03_gam_continuous_positivity.R` and `04_plot_gam_curves.R` preserves the original code (`lag1`); set `LEGIONELLA_GAM_RH_LAG=lag3` if the manuscript specification is authoritative.
2. The original continuous-positivity ML script contained two conflicting feature lists; the active final list used temperature lags plus `log_total_tests`. This is preserved as the default.
3. The original high-positivity ML script contained mixed national and southern regional output paths. Output paths are now region- and threshold-specific to avoid accidental cross-loading.
