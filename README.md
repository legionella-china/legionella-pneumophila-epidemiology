# Analysis code: *Legionella pneumophila* epidemiology and genomics in China

This repository contains the downstream analysis code for the manuscript **“Climate, urbanization and household infrastructure shape Legionnaires’ disease epidemiology in China”** submitted to *Nature Microbiology*.

The analyses combine city-level clinical tNGS positivity data, meteorological reanalysis data, socioeconomic and housing indicators, and publicly available *L. pneumophila* genomes.

> **Privacy note:** No individual-level clinical data, raw surveillance tables, isolate-level metadata or generated outputs are included in this repository.

## Scope and provenance

This repository includes the complete workflow described in the Methods:

- upstream genome quality control, dereplication, MLST, cgMLST and VFDB annotation (`pipeline/`);
- epidemic and seasonal analyses;
- meteorological machine-learning classification and SHAP analyses;
- socioeconomic and household-infrastructure regression analyses;
- downstream cgMLST spatial-genetic analyses;
- PCoA-based population-structure adjustment and virulence-associated feature analyses.

See [`ANALYSIS_PROVENANCE.md`](ANALYSIS_PROVENANCE.md) for tool versions and [`pipeline/README.md`](pipeline/README.md) for the upstream pipeline configuration.

## Repository structure

```text
R/                         Shared configuration, constants and helper functions
pipeline/                  Upstream genome QC, dereplication, MLST, cgMLST and VFDB annotation
  config.sh                Tool, database and threshold configuration
  templates/               Metadata and VFDB category-mapping templates
scripts/
  01_epidemiology/         High-positivity definitions and seasonal amplitude
  02_climate_ml/           Continuous and binary meteorological prediction models
  03_infrastructure/       GLMM and GAM models for socioeconomic/infrastructure factors
  04_genomic_spatial/      Geographic distance, Mantel tests and distance-stratified plots
  05_genomic_virulence/    PCoA, source- and climate-associated virulence analyses
data/README.md             Description of expected local input files
results/                   Local output directory (not tracked by Git)
```

## Requirements

- R >= 4.2
- Key packages: `here`, `readxl`, `openxlsx`, `writexl`, `dplyr`, `tidyr`, `tibble`, `purrr`, `broom`, `ggplot2`, `patchwork`, `ggpubr`, `forestplot`, `mgcv`, `lme4`, `geosphere`, `vegan`, `ape`, `ranger`, `xgboost`, `lightgbm`, `glmnet`, `catboost`, `pROC`, `fastshap`, `car`, `performance`, `MASS`, `lmtest`, `sandwich`

To generate a version record after installing the packages, run:

```r
Rscript R/03_session_info.R
```

## Configuration

Set the local input and output directories before running any script:

```r
Sys.setenv(LEGIONELLA_DATA_DIR = "D:/path/to/private/data")
Sys.setenv(LEGIONELLA_OUTPUT_DIR = "D:/path/to/output")
```

Alternatively, place the required files in `data/raw/` and use the default `results/` directory. See `data/README.md` for the expected file names and sheets.

Optional parameters:

| Variable | Default | Meaning |
|---|---|---|
| `LEGIONELLA_REGION` | `national` | `national`, `north`, or `south` for ML scripts |
| `LEGIONELLA_THRESHOLD` | `p75` | `p75`, `p60`, or `p90` for high-positivity labels |
| `LEGIONELLA_N_REPEATS` | `20` | Number of random city-split repeats |
| `LEGIONELLA_SHAP_NSIM` | `100` | Monte Carlo samples for `fastshap::explain()` |
| `LEGIONELLA_MANTEL_PERMUTATIONS` | `9999` | Mantel permutations |

## Suggested execution order

Run the upstream genome pipeline first (see [`pipeline/README.md`](pipeline/README.md) for external tool and database setup):

```text
bash pipeline/01_download_ncbi_genomes.sh      # optional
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

Then run the downstream analyses from the repository root:

```text
scripts/01_epidemiology/01_define_high_positivity_months.R
scripts/01_epidemiology/02_seasonal_amplitude.R
scripts/01_epidemiology/03_plot_seasonal_amplitude_latitude.R

scripts/02_climate_ml/01_continuous_positivity_models.R
scripts/02_climate_ml/02_high_positivity_models.R

scripts/03_infrastructure/01_glmm_high_positivity.R
scripts/03_infrastructure/02_plot_forest_glmm.R
scripts/03_infrastructure/03_gam_continuous_positivity.R
scripts/03_infrastructure/04_plot_gam_curves.R

scripts/04_genomic_spatial/01_geographic_distance_matrix.R
scripts/04_genomic_spatial/02_match_pairwise_distances.R
scripts/04_genomic_spatial/03_mantel_global.R
scripts/04_genomic_spatial/04_compare_same_vs_different_city.R
scripts/04_genomic_spatial/05_distance_stratified_boxplot.R

scripts/05_genomic_virulence/01_pcoa_population_structure.R
scripts/05_genomic_virulence/02_source_virulence_models.R
scripts/05_genomic_virulence/03_plot_source_effects.R
scripts/05_genomic_virulence/04_climate_virulence_models.R
scripts/05_genomic_virulence/05_plot_climate_forest.R
```

Some downstream scripts depend on intermediate files produced by earlier scripts. The default output file names are defined in each script and can be overridden through `R/00_config.R`.

## Data availability

Publicly available meteorological, demographic and genome data sources are described in the manuscript. Individual-level tNGS results cannot be made publicly available because of patient privacy and institutional policies. De-identified data may be requested from the corresponding authors subject to approval.

## Contact

Corresponding authors: Tian Qin (`qintian@icdc.cn`) and Jianguo Xu (`xujianguo@icdc.cn`).
