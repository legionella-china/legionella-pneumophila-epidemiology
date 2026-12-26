# Analysis provenance

## Manuscript

**Climate, urbanization and household infrastructure shape Legionnaires’ disease epidemiology in China**

Corresponding authors: Tian Qin and Jianguo Xu  
Affiliation: National Institute for Communicable Disease Control and Prevention, Chinese Center for Disease Control and Prevention, Beijing, China

## Code included here

This repository provides implementations of the complete analytical workflow described in the Methods section:

- **Upstream genome analyses** (`pipeline/`): NCBI assembly download, CheckM-based assembly quality assessment and MIMAG-adapted filtering, metadata-supported NUCmer SNP dereplication, seven-locus MLST (`el_gato` v1.22.0), cgMLST (`chewBBACA` v3, 1,274 loci), and VFDB setA virulence-factor annotation by nucleotide BLAST.
- **Downstream statistical analyses** (`scripts/`): epidemic and seasonal analyses, meteorological machine-learning classification and SHAP analyses, socioeconomic and household-infrastructure regression analyses, cgMLST spatial-genetic analyses, and PCoA-adjusted virulence-associated feature analyses.

All command-line tools, reference databases, clinical data and isolate-level data are external to this repository; their expected locations and parameters are documented in `pipeline/README.md`, `pipeline/config.sh` and `data/README.md`. The upstream scripts follow the tool versions and thresholds stated in the manuscript; outputs should be verified against the submitted tables and figures before release.

## Statistical terminology

- `high_positivity` denotes a city-month with a positivity rate above the city-specific percentile threshold (`p75` by default; `p60` and `p90` used for sensitivity analyses). It is an analytical definition, not a validated WHO alert threshold.
- `amp_annual` is the annual harmonic amplitude, calculated as `sqrt(beta_sin^2 + beta_cos^2)`, equivalent to half the peak-to-trough range of the fitted annual harmonic.
- Odds ratios for socioeconomic and infrastructure variables are reported per 1-SD increase where variables were standardised.
