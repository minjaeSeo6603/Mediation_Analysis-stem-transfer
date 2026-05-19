# Mediation Analysis: STEM Transfer Penalty and Mental Health

Replication code, data, and writeup for *Channels of Negative Earnings for
Community-College Transfer Students: A Selection-and-Mediation Analysis in
NLSY97* (Seo, Harris School, May 2026).

## What the paper does

The NLSY97 cohort (born 1980–1984) is used to estimate the
conditional-on-BA-completion transfer wage ATT (CC-ATT) under a Heckman-style
selection-on-observables design augmented with the 1997 Achenbach Behavior
Problems Index. Five estimators (OLS, 1:1 and 1:3 PSM, IPW, AIPW) place the
point estimate between −$5,189 and −$7,770 per year. A stepped specification
ladder is reported in both natural-sample and common-sample form to separate
sample-composition from conditioning-set channels. Post-treatment mental
health (MHI-5 2004/2006/2008) is tested as a mediator under both Baron–Kenny
and ACME (Imai et al. 2010) frameworks; the indirect effect is a precise null
at the available sample size.

## Folder layout

```
.
├── 00_code/                      # all analysis (R)
│   ├── 00_helpers/               # shared functions + paths
│   ├── 01_cleaning/              # NLSY extracts → analysis_ready.rds
│   ├── 02_descriptives/          # Table 1, Figure 1 (distributions)
│   ├── 03_main_penalty/          # Miller benchmark, low-income headline
│   ├── 04_mechanism/             # mental health, occupation, latent factors
│   ├── 05_andrews/               # Andrews-Li-Lovenheim replication (Tables 31–33)
│   ├── 06_psm/                   # PSM main + bootstrap (Table 14, Figs A.1–A.2)
│   ├── 07_heterogeneity/         # Belfield-Bahr track, STEM, first-gen
│   ├── 08_robustness/            # common-sample ladder, missingness, major check
│   ├── 09_mediation/             # ACME (mediation package)
│   ├── 10_visualization/         # mobility + wage trajectory figures
│   └── run_all.R                 # one-shot replication entry point
├── 01_data/
│   ├── raw/                      # NLSY97 extracts (gitignored, BLS license)
│   └── processed/                # *.rds, *.csv intermediate datasets
├── 02_outputs/
│   ├── figures/                  # *.pdf cited in main.tex
│   └── tables/                   # *.txt / *.csv cited in main.tex
├── 03_writeup/
│   ├── main.tex                  # paper source
│   ├── refs.bib                  # bibliography
│   ├── aer.bst                   # AER bibliography style
│   ├── main.pdf                  # compiled paper
│   └── motivation_screenshots/
├── .here                         # marker for here::here() resolution
├── .gitignore
└── README.md
```

## How to replicate

### 1. Install R (≥ 4.5) and required packages

The pipeline is R-only. From the project root:

```r
install.packages(c(
  "here", "data.table", "dplyr", "stringr", "tidyr", "broom",
  "modelsummary", "sandwich", "lmtest", "AER",
  "MatchIt", "WeightIt", "cobalt", "PSweight",
  "mediation", "ggplot2", "scales", "patchwork"
))
```

### 2. Place the NLSY97 extracts

The three NLS Investigator extracts are not redistributable. After receiving
them from `nlsinfo.org`, place them under `01_data/raw/` as:

```
01_data/raw/minjaeseo-1/minjae_research_01.{csv,NLSY97,R}
01_data/raw/minjaeseo-2/minjaeseo-2.{csv,NLSY97,R}
01_data/raw/minjaeseo-3/minjaeseo-3.{csv,NLSY97,R}
```

The minimal variable set required is documented in
`03_writeup/NLS_INVESTIGATOR_EXTRACT_SPEC.md`.

### 3. Run everything

```bash
cd Mediation_Analysis-stem-transfer
Rscript 00_code/run_all.R
```

Total runtime is roughly 5–10 minutes on a 2024 laptop. Outputs land in
`02_outputs/tables/` and `02_outputs/figures/`. The processed datasets in
`01_data/processed/` are committed so the analysis can be re-run from the
descriptives step without re-cleaning the raw extracts.

### 4. Compile the paper

```bash
cd 03_writeup
latexmk -pdf main.tex
```

## Paper-to-script crosswalk

| Paper artifact                      | Script                                             |
|-------------------------------------|----------------------------------------------------|
| Figure 1 (`fig_dist_combined`)      | `02_descriptives/viz_01_distribution.R`            |
| Table 1 / Table 2 (M1–M7 ladder)    | `02_descriptives/03_descriptives.R`                |
| Table 3 (Miller benchmark)          | `03_main_penalty/04_miller_comparison.R`           |
| Figure 4 (mobility decomp)          | `10_visualization/viz_02_mobility.R`               |
| Table tab:psm-att (5 estimators)    | `06_psm/10_psm_analysis.R`                         |
| Bootstrap CI                        | `06_psm/15_bootstrap_psm.R`                        |
| Table tab:mediation-timing          | `04_mechanism/05_mental_health_mechanism.R`        |
| Figure mh_mediation_timing          | `04_mechanism/05_mental_health_mechanism.R`        |
| ACME (Table 38)                     | `09_mediation/22_acme_mediation.R`                 |
| Latent-factor robustness (Table 42) | `04_mechanism/22_latent_skill_factors.R`           |
| Table tab:lowinc                    | `03_main_penalty/20_low_income_headline.R`         |
| Table tab:het (Andrews replication) | `05_andrews/19_andrews_paths.R`                    |
| Table tab:occ-distribution          | `04_mechanism/08_occupation_lockout.R`             |
| Belfield-Bahr workforce track       | `07_heterogeneity/13_aa_track_heterogeneity.R`     |
| Kappa robustness (track)            | `07_heterogeneity/16_track_robustness.R`           |
| STEM × first-gen heterogeneity      | `07_heterogeneity/17_h4_stem_firstgen.R`           |
| Figure wage_trajectory_age          | `10_visualization/viz_02_mobility.R`               |
| Figure psm_density / loveplot       | `06_psm/10_psm_analysis.R`                         |
| Appendix B (major endogeneity)      | `08_robustness/18_major_endogeneity_check.R`       |
| Appendix C (missingness)            | `08_robustness/22a_missingness_analysis.R`         |
| Common-sample ladder (Table 37)     | `08_robustness/21_common_sample_ladder.R`          |

## Citation

> Seo, M. (2026). *Channels of Negative Earnings for Community-College Transfer
> Students: A Selection-and-Mediation Analysis in NLSY97.* Harris School of
> Public Policy, University of Chicago. Working paper.

## Contact

minjaeseo@uchicago.edu
