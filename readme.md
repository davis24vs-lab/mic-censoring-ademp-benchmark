# Microdilution Censoring Geometry, Estimator Bias, and Spurious Statistical Interactions in Quantitative Antimicrobial Resistance Regression

Reproducible R benchmark and CRyPTIC v1.1.1 empirical evaluation accompanying the manuscript:

> Vallejos Soto, D. A. (2026). *Microdilution Censoring Geometry, Estimator Bias, and Spurious Statistical Interactions in Quantitative Antimicrobial Resistance Regression: An ADEMP Benchmark and CRyPTIC Evaluation*.

## Repository Structure

```
mic-censoring-ademp-benchmark/
├── scripts/
│   ├── 01_sim_main_effects.R      # ADEMP Modules A, B, D, and unified single-seed Module E
│   ├── 02_sim_interactions.R      # ADEMP Modules C, F (2,000 reps), and unified F2 (1,000 reps)
│   ├── 03_cryptic_empirical.R     # CRyPTIC v1.1.1 empirical Tables 4–5, Fig. 4B (35 mutations), UKMYC6 bounds
│   └── 04_generate_figures.R      # Publication-ready PNG + PDF generation for Figs. 1–4B
├── outputs/
│   ├── sim/                       # Summary CSVs for Modules A, B, C, D, E, F, and F2
│   ├── empirical/                 # CRyPTIC 14-drug censoring profile, Tables 4–5, 35-mutation Fig. 4B CSV, UKMYC6 bounds
│   └── figures/                   # Fig1_ADEMP_Bias_and_Coverage, Fig2_Distributional_Robustness_ModuleB, Fig3_Spurious_Interactions_ModuleC, Fig4A_CRyPTIC_14Drugs_Censoring, and Fig4B_CRyPTIC_Empirical_Divergence (PNG 300 dpi + vector PDF)
├── LICENSE                        # MIT License
└── README.md



```

## Software Requirements

Executed and verified in **R 4.6.0** (`x86_64-w64-mingw32`, Mersenne-Twister RNG):

* `data.table` (>= 1.18.0)

* `survival` (>= 3.8-6)

* `MASS` (>= 7.3-65)

* `ggplot2` (>= 3.5.0)

* `parallel` (base R)

## Data Requirements (CRyPTIC v1.1.1)

Simulations (`01_sim_main_effects.R` and `02_sim_interactions.R`) require no external files.

To reproduce the empirical CRyPTIC evaluation (`03_cryptic_empirical.R`), download the de-identified public CRyPTIC v1.1.1 tables from Zenodo ([DOI: 10.5281/zenodo.15679731](https://doi.org/10.5281/zenodo.15679731), CC-BY 4.0) into a local folder (default: `data/cryptic/`, or specify via `CRYPTIC_DIR`):

* `DST_MEASUREMENTS.csv.gz`

* `MUTATIONS.csv.gz`

* `GENOMES.csv.gz`

## Reproducing All Results and Figures

From the repository root (or inside `scripts/`):

```
# Optional: point to your local CRyPTIC v1.1.1 folder if not in ./data/cryptic
Sys.setenv(CRYPTIC_DIR = "path/to/data/cryptic")

source("scripts/01_sim_main_effects.R")   # ~8 min on 4 cores -> outputs/sim/01A..01E
source("scripts/02_sim_interactions.R")   # ~16 min on 4 cores -> outputs/sim/02C, 02F, 02F2
source("scripts/03_cryptic_empirical.R")  # ~20 s -> outputs/empirical/03A..03E
source("scripts/04_generate_figures.R")   # ~5 s -> outputs/figures/Fig1..Fig4B (.png & .pdf)



```

## Key Methodological Notes

* **Unified single-seed benchmarking**: All compared estimators within every scenario of Modules A, B, C, D, E, F, and F2 are fitted to identical simulated datasets using deterministic Mersenne-Twister seeds (`20261207` in A, `20261257` in B, `20261207+90000` in C, `20261208` in D, `20261212` in E, `20261209` in F, and `20261214` in F2; per-scenario offset `+ idx*1009L`).

* **Strict convergence tracking**: Interval and Tobit models require finite point estimates and `SE <= 20` log2 units; ordinal proportional-odds models (`MASS::polr`) require `convergence == 0`. Both conditional and unconditional rejection rates are recorded in all output CSVs.

* **Empirical CRyPTIC pipeline**: Masks 13 curated H37Rv-reference and lineage-associated polymorphisms (WHO Catalogue 3rd ed., 2026) without removing carrier isolates, restricts ETH target-gene analysis to `ethA`, `inhA`, and `fabG1`, excludes >90%-saturated `rpoB` mutations from LOESS smoothing in Fig. 4B and from Benjamini-Hochberg Wald inference in Table 5, and computes UKMYC6-verified non-parametric lower bounds (`>= +7.06 log2`).

## License

Code is released under the MIT License (`LICENSE`). Empirical analyses rely exclusively on de-identified CRyPTIC v1.1.1 tables released under CC-BY 4.0.