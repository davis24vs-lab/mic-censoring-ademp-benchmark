# Microdilution Censoring Geometry, Estimator Bias, and Spurious Statistical Interactions in Quantitative AMR Regression

Reproducible R code and summary outputs for the ADEMP Monte Carlo benchmark (Modules A through F2) and exploratory CRyPTIC *Mycobacterium tuberculosis* evaluation.

## Author
Davis A. Vallejos Soto (Independent Biomedical Researcher, Chiclayo, Peru)

## Software Environment
- **R:** version 4.6.0 (Mersenne-Twister RNG)
- **Key packages:** `data.table`, `survival` (v3.8-6), `MASS`, `parallel`, `ggplot2`

## Repository Structure
- `scripts/`: Numbered R scripts (`01` through `11`) reproducing all ADEMP simulation modules (A–F2), empirical CRyPTIC analyses, AIC comparisons, and figures.
- `outputs/sim/`: Aggregated simulation result CSVs across all modules.
- `outputs/empirical/`: Empirical CRyPTIC summary tables, AIC model comparisons, and phylogenetic marker profiles.
- `outputs/figures/`: High-resolution figures (300 DPI PNG and PDF).

## Empirical Data (CRyPTIC v1.1.1)
Raw CRyPTIC tables are not redistributed here due to file size. Download the frozen release **v1.1.1** (CC-BY 4.0) from Zenodo:
- https://doi.org/10.5281/zenodo.15679731

Update `cryptic_dir` at the top of scripts `03`, `05`, `07`, `08`, `09`, `10`, and `11` to point to your local folder containing `DST_MEASUREMENTS.csv.gz`, `GENOMES.csv.gz`, and `MUTATIONS_CRyPTIC_CANDIDATE_GENES.csv`.

## License
MIT License (code). CRyPTIC data remain under their original CC-BY 4.0 license.
