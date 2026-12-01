# HoQ-weighted TOPSIS for 503B supplier selection - R reproduction

R scripts that rebuild every calculation in `HOQ and TOPSIS 22.xlsm` from its
inputs and check the results against the workbook's stored values.

## Setup
1. Install R (4.2 or later) and a C++ compiler (Rtools on Windows; Xcode
   Command Line Tools on macOS).
2. `install.packages(c("readxl", "Rcpp", "ggplot2", "scales"))` (ggplot2 >= 3.4)
3. Put `HOQ and TOPSIS 22.xlsm` in the repository folder, or edit `WB_PATH`
   in `00_params.R`.
4. Set the working directory to the repository folder.

## Run order
| Script | Reproduces (workbook tab) | Check printed |
|---|---|---|
| `00_params.R` | 'Simulation Parameters' | none (settings and helpers) |
| `01_rng_generator.R` | Config!F8:AN47 scores, AS8:AS47 firm means | score cells that differ (expect 0); max m_i error |
| `02_hoq.R` | HOQ Steps 1-14 (rows 36-59) | max weight error vs HOQ!I40:AQ40 and I58:AQ58 |
| `03_topsis.R` | TOPSIS_HoQ / Equal / CTQ, Kendall, 'Pairwise Comparison Results' | max CC error |
| `04_rq1_bootstrap.R` | 'Bootstrap HoQ' (RQ1) | boot mean/SD vs E5:F39 |
| `05_rq2.R` | RQ2 Findings, 'RQ2 Population Replicates', 'RH2 Score Distribution Fit', Figs 4-6/4-7 | T2-T2 ratio vs H32:H1031 |
| `06_rq3.R` | 'RQ3 Full Enumeration', RH3 worked-example tabs, RH3 histograms | Dirichlet draws vs T5:V1004; retention vs J61:J9940 |
| `07_crossval.R` | 'CV Inputs' / 'CV Weights' / 'CV TOPSIS' / 'CV Summary' | Test split vs 'FDA DATA'!L:P; Panel A vs B6:F10 |

`run_all.R` runs them in order. Outputs (CSV and PNG) go to `output/`.

## Random number streams (all documented on 'Simulation Parameters')
The workbook uses mulberry32, not R's default generator, so the scripts
compile the same generator with Rcpp (`01_rng_generator.R`).

| Use | Seed(s) | Method |
|---|---|---|
| Scores, Tier 1 / Tier 2 | 20261201 / 20261202 | two-stage Beta: m_i ~ Beta(30 mu, 30(1-mu)), x ~ Beta(7 m_i, 7(1-m_i)), score = min(5, 1 + floor(5x)); Marsaglia-Tsang gamma, Box-Muller normals (second value cached) |
| RQ1 bootstrap | 20261124 | multinomial resample of 38,400 records, B = 10,000 |
| RQ2 populations | 20270000 + 2p - 1 / + 2p | same score model, p = 1..1,000 |
| RQ3 CTQ draws | 777001 | Dirichlet(2,2,2), gamma(2) = -log(U1 U2) |
| RH3 worked examples | 20260917 | 10,000 Dirichlet(2,2,2) draws |
| Cross-validation | 20261121-20261125 | descending Fisher-Yates; Test = first 2,260 |

Checked in Excel before release (same algorithms in JavaScript): the
generator reproduces the Config scores (0 of 1,400 cells differ), the 1,000
RQ3 draws (max error 5e-16), the CV rep-1 Test set (2,260 of 2,260) and the
bootstrap means (~1e-10).
Tiny floating-point differences between C++ and JavaScript maths libraries
could, in principle, move a value that sits exactly on a score boundary.

