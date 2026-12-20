# Effects of meteorology, crop fires and dust on daily PM2.5 in Pakistan (Gaussian Bayesian networks)

R code for the article:

> Batool Awan, W., Li, J., Ali, Z. Quantifying Regional and Seasonal Effects of Meteorology, Crop Fires and Dust on
> Daily PM2.5 Using Gaussian Bayesian Networks with a Standardized Index. Submitted to *Environmental Pollution*.

The code groups 32 Pakistani cities into six regions, standardizes daily PM2.5 (CAMS EAC4, 2003-2025) with a
Gaussian mixture (SPM2.5I), learns Gaussian Bayesian networks of the index and its drivers (ERA5 weather, FIRMS
crop fires, MERRA-2 dust) for each region and season, evaluates the prediction of extreme days on 2019-2025,
characterizes extreme events and their trends, and checks the results against US Embassy ground monitors and the
NASA MERRA-2 CNN PM2.5 product.

## How to run
1. Download this repository (green **Code** button, **Download ZIP**) and unzip it.
2. Download `M13_data.zip` from the **Releases** page of this repository and unzip its files into the `data/` folder
   (see `data/README.md` for the sources of each file).
3. Open `code/RUN_ME.R` in RStudio and click **Source** (or run `Rscript code/RUN_ME.R`).

`RUN_ME.R` installs missing packages, runs all steps in the order of the paper and writes every output to `results/`:
`tables/`, `figures/`, `figures/manuscript/` (figures under their names in the paper), `derived_data/` and
`tables/sessionInfo.txt` (R and package versions). It stops with the name of the step if anything fails.
Run time on a 4-core laptop: about 5 to 6 hours for the main steps; the optional checks (`RUN_CHECKS = TRUE`) add several hours. A progress line is printed for each city, and an interrupted run resumes at the first unfinished step (set `RESUME <- FALSE` in `RUN_ME.R` to start again from the beginning).

## Software
Analyses for the paper were run in R 4.6.2. Main packages: BiDAG (partition MCMC, BGe score), bnlearn (hill climbing,
bootstrap, total effects), mixtools (Gaussian mixtures), goftest (Anderson-Darling), trend (Sen's slope, Mann-Kendall,
Pettitt), xgboost (benchmark), spdep (spatial autocorrelation), data.table, ggplot2, sf. BiDAG needs the Bioconductor packages graph, RBGL and Rgraphviz,
which `RUN_ME.R` installs. The exact versions are written to `results/tables/sessionInfo.txt`.

## Scripts, in order
| Script | Step in the paper | Main outputs |
|---|---|---|
| 00_setup.R, 00_bnfuns.R | shared settings (seed 20261129), helper functions | |
| 00_altitude.R, 00_hillshade.R | city altitude and map relief (copied from `data/` when present, otherwise from NASA SRTM tiles) | `derived_data/` |
| 01_regions.R | Step 1: grouping of cities into regions | `derived_data/regions_rule_based.csv` |
| 03_drivers.R | Step 2: removal of the seasonal cycle from the drivers | `derived_data/drivers_daily_*.csv.gz` |
| 02_standardize.R | Step 3: standardization of daily PM2.5 (Gaussian mixture, SPM2.5I) | `derived_data/z_*_daily.csv.gz`, `tables/T4_*` |
| 04_bn.R | Steps 4-5: Gaussian Bayesian networks, link probabilities, total effects, prediction of extreme days | `tables/T1_*`, `T2_*`, `T5_*` |
| 06_events.R, 08_drift.R | Step 6: extreme events, trends, observed vs expected share of extreme days | `tables/E*`, `D*` |
| 14_loco.R | Step 5: leave-one-city-out validation (Table 3, column Unseen city); also saves the network residuals | `tables/T6_*`, `derived_data/gbn_residuals_daily.csv.gz` |
| 05_embassy.R | Step 7: checks with ground monitors | `tables/T3_*` |
| 15_moran.R | Step 7: Moran's I, Geary's C and General G of the index and residuals (Table S3) | `tables/T7_*` |
| 16_spatial_boot.R | Step 7: spatial block bootstrap of the total effects (Table S1) | `tables/T8_*` |
| 07_figures.R, 07a_fig1_map.R, 12_results_figs.R | figures and tables of the paper | `figures/` |
| 10_k8_check.R, 13_width_floor_check.R | supplementary sensitivity checks | `tables/` |
| Fig2_flowchart_tikz.tex | Fig. 2 (LaTeX/TikZ) | |

## Licence
Code: MIT licence (see LICENSE). Data files keep the licences of their providers (see data/README.md).
