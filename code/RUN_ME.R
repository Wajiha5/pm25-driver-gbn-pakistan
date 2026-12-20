# =====================================================================================================
# RUN_ME.R  One-click reproduction of: "Quantifying Regional and Seasonal Effects of Meteorology, Crop Fires
#           and Dust on Daily PM2.5 Using Gaussian Bayesian Networks with a Standardized Index".
#
# HOW TO RUN: 1) put the data files in the folder data/ next to this code/ folder (see data/README.md);
#             2) open this file in RStudio and click "Source" (or: Rscript code/RUN_ME.R).
# Outputs go to results/: derived_data/, tables/, figures/ (PDF + 600 dpi PNG), figures/manuscript/
# (figures under their names in the paper) and tables/sessionInfo.txt. Data files are only read, never changed.
# Run time: on a 4-core laptop about 5 to 6 hours for the main steps (several workers are used on Windows too); the optional checks
# (RUN_CHECKS = TRUE) refit every mixture three more times and add several hours. A progress line is printed for each city, and an
# interrupted run resumes at the first unfinished step (see RESUME below).
# =====================================================================================================
RUN_CHECKS <- FALSE  # TRUE adds the supplementary checks (mixture width floor 2%/10%, K up to 8); their results are in Table S1

# ---- 0. Folders ----
CODE_DIR <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
if (is.null(CODE_DIR)) { a <- grep("--file=", commandArgs(FALSE), value = TRUE); CODE_DIR <- if (length(a)) dirname(normalizePath(sub("--file=", "", a[1]))) else getwd() }
BASE     <- dirname(CODE_DIR)                 # repository folder
DATA_DIR <- file.path(BASE, "data")
OUT_DIR  <- file.path(BASE, "results")
stopifnot(file.exists(file.path(CODE_DIR, "00_setup.R")), dir.exists(DATA_DIR))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Packages (installed only if missing) ----
cran <- c("data.table", "R.utils", "ggplot2", "patchwork", "ggrepel", "ggnewscale", "scales", "ragg", "png", "sf", "rnaturalearthdata",
          "MASS", "mixtools", "goftest", "trend", "xgboost", "bnlearn", "BiDAG", "spdep")
bioc <- c("graph", "RBGL", "Rgraphviz")   # needed by BiDAG
miss_b <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_b)) { if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install(miss_b, update = FALSE, ask = FALSE) }
miss_c <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_c)) install.packages(miss_c)

# ---- 2. Steps, in the order of the paper ----
steps <- list(c("00_altitude.R"), c("00_hillshade.R"), c("01_regions.R"),                       # Step 1: regions
              c("02_standardize.R", "cams"), c("02_standardize.R", "cnn"),                        # Step 3: SPM2.5I (CAMS, NASA CNN)
              c("03_drivers.R"),                                                                  # Step 2: driver anomalies
              c("04_bn.R", "z_kcgmd", "cams"), c("04_bn.R", "z_kcgmd", "cnn"), c("04_bn.R", "z_gamma", "cams"),   # Steps 4-5
              c("14_loco.R"), c("15_moran.R"), c("16_spatial_boot.R"),                                  # Step 5 unseen cities; Step 7 spatial dependence (added 20 Dec 2026)
              c("05_embassy.R"),                                                                  # Step 7: ground monitors
              c("06_events.R", "cams"), c("06_events.R", "cnn"), c("08_drift.R", "cams"), c("08_drift.R", "cnn"), # Step 6
              c("07_figures.R"), c("07a_fig1_map.R"))
if (RUN_CHECKS) steps <- c(steps, list(c("13_width_floor_check.R"), c("10_k8_check.R")))
steps <- c(steps, list(c("12_results_figs.R")))                                                   # manuscript figures + Table S1 numbers
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", M13_SIGMA_FLOOR = "0.05")
rs <- file.path(R.home("bin"), "Rscript"); t_all <- Sys.time()
# Resume (added 19 Dec 2026): each finished step leaves a marker in OUT_DIR/run_progress, and a new run skips those steps.
# Set RESUME <- FALSE, or delete the run_progress folder, to run everything again from the start.
RESUME <- TRUE
DONE_DIR <- file.path(OUT_DIR, "run_progress"); dir.create(DONE_DIR, showWarnings = FALSE, recursive = TRUE)
for (k in seq_along(steps)) { s <- steps[[k]]
  mark <- file.path(DONE_DIR, paste0(gsub("[^A-Za-z0-9]+", "_", paste(s, collapse = "_")), ".done"))
  if (RESUME && file.exists(mark)) { cat("\n==== step", k, "of", length(steps), ":", paste(s, collapse = " "), "==== already done, skipped\n"); next }
  cat("\n==== step", k, "of", length(steps), ":", paste(s, collapse = " "), "==== started", format(Sys.time(), "%H:%M"), "\n"); flush.console(); t0 <- Sys.time()
  st <- system2(rs, c(shQuote(file.path(CODE_DIR, s[1])), shQuote(DATA_DIR), shQuote(OUT_DIR), s[-1]))
  if (st != 0) stop("Step failed: ", paste(s, collapse = " "), "  (see the messages above)")
  writeLines(format(Sys.time()), mark)
  cat("done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n"); flush.console()
}

# ---- 3. Figures under their names in the manuscript ----
FIG <- file.path(OUT_DIR, "figures"); MS <- file.path(FIG, "manuscript"); dir.create(MS, showWarnings = FALSE)
names_ms <- c(Fig1_region_map = "Fig1_study_area_map", Fig3_index_fit = "Fig3_index_fit", Fig3_driver_effects_final = "Fig4_driver_effects",
              Fig4_events_and_drift = "Fig5_events_and_drift", Fig5_checks = "FigS2_checks", FigS2_total_effects_CI = "FigS1_total_effects_CI")
for (f in names(names_ms)) for (ext in c(".pdf", ".png")) file.copy(file.path(FIG, paste0(f, ext)), file.path(MS, paste0(names_ms[[f]], ext)), overwrite = TRUE)
cat("\nFig. 2 (flowchart) is LaTeX/TikZ: code/Fig2_flowchart_tikz.tex.\n")

# ---- 4. Record of the software versions ----
si <- c(capture.output(sessionInfo()), "", "Package versions used by the steps:",
        vapply(c(cran, bioc), function(p) paste(p, as.character(utils::packageVersion(p))), ""))
writeLines(si, file.path(OUT_DIR, "tables", "sessionInfo.txt"))
cat("\nALL DONE in", round(difftime(Sys.time(), t_all, units = "hours"), 2), "hours.", R.version.string, "\nOutputs:", OUT_DIR, "\n")
