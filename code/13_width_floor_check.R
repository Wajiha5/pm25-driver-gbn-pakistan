# 13_width_floor_check.R  Sensitivity of the SPM2.5I to the minimum component width of the Gaussian mixture (Supplementary Table S1).
# Usage: Rscript 13_width_floor_check.R DATA_DIR OUT_DIR   (runs after the main 02_standardize.R cams step, which uses the 5% floor)
# Re-runs 02_standardize.R for CAMS with floors of 2% and 10% in OUT_DIR/sensitivity/width_floor_XX (the main outputs are not touched),
# then compares each with the main 5% run. Writes tables/T4_width_floor_sensitivity.csv.
args <- commandArgs(TRUE); DATA_DIR <- args[1]; OUT_DIR <- args[2]
suppressPackageStartupMessages(library(data.table))
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))
rs <- file.path(R.home("bin"), "Rscript")
summ_run <- function(out) {
  G <- fread(file.path(out, "tables", "T4_cv_gof_all.csv")); S <- fread(file.path(out, "tables", "T4_cv_summary.csv"))
  data.table(median_A2_KCGMD = median(G[chosen == TRUE, A2]), share_city_months_KCGMD_lowest_A2 = S[grepl("K-CGMD", method), share_lowest_A2],
             median_A2_gamma = median(G[method == "gamma", A2]), median_A2_lognormal = median(G[method == "lnorm", A2]))
}
main <- fread(file.path(OUT_DIR, "derived_data", "z_cams_daily.csv.gz"))[, .(site, date, z5 = z_kcgmd)]
rows <- list(cbind(sigma_floor_share_of_SD = 0.05, summ_run(OUT_DIR), r_daily_index_vs_5pct = 1, extreme_day_agreement_vs_5pct = 1))
for (fl in c(0.02, 0.10)) {
  out <- file.path(OUT_DIR, "sensitivity", sprintf("width_floor_%02d", round(100 * fl)))
  dir.create(file.path(out, "derived_data"), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(OUT_DIR, "derived_data", "regions_rule_based.csv"), file.path(out, "derived_data"), overwrite = TRUE)
  Sys.setenv(M13_SIGMA_FLOOR = as.character(fl))
  st <- system2(rs, c(shQuote(file.path(here, "02_standardize.R")), shQuote(DATA_DIR), shQuote(out), "cams"))
  Sys.setenv(M13_SIGMA_FLOOR = "0.05"); if (st != 0) stop("02_standardize.R failed for floor ", fl)
  z <- merge(main, fread(file.path(out, "derived_data", "z_cams_daily.csv.gz"))[, .(site, date, zf = z_kcgmd)], by = c("site", "date"))
  rows[[length(rows) + 1]] <- cbind(sigma_floor_share_of_SD = fl, summ_run(out), r_daily_index_vs_5pct = round(cor(z$z5, z$zf), 4),
                                     extreme_day_agreement_vs_5pct = round(mean((z$z5 >= 1.28) == (z$zf >= 1.28)), 4))
}
W <- rbindlist(rows)[order(sigma_floor_share_of_SD)]
fwrite(W, file.path(OUT_DIR, "tables", "T4_width_floor_sensitivity.csv")); print(W)
