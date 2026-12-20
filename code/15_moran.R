# 15_moran.R  Spatial autocorrelation of the daily PM2.5 index (SPM2.5I) and of the Gaussian Bayesian network residuals
#   (added 20 Dec 2026, suggested by Prof. Jialiang Li). For every winter and summer day with all 32 node cities present,
#   the cross-section of 32 values is tested with Global Moran's I (main) and Geary's C (check). Getis-Ord General G needs
#   non-negative values (and binary weights), so it is applied to the extreme-day indicator (index >= 1.28) and to the indicator of a positive
#   residual above one residual SD (days the network under-predicts strongly). Weights: k = 4 nearest neighbours (great-circle
#   distance), symmetrised, row-standardised; k = 6 and inverse distance (< 500 km) as checks.
#   Residuals come from 14_loco.R (main regional networks, trained 2003-2018, applied to all days 2003-2025).
# Usage: Rscript 15_moran.R DATA_DIR OUT_DIR      Outputs: tables/T7_moran_summary.csv, tables/T7_moran_daily.csv.gz
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages(library(spdep))
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE][order(site)]
R <- fread(file.path(DER, "gbn_residuals_daily.csv.gz")); R[, date := as.IDate(date)]
R[, rsd := sd(resid), by = .(region, season)]
crd <- cbind(nodes$lon, nodes$lat)
mk_w <- list(
  knn4 = nb2listw(make.sym.nb(knn2nb(knearneigh(crd, k = 4, longlat = TRUE))), style = "W"),
  knn6 = nb2listw(make.sym.nb(knn2nb(knearneigh(crd, k = 6, longlat = TRUE))), style = "W"),
  idw500 = local({ nb <- dnearneigh(crd, 0, 500, longlat = TRUE); dl <- nbdists(nb, crd, longlat = TRUE)
    nb2listw(nb, glist = lapply(dl, function(x) 1 / x), style = "W", zero.policy = TRUE) }))
full <- R[, .N, by = date][N == nrow(nodes), date]
X <- R[date %in% full]; setorder(X, date, site); stopifnot(all(X[, identical(site, nodes$site), by = date]$V1))
one_day <- function(v, w, what) {
  if (what == "G") { if (sum(v) < 2 || sum(v) > length(v) - 2) return(c(stat = NA_real_, p = NA_real_))
    t <- globalG.test(v, nb2listw(w$neighbours, style = "B", zero.policy = TRUE), alternative = "greater", zero.policy = TRUE)
    return(c(stat = as.numeric(t$estimate[1]), p = as.numeric(t$p.value))) }
  if (sd(v) == 0) return(c(stat = NA_real_, p = NA_real_))
  t <- if (what == "I") moran.test(v, w, randomisation = TRUE, alternative = "greater", zero.policy = TRUE)
       else geary.test(v, w, randomisation = TRUE, alternative = "greater", zero.policy = TRUE)
  c(stat = as.numeric(t$estimate[1]), p = as.numeric(t$p.value)) }
jobs <- CJ(wname = names(mk_w), var = c("index", "residual"), stat = c("I", "C", "G"))
daily <- rbindlist(pmap(seq_len(nrow(jobs)), function(j) { jb <- jobs[j]; w <- mk_w[[jb$wname]]
  X[, { v <- if (jb$var == "index") PM else resid
        if (jb$stat == "G") v <- as.numeric(if (jb$var == "index") v >= 1.28 else v > rsd)
        o <- one_day(v, w, jb$stat); .(value = o[["stat"]], p = o[["p"]]) }, by = .(date, season, sy)][, `:=`(weights = jb$wname, variable = jb$var, statistic = jb$stat)] },
  pkgs = c("data.table", "spdep")))
daily[, period := fifelse(sy %in% TRAIN_YEARS, "training 2003-2018", "test 2019-2025")]
sumf <- function(D) D[!is.na(value), .(n_days = .N, median = median(value), q25 = quantile(value, 0.25), q75 = quantile(value, 0.75),
                                       share_sig05 = mean(p < 0.05)), by = .(weights, statistic, variable, season)]
S <- rbind(sumf(daily)[, period := "all"], sumf(daily[period == "test 2019-2025"])[, period := "test 2019-2025"])
setorder(S, weights, statistic, variable, season, period)
fwrite(S, file.path(RES, "T7_moran_summary.csv")); fwrite(daily, file.path(RES, "T7_moran_daily.csv.gz"))
cat("Days with all", nrow(nodes), "cities:", length(full), "\n"); print(S[weights == "knn4"], digits = 3)
