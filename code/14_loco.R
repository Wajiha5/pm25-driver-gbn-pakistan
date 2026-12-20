# 14_loco.R  Spatial leave-one-city-out (LOCO) validation of the regional Gaussian Bayesian networks (added 20 Dec 2026,
#   suggested by Prof. Jialiang Li). For each region type, season and city c: the network structure (BiDAG MAP, same settings
#   as 04_bn.R) and its Gaussian conditional for PM2.5 are learned from the OTHER cities of the region in the training
#   season-years (2003-2018), then used to predict P(extreme day, z >= 1.28) for city c in the test years (2019-2025).
#   City c is therefore unseen in both space and time. The baseline is the same as in 04_bn.R (training share of extreme
#   days for city c by calendar month), so the LOCO Brier skill score (BSS) is directly comparable to the main BSS.
#   The main (all-city) network is refitted here as well, to give per-city BSS for the same days, and its daily residuals
#   (PM2.5 index minus the network's conditional mean, all years) are saved for the spatial autocorrelation check (15_moran.R).
# Usage: Rscript 14_loco.R DATA_DIR OUT_DIR
# Outputs: tables/T6_loco_by_region.csv, tables/T6_loco_by_city.csv, derived_data/gbn_residuals_daily.csv.gz
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_bnfuns.R"))
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE, .(site, region)]
d <- build_panel(file.path(DER, "z_cams_daily.csv.gz"), "z_kcgmd", nodes$site); d <- merge(d, nodes, by = "site")
V <- c("PM", "Lag", DRV)
RNGkind("L'Ecuyer-CMRG")
cond_mean <- function(tr, nd, pa) if (length(pa)) predict(lm(reformulate(pa, "PM"), data = tr), nd) else rep(mean(tr$PM), nrow(nd))
tasks <- list()
for (r in intersect(REGION_LEVELS, unique(d$region))) for (s in c("winter", "summer")) {
  cs <- sort(unique(d[region == r & season == s]$site))
  tasks[[length(tasks) + 1]] <- list(r = r, s = s, c = NA_character_)            # main network (all cities)
  for (cc in cs) tasks[[length(tasks) + 1]] <- list(r = r, s = s, c = cc) }       # one task per held-out city
out <- pmap(tasks, function(k) {
  g <- d[region == k$r & season == k$s]; tr_all <- g[sy %in% TRAIN_YEARS]
  tr <- if (is.na(k$c)) tr_all else tr_all[site != k$c]
  set.seed(SEED); bd <- bidag_fit(as.matrix(tr[, ..V])); pa <- pm_parents(bd$dag)
  te <- g[sy %in% TEST_YEARS & year <= 2025]; if (!is.na(k$c)) te <- te[site == k$c]
  clim <- tr_all[, .(p0 = mean(PM >= THR)), by = .(site, month)]                    # baseline uses the city's own training share
  p0 <- merge(te[, .(site, month)], clim, by = c("site", "month"), all.x = TRUE, sort = FALSE)$p0
  res <- data.table(site = te$site, date = te$date, region = k$r, season = k$s, y = as.numeric(te$PM >= THR), p0 = p0,
                    p = p_ext(tr, te, pa), loco = !is.na(k$c))
  resid <- if (is.na(k$c)) g[, .(site, date, region, season, sy, PM, resid = PM - cond_mean(tr, g, pa))] else NULL
  list(pred = res, resid = resid, parents = data.table(region = k$r, season = k$s, held_out = k$c, parents = paste(pa, collapse = ";"))) },
  pkgs = c("data.table", "BiDAG", "bnlearn"))
P <- rbindlist(lapply(out, `[[`, "pred")); PA <- rbindlist(lapply(out, `[[`, "parents"))
bss <- function(p, p0, y) 1 - brier(p, y) / brier(p0, y)
REG <- P[, .(bss = bss(p, p0, y), n_test = .N), by = .(region, season, loco)]
REG <- dcast(REG, region + season ~ loco, value.var = c("bss", "n_test")); setnames(REG, c("region", "season", "bss_main", "bss_loco", "n_test_main", "n_test_loco"))
REG[, bss_drop := bss_main - bss_loco]
CITY <- P[, .(bss = bss(p, p0, y)), by = .(region, season, site, loco)]
CITY <- dcast(CITY, region + season + site ~ loco, value.var = "bss"); setnames(CITY, c("region", "season", "site", "bss_main", "bss_loco"))
CITY <- merge(CITY, PA[!is.na(held_out), .(region, season, site = held_out, parents_loco = parents)], by = c("region", "season", "site"))
fwrite(REG, file.path(RES, "T6_loco_by_region.csv")); fwrite(CITY, file.path(RES, "T6_loco_by_city.csv"))
fwrite(PA, file.path(RES, "T6_loco_parents.csv"))
fwrite(rbindlist(lapply(out, `[[`, "resid")), file.path(DER, "gbn_residuals_daily.csv.gz"))
cat("\nLOCO BSS by region type and season (main = all cities in training):\n"); print(REG, digits = 3)
cat("\nCities with LOCO BSS below 0.10:\n"); print(CITY[bss_loco < 0.10], digits = 3)
