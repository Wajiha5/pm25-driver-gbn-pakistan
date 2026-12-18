# 06_events.R  Duration, magnitude and severity of PM2.5 extreme events (a clean version of the event metrics in Khan et al. 2026,
# Urban Climate 65:102726), on the daily CAMS index z (K-mixture + stdn per city x calendar month, fitted on 2003-2018).
#   Event: 3 or more consecutive days with z >= +1 (a missing day breaks the run).
#   Duration D = number of days; Magnitude M = mean z over the event days (how unusual each day is, in SD units);
#   Severity S = sum of z over the event days = D x M (the accumulated anomaly load; run theory, Yevjevich 1967).
#   Compound events: 3+ consecutive days that are extreme AND inside a stagnation event (a run of 4+ stagnation days);
#   and, in addition, fire-active (upwind fire power above the city's training 90th percentile for that calendar month, and > 0).
# Trends: per city and per region type, annual totals 2003-2025, Sen's slope with the Mann-Kendall test (trend package);
#   Pettitt change-point test on the region-mean annual event days, because the pilot found an upward CAMS shift after 2015.
# Periods: 2003-2010, 2011-2018 (training years) and 2019-2025 (held-out years).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages(library(trend))
# Usage: Rscript 06_events.R DATA_DIR OUT_DIR [SOURCE]   SOURCE = cams (main) or cnn (robustness)
SRC <- if (length(args) >= 3) args[3] else "cams"; SUF <- if (SRC == "cams") "" else paste0("_", SRC)
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE, .(site, region)]
z <- fread(file.path(DER, paste0("z_", SRC, "_daily.csv.gz")))[, .(site, date = as.IDate(date), pm, z = z_kcgmd)]
raw <- fread(file.path(DER, "drivers_daily_raw.csv.gz"))[, .(site, date = as.IDate(date), stag_day, stag_run, frp_upwind)]
d <- merge(z, raw, by = c("site", "date"), all.x = TRUE); setorder(d, site, date)
d[, `:=`(year = year(date), month = month(date))]
p90 <- d[year %in% TRAIN_YEARS, .(q90 = quantile(frp_upwind, 0.9, na.rm = TRUE)), by = .(site, month)]
d <- merge(d, p90, by = c("site", "month")); setorder(d, site, date)
runs <- function(flag, date) { brk <- c(TRUE, diff(date) != 1 | diff(flag) != 0); id <- cumsum(brk); len <- ave(flag, id, FUN = length); list(id = id, len = len) }
d[, c("sid", "slen") := runs(stag_day %in% 1L, date), by = site]; d[, stag_event := stag_day %in% 1L & slen >= 4]
d[, fire_active := frp_upwind > q90 & frp_upwind > 0]
ev_from <- function(flag, tag) { d[, flg := flag]; d[, c("rid", "rlen") := runs(flg, date), by = site]
  e <- d[flg & rlen >= 3, .(start = min(date), end = max(date), duration = .N, magnitude = mean(z), peak = max(z), severity = sum(z), pm_mean = mean(pm),
                             stag_share = mean(stag_event), fire_share = mean(fire_active)), by = .(site, rid)]
  e[, `:=`(type = tag, year = year(start), month = month(start))]; e[, rid := NULL]; e }
E <- rbind(ev_from(d$z >= 1, "extreme"), ev_from(d$z >= 1 & d$stag_event, "extreme+stagnation"), ev_from(d$z >= 1 & d$stag_event & d$fire_active, "extreme+stagnation+fire"))
E <- merge(E, nodes, by = "site"); E[, season := fcase(month %in% WINTER, "winter", month %in% SUMMER, "summer", default = "other")]
fwrite(E, file.path(RES, paste0("E1_event_list", SUF, ".csv")))
# annual series per city (zeros for years without events)
grid <- CJ(site = unique(z$site), year = 2003:2025, type = unique(E$type))
A <- E[, .(n_events = .N, event_days = sum(duration), severity = sum(severity), magnitude = mean(magnitude)), by = .(site, year, type)]
A <- merge(grid, A, by = c("site", "year", "type"), all.x = TRUE); for (v in c("n_events", "event_days", "severity")) A[is.na(get(v)), (v) := 0]
A <- merge(A, nodes, by = "site"); fwrite(A, file.path(RES, paste0("E2_annual_by_city", SUF, ".csv")))
A[, period := fcase(year <= 2010, "2003-2010", year <= 2018, "2011-2018", default = "2019-2025")]
P <- A[, .(events_per_year = mean(n_events), event_days_per_year = mean(event_days), mean_duration = sum(event_days) / pmax(sum(n_events), 1),
           mean_magnitude = mean(magnitude, na.rm = TRUE), severity_per_year = mean(severity)), by = .(type, region, period)]
setorder(P, type, region, period); fwrite(P, file.path(RES, paste0("E3_period_summary", SUF, ".csv")))
ss <- function(x) { if (sd(x) == 0) return(list(sen = 0, p_mk = 1)); list(sen = unname(sens.slope(x)$estimates), p_mk = mk.test(x)$p.value) }
TC <- A[, c(list(n = .N), setNames(ss(event_days), c("sen_days", "p_days")), setNames(ss(severity), c("sen_sev", "p_sev")), setNames(ss(n_events), c("sen_n", "p_n"))),
        by = .(type, region, site)]
fwrite(TC, file.path(RES, paste0("E4_trends_by_city", SUF, ".csv")))
R <- A[, .(event_days = mean(event_days), severity = mean(severity), n_events = mean(n_events)), by = .(type, region, year)]
TR <- R[, { a <- ss(event_days); b <- ss(severity); pt <- pettitt.test(event_days)
  .(sen_days = a$sen, p_days = a$p_mk, sen_sev = b$sen, p_sev = b$p_mk, pettitt_year = year[pt$estimate[1]], pettitt_p = pt$p.value) }, by = .(type, region)]
fwrite(TR, file.path(RES, paste0("E5_trends_by_region", SUF, ".csv"))); fwrite(R, file.path(RES, paste0("E6_annual_by_region", SUF, ".csv")))
print(P[type == "extreme"]); print(TR)
