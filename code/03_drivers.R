# 03_drivers.R  Daily driver table for the 32 node cities (Pakistan local days), and their city x calendar-month anomalies.
# Every driver is independent of the CAMS PM2.5 outcome:
#   Weather (ERA5, nearest 0.25 deg cell): mixing height (log), 100 m wind speed, 2 m temperature, relative humidity, rain (log1p).
#   Stagnation day: 100 m wind < 4.0 m/s and rain < 1 mm. The US Air Stagnation Index (Wang and Angell 1999; as cited by Huang et al.
#     2018, ACP 18:7573) uses 10 m wind < 3.2 m/s, no precipitation and 500 hPa wind < 13 m/s; 3.2 m/s at 10 m is about 4.0 m/s at
#     100 m under the 1/10 power law, and Huang et al. 2018 use daily precipitation < 1 mm. The 500 hPa criterion is not available
#     here (stated as a limitation). Stag = length of the current run of stagnation days; a stagnation EVENT is a run of 4 or more
#     days ("4 consecutive days or more ... counted as an air stagnation case", Wang and Angell 1999; retained by Huang et al. 2018).
#   Indian Punjab lags 0-3 days: Singh et al. 2023 (Sci Rep 13:13201) tracked Punjab crop-fire plumes reaching Delhi 1-3 days later.
#   Fires (NASA FIRMS MODIS C6.1 only, never added to VIIRS): local count within 150 km (log1p); upwind fire power = FRP within 1000 km,
#     weighted exp(-d/300 km) and by how directly the city's 100 m wind blows from the fire (cosine, 0 if downwind) (log1p);
#     Indian Punjab + Haryana fire count (state polygons, Natural Earth) at lags 0-3 days (log1p).
#   Dust: MERRA-2 dust PM2.5 at the city's MERRA-2 cell (log). Only the dust COMPONENT is used, as a driver; raw MERRA-2 PM2.5 is never used.
# Anomaly = (value - training mean) / training SD per city x calendar month, training years 2003-2018 only.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(sf) }); sf_use_s2(FALSE)
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE]
met <- rd("pakistan_41city_daily_era5_firms_2000-11_to_2026-08.csv.gz")[site %in% nodes$site]
met[, date := as.IDate(date)]; setorder(met, site, date)
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; 2 * 6371 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }
brg <- function(la1, lo1, la2, lo2) { r <- pi / 180; atan2(sin((lo2 - lo1) * r) * cos(la2 * r), cos(la1 * r) * sin(la2 * r) - sin(la1 * r) * cos(la2 * r) * cos((lo2 - lo1) * r)) }
f <- rd("firms_pk_daily_025deg.csv.gz")[source == "MODIS"]; f[, date := as.IDate(date_pkt)]
# Indian Punjab + Haryana
st <- st_as_sf(rnaturalearthdata::states50); st <- st[st$admin == "India" & st$name %in% c("Punjab", "Haryana"), ]; st_crs(st) <- NA
cells <- unique(f[, .(lat, lon)]); cp <- st_as_sf(cells, coords = c("lon", "lat")); st_crs(cp) <- NA
cells[, india := lengths(st_intersects(cp, st)) > 0]
f <- merge(f, cells, by = c("lat", "lon"))
ind <- f[india == TRUE, .(fires_india = sum(n_fires)), by = date]
cat("Indian Punjab+Haryana MODIS cells:", sum(cells$india), "\n")
out <- list()
for (s in nodes$site) {
  g <- met[site == s]; la <- g$lat[1]; lo <- g$lon[1]
  d <- hav(la, lo, f$lat, f$lon); ok <- d <= 1000 & d > 0
  sub <- data.table(date = f$date[ok], b = brg(la, lo, f$lat[ok], f$lon[ok]), w = f$frp_sum[ok] * exp(-d[ok] / 300))
  sub <- merge(sub, g[, .(date, wd = wd100_deg_from * pi / 180)], by = "date")
  up <- sub[, .(frp_upwind = sum(w * pmax(0, cos(b - wd)))), by = date]
  g <- merge(g, up, by = "date", all.x = TRUE); g[is.na(frp_upwind), frp_upwind := 0]
  g <- merge(g, ind, by = "date", all.x = TRUE); g[is.na(fires_india), fires_india := 0]
  setorder(g, date); full <- c(TRUE, diff(g$date) == 1)
  for (k in 1:3) g[, paste0("fires_india_l", k) := shift(fires_india, k)]
  g[, stag_day := as.integer(ws100_ms < 4.0 & !is.na(tp_mm) & tp_mm < 1)]
  rl <- integer(nrow(g)); for (i in seq_len(nrow(g))) rl[i] <- if (g$stag_day[i] == 1L) (if (i > 1 && full[i]) rl[i - 1] else 0L) + 1L else 0L
  g[, stag_run := rl]
  out[[s]] <- g }
D <- rbindlist(out, fill = TRUE)
# MERRA-2 file of 12 Dec 2026 (1980-01 to 2026-10): fills 4-30 Nov 2024, which the earlier 2000-11 file lacked; dust25 is identical on all
# other days (only OC in total PM2.5 changed, not used here). Filtered to the study window from 1 Nov 2000.
m2 <- rd("merra2_pm25_daily_places_1980-01_to_2026-10.csv.gz")[site %in% nodes$site & as.IDate(date_pkt) >= as.IDate("2000-11-01"), .(site, date = as.IDate(date_pkt), dust25)]
D <- merge(D, m2, by = c("site", "date"), all.x = TRUE)
D[, `:=`(year = year(date), month = month(date))]
raw <- D[, .(site, date, year, month, BLH = log(blh_m), Wind = ws100_ms, Temp = t2m_c, RH = rh_pct, Rain = log1p(tp_mm), Stag = log1p(stag_run),
             FireLocal = log1p(modis_n_150km), FireUpwind = log1p(frp_upwind), FireIndia_l0 = log1p(fires_india), FireIndia_l1 = log1p(fires_india_l1),
             FireIndia_l2 = log1p(fires_india_l2), FireIndia_l3 = log1p(fires_india_l3), Dust = log(pmax(dust25, 0.01)),
             stag_day, stag_run, frp_upwind, fires_india, modis_n_150km, dust25)]
fwrite(raw, file.path(DER, "drivers_daily_raw.csv.gz"))
DRV <- c("BLH", "Wind", "Temp", "RH", "Rain", "Stag", "FireLocal", "FireUpwind", "FireIndia_l0", "FireIndia_l1", "FireIndia_l2", "FireIndia_l3", "Dust")
A <- copy(raw[, c("site", "date", "year", "month", DRV), with = FALSE])
for (v in DRV) { stt <- A[year %in% TRAIN_YEARS, .(mu = mean(get(v), na.rm = TRUE), sdv = sd(get(v), na.rm = TRUE)), by = .(site, month)]
  A <- merge(A, stt, by = c("site", "month")); A[, (v) := fifelse(sdv > 0, (get(v) - mu) / sdv, 0)]; A[, c("mu", "sdv") := NULL] }
setorder(A, site, date); fwrite(A, file.path(DER, "drivers_daily_anomalies.csv.gz"))
cat("rows:", nrow(A), " stagnation days share:", round(mean(raw$stag_day, na.rm = TRUE), 3), " 4+ day runs share of days:", round(mean(raw$stag_run >= 4, na.rm = TRUE), 3), "\n")
print(raw[month %in% c(11, 12, 1), .(stag = mean(stag_day, na.rm = TRUE), up = mean(frp_upwind), ind = mean(fires_india)), by = site][order(-stag)][1:8])
