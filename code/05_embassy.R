# 05_embassy.R  Ground check: the same BN on US Embassy/consulate ground PM2.5 and on CAMS, same winter days (Nov-Feb, 2019-2025),
# in the only 4 Pakistani cities with an embassy monitor (Lahore, Islamabad, Karachi, Peshawar). No other open reference-grade
# daily series exists for 2019-2025, so 4 cities is the full set, not a choice.
# Both series are standardised the same way, on the same days: per city x calendar month, the group's K-mixture + stdn(), K (1-3) by
# leave-one-year-out PIT Anderson-Darling. Spike rule (as in the pilot): drop a ground day whose log PM2.5 is more than 5 MAD from its
# city-month median. BN: bnlearn block bootstrap (14-day blocks, 200 refits) and BiDAG edge probabilities. T3 passes if the main
# winter driver (highest link probability, yesterday excluded) is the same for ground and CAMS in 2 or more of the 4 cities.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_bnfuns.R"))
suppressPackageStartupMessages({ library(mixtools); library(goftest) })
EMB <- c("Lahore", "Islamabad", "Karachi", "Peshawar")
gr <- rd("us_embassy_pm25_daily_2016_2026.csv")[site %in% EMB, .(site, date = as.IDate(date), pm = pm25_mean)]
gr[, month := month(date)]; gr[, lp := log(pmax(pm, 1))]
gr[, dev := abs(lp - median(lp)) / mad(lp), by = .(site, month)]; nspike <- gr[dev > 5, .N]; gr <- gr[dev <= 5 & pm > 0]
cams <- rd("cams_eac4_daily_places_2003-01_to_2025-12.csv.gz")[n_steps == 8 & site %in% EMB, .(site, date = as.IDate(date_pkt), pm_cams = pm2p5)]
both <- merge(gr[, .(site, date, pm_ground = pm)], cams, by = c("site", "date"))
both[, `:=`(year = year(date), month = month(date))]; both <- both[year <= 2025]
pnormmix <- function(x, m) { s <- 0; for (j in seq_along(m$lambda)) s <- s + m$lambda[j] * pnorm(x, m$mu[j], m$sigma[j]); s }
fit_mix <- function(x, K) { if (K == 1) return(list(lambda = 1, mu = mean(x), sigma = sd(x)))
  best <- NULL; for (r in 1:3) { m <- tryCatch(suppressWarnings(normalmixEM(x, k = K, maxit = 5000, epsilon = 1e-8, verb = FALSE)), error = function(e) NULL)
    if (!is.null(m) && all(m$sigma > 1e-3 * sd(x)) && (is.null(best) || m$loglik > best$loglik)) best <- m }; best }
stdz <- function(x, yr) { A <- sapply(1:3, function(K) { u <- unlist(lapply(unique(yr), function(y) { m <- fit_mix(x[yr != y], K); if (is.null(m)) NA else pnormmix(x[yr == y], m) }))
    if (anyNA(u)) Inf else ad.test(pmin(pmax(u, 1e-6), 1 - 1e-6), "punif")$statistic }); K <- which.min(A); m <- fit_mix(x, K); stdn(pnormmix(x, m)) }
invisible(capture.output({ both[, z_ground := stdz(pm_ground, year), by = .(site, month)]; both[, z_cams := stdz(pm_cams, year), by = .(site, month)] }))
fwrite(both, file.path(DER, "z_embassy_ground_and_cams_same_days.csv.gz"))
a <- fread(file.path(DER, "drivers_daily_anomalies.csv.gz")); a[, date := as.IDate(date)]
raw <- fread(file.path(DER, "drivers_daily_raw.csv.gz")); raw[, date := as.IDate(date)]
V <- c("PM", "Lag", DRV); out <- list(); sens <- list()
RNGkind("L'Ecuyer-CMRG")
for (src in c("ground", "cams")) for (s in EMB) {
  z <- both[site == s, .(site, date, PM = get(paste0("z_", src)))]; setorder(z, date)
  z[, Lag := fifelse(c(NA, diff(date)) == 1, shift(PM), NA_real_)]
  d <- na.omit(merge(z, a, by = c("site", "date"))[month %in% WINTER], cols = V)
  blk <- as.integer(d$date - as.IDate("2019-01-01")) %/% 14
  bb <- boot_bn(d, V, blk, B); set.seed(SEED); bd <- bidag_fit(as.matrix(d[, ..V]))
  out[[length(out) + 1]] <- data.table(source = src, site = s, n_days = nrow(d), driver = names(bb$lp), p_bnlearn_boot = bb$lp, p_bidag = bd$ep[names(bb$lp), "PM"],
                                       total_effect = bb$te, lo95 = bb$lo, hi95 = bb$hi)
  rr <- merge(both[site == s & month %in% WINTER], raw[site == s], by = c("site", "date"))
  sens[[length(sens) + 1]] <- data.table(source = src, site = s, spearman_blh = cor(rr[[paste0("pm_", src)]], rr$BLH, method = "spearman", use = "complete"),
                                         spearman_wind = cor(rr[[paste0("pm_", src)]], rr$Wind, method = "spearman", use = "complete"),
                                         spearman_stag = cor(rr[[paste0("pm_", src)]], rr$stag_run, method = "spearman", use = "complete"))
  cat(src, s, nrow(d), "top:", paste(head(names(sort(-bb$lp[DRV])), 3), round(head(sort(bb$lp[DRV], decreasing = TRUE), 3), 2), collapse = " "), "\n") }
O <- rbindlist(out); fwrite(O, file.path(RES, "T3_embassy_links.csv")); S <- rbindlist(sens); fwrite(S, file.path(RES, "T3_embassy_sensitivity.csv"))
main <- O[driver != "Lag", .SD[which.max(p_bnlearn_boot)], by = .(source, site)][, .(source, site, main_driver = driver, p = p_bnlearn_boot)]
cmp <- dcast(main, site ~ source, value.var = c("main_driver", "p")); cmp[, same := main_driver_ground == main_driver_cams]
# agreement over all drivers: correlation of the 13 driver link probabilities, ground vs CAMS
ag <- dcast(O[driver != "Lag"], site + driver ~ source, value.var = "p_bnlearn_boot")[, .(r_linkprob = cor(ground, cams)), by = site]
cmp <- merge(cmp, ag, by = "site"); fwrite(cmp, file.path(RES, "T3_rule.csv"))
cat("spikes removed:", nspike, "\nT3: same main winter driver in", sum(cmp$same), "of 4 cities\n"); print(cmp); print(S)
