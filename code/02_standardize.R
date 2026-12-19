# 02_standardize.R  Outcome index: the group's K-component Gaussian mixture (normalmixEM + pnormmix) followed by stdn(),
# fitted per city and calendar month on daily CAMS EAC4 PM2.5 of the training years 2003-2018, then applied to all days 2003-2025.
# K (1-5) is chosen by cross-validated PP/QQ fit: 4 folds = 4-year blocks of 2003-2018; the held-out days' PIT values
# (probability integral transform, the PP plot) are scored with Anderson-Darling (A2, tail-weighted) and Cramer-von Mises (W2).
# The chosen K-mixture is compared against gamma and lognormal fitted and scored the same way (no percentile index, as agreed).
# Usage: Rscript 02_standardize.R DATA_DIR OUT_DIR [SOURCE]   SOURCE = cams (main) or cnn (NASA MERRA-2 CNN robustness run;
#   CNN places with NASA quality flag below 3 are dropped, as NASA advises).
# Fixes to the group code: (1) BIC uses log(n) of the actual sample and 3K-1 parameters, not log(1032)*8;
# (2) no rollapply(sum): on daily data a 1-day window sum is the value itself, and wider sums would mix days across months.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(mixtools); library(goftest); library(MASS); library(parallel) })
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE]
SRC <- if (length(args) >= 3) args[3] else "cams"; SUF <- if (SRC == "cams") "" else paste0("_", SRC)
cams <- if (SRC == "cams") rd("cams_eac4_daily_places_2003-01_to_2025-12.csv.gz")[n_steps == 8 & site %in% nodes$site, .(site, date = as.IDate(date_pkt), pm = pm2p5)] else
  rd("cnn_pm25_daily_41cities_2000-11_to_2026-07.csv.gz")[qflag >= 3 & n_hours >= 18 & site %in% nodes$site, .(site, date = as.IDate(date), pm = pm25_mean)]
cams <- cams[year(date) >= 2003 & year(date) <= 2025]; nodes <- nodes[site %in% unique(cams$site)]
cams[, `:=`(year = year(date), month = month(date))]
# --- the group's functions (pp-qq-temporal_plots.R), unchanged except vectorisation ---
# Minimum component width (13 Dec 2026): every mixture component must have sigma >= SIGMA_FLOOR x SD of the fitted days (default 5%).
# Without it, EM can shrink one component onto a few near-identical days (the normal-mixture likelihood is unbounded as sigma -> 0;
# Hathaway 1985, Ann. Stat. 13(2); McLachlan and Peel 2000). Fits that break the floor are discarded; up to 6 EM starts, best of the first 3 valid.
# Sensitivity: set the environment variable M13_SIGMA_FLOOR (0.02, 0.05, 0.10).
SIGMA_FLOOR <- as.numeric(Sys.getenv("M13_SIGMA_FLOOR", "0.05"))
pnormmix <- function(x, mixture) { s <- 0; for (j in seq_along(mixture$lambda)) s <- s + mixture$lambda[j] * pnorm(x, mixture$mu[j], mixture$sigma[j]); s }
dnormalmix <- function(x, mixture) { s <- 0; for (j in seq_along(mixture$lambda)) s <- s + mixture$lambda[j] * dnorm(x, mixture$mu[j], mixture$sigma[j]); s }
fit_mix <- function(x, K) {      # best of 3 EM starts; K = 1 is the plain normal
  if (K == 1) return(list(lambda = 1, mu = mean(x), sigma = sd(x), loglik = sum(dnorm(x, mean(x), sd(x), log = TRUE))))
  best <- NULL
  ok <- 0L
  for (r in 1:6) { m <- tryCatch({ mm <- NULL; capture.output(mm <- suppressWarnings(normalmixEM(x, k = K, maxit = 5000, epsilon = 1e-8, verb = FALSE))); mm }, error = function(e) NULL)   # capture.output: keeps the console quiet
    if (!is.null(m) && all(m$sigma >= SIGMA_FLOOR * sd(x))) { ok <- ok + 1L; if (is.null(best) || m$loglik > best$loglik) best <- m }
    if (ok >= 3L) break }
  if (is.null(best)) return(NULL); best[c("lambda", "mu", "sigma", "loglik")] }
bic_mix <- function(m, n) -2 * m$loglik + log(n) * (3 * length(m$lambda) - 1)
fit_gamma <- function(x) { s <- mean(x); e <- tryCatch(fitdistr(x / s, "gamma")$estimate, error = function(e) c(shape = s^2 / var(x), rate = s / var(x) * s)); c(e[1], e[2] / s) }
fit_lnorm <- function(x) c(mean(log(x)), sd(log(x)))
gof <- function(u) { u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
  c(A2 = unname(ad.test(u, "punif")$statistic), W2 = unname(cvm.test(u, "punif")$statistic), tail95 = mean(u > 0.95), tail99 = mean(u > 0.99)) }
one <- function(key) {
  s <- key$site; mo <- key$month; d <- cams[site == s & month == mo]; tr <- d[year %in% TRAIN_YEARS]
  # own random stream per city-month (SEED + 100 x the city's row in the fixed 41-place list + month), so the EM starts of one city-month
  # do not depend on which other cities are in the node list or on the number of cores (added 13 Dec 2026, when Mardan replaced Swat)
  set.seed(SEED + 100L * match(s, PLACES41) + mo, kind = "L'Ecuyer-CMRG")
  fold <- (tr$year - 2003) %/% 4; pit <- list(); for (K in 1:5) pit[[paste0("K", K)]] <- numeric(0)
  pit$gamma <- numeric(0); pit$lnorm <- numeric(0)
  for (f in 0:3) { xtr <- tr$pm[fold != f]; xte <- tr$pm[fold == f]
    for (K in 1:5) { m <- fit_mix(xtr, K); pit[[paste0("K", K)]] <- c(pit[[paste0("K", K)]], if (is.null(m)) rep(NA, length(xte)) else pnormmix(xte, m)) }
    g <- fit_gamma(xtr); pit$gamma <- c(pit$gamma, pgamma(xte, g[1], g[2])); l <- fit_lnorm(xtr); pit$lnorm <- c(pit$lnorm, plnorm(xte, l[1], l[2])) }
  G <- rbindlist(lapply(names(pit), function(k) { u <- pit[[k]]; if (anyNA(u)) return(data.table(method = k, A2 = Inf, W2 = Inf, tail95 = NA, tail99 = NA)); data.table(method = k, t(gof(u))) }))
  Kcv <- as.integer(sub("K", "", G[grepl("^K", method)][order(A2, W2)]$method[1]))
  # final fits on all training days
  x <- tr$pm; n <- length(x); mfin <- NULL; Kfin <- Kcv; while (is.null(mfin)) { mfin <- fit_mix(x, Kfin); if (is.null(mfin)) Kfin <- Kfin - 1L }; bics <- sapply(1:5, function(K) { m <- fit_mix(x, K); if (is.null(m)) Inf else bic_mix(m, n) })
  g <- fit_gamma(x); l <- fit_lnorm(x)
  z <- data.table(site = s, date = d$date, pm = d$pm, z_kcgmd = stdn(pnormmix(d$pm, mfin)), z_gamma = stdn(pgamma(d$pm, g[1], g[2])),
                  z_lnorm = stdn(plnorm(d$pm, l[1], l[2])), z_qnorm_check = qnorm(pmin(pmax(pnormmix(d$pm, mfin), 1e-6), 1 - 1e-6)))
  par <- data.table(site = s, month = mo, K_cv = Kcv, K_final = Kfin, sigma_floor = SIGMA_FLOOR, K_bic = which.min(bics), n_train = n,
                    lambda = paste(round(mfin$lambda, 4), collapse = ";"), mu = paste(round(mfin$mu, 3), collapse = ";"), sigma = paste(round(mfin$sigma, 3), collapse = ";"),
                    gamma_shape = g[1], gamma_rate = g[2], lnorm_meanlog = l[1], lnorm_sdlog = l[2])
  list(gof = cbind(site = s, month = mo, G, K_cv = Kcv), z = z, par = par) }
keys <- CJ(site = nodes$site, month = 1:12)
PLACES41 <- fread(file.path(DATA_DIR, "places_41_with_cells.csv"))$site; stopifnot(all(nodes$site %in% PLACES41))
RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
res <- list(); t_start <- Sys.time(); SITES <- unique(keys$site)   # one city at a time, its 12 months in parallel, with a progress line
for (i in seq_along(SITES)) { kk <- keys[site == SITES[i]]
  res <- c(res, pmap(split(kk, seq_len(nrow(kk))), one, pkgs = c("data.table", "mixtools", "goftest", "MASS")))
  cat(sprintf("  %s (%s): city %d of %d done, %.1f min so far\n", toupper(SRC), SITES[i], i, length(SITES), as.numeric(difftime(Sys.time(), t_start, units = "mins")))); flush.console() }
bad <- sapply(res, inherits, "try-error"); if (any(bad)) stop("failed city-months: ", sum(bad))
GOF <- rbindlist(lapply(res, `[[`, "gof")); Z <- rbindlist(lapply(res, `[[`, "z")); PAR <- rbindlist(lapply(res, `[[`, "par"))
setorder(Z, site, date); fwrite(Z, file.path(DER, paste0("z_", SRC, "_daily.csv.gz"))); fwrite(PAR, file.path(RES, paste0("T4_mixture_parameters", SUF, ".csv")))
GOF[, chosen := method == paste0("K", K_cv)]; fwrite(GOF, file.path(RES, paste0("T4_cv_gof_all", SUF, ".csv")))
cmp <- rbind(GOF[chosen == TRUE][, method := "K-CGMD (K by CV)"], GOF[method %in% c("gamma", "lnorm")])
cmp[method == "gamma", method := "Gamma"][method == "lnorm", method := "Lognormal"]
summ <- cmp[, .(median_A2 = median(A2), median_W2 = median(W2), mean_tail95 = mean(tail95), mean_tail99 = mean(tail99)), by = method]
win <- cmp[, .SD[which.min(A2)], by = .(site, month)][, .(share_lowest_A2 = .N / nrow(keys)), by = method]
summ <- merge(summ, win, by = "method", all.x = TRUE); fwrite(summ, file.path(RES, paste0("T4_cv_summary", SUF, ".csv"))); print(summ)
cat("K chosen by CV:\n"); print(table(PAR$K_cv)); cat("K by corrected BIC:\n"); print(table(PAR$K_bic))
cat("max |stdn - qnorm| =", max(abs(Z$z_kcgmd - Z$z_qnorm_check)), "\n")
