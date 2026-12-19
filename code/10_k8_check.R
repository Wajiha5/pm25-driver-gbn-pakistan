# 10_k8_check.R  Sensitivity check (about 50 min on 4 cores): K up to 8 vs the cap of 5. Usage: Rscript 10_k8_check.R DATA_DIR OUT_DIR
# Sensitivity: does allowing K = 6-8 improve held-out fit over K <= 5? Same 4-fold, 4-year block CV as 02_standardize.R
args <- commandArgs(TRUE); DATA_DIR <- args[1]; OUT <- args[2]
suppressPackageStartupMessages({ library(data.table); library(mixtools); library(goftest); library(parallel) })
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_setup.R"))   # for pmap()
nodes <- fread(file.path(OUT, "derived_data", "regions_rule_based.csv"))[kept_as_node == TRUE]
cams <- fread(file.path(DATA_DIR, "cams_eac4_daily_places_2003-01_to_2025-12.csv.gz"))[n_steps == 8 & site %in% nodes$site, .(site, date = as.IDate(date_pkt), pm = pm2p5)]
cams[, `:=`(year = year(date), month = month(date))]
# Minimum component width (13 Dec 2026): every mixture component must have sigma >= SIGMA_FLOOR x SD of the fitted days (default 5%).
# Without it, EM can shrink one component onto a few near-identical days (the normal-mixture likelihood is unbounded as sigma -> 0;
# Hathaway 1985, Ann. Stat. 13(2); McLachlan and Peel 2000). Fits that break the floor are discarded; up to 6 EM starts, best of the first 3 valid.
# Sensitivity: set the environment variable M13_SIGMA_FLOOR (0.02, 0.05, 0.10).
SIGMA_FLOOR <- as.numeric(Sys.getenv("M13_SIGMA_FLOOR", "0.05"))
pnormmix <- function(x, m) { s <- 0; for (j in seq_along(m$lambda)) s <- s + m$lambda[j] * pnorm(x, m$mu[j], m$sigma[j]); s }
fit_mix <- function(x, K) {
  if (K == 1) return(list(lambda = 1, mu = mean(x), sigma = sd(x), loglik = 0))
  best <- NULL
  ok <- 0L
  for (r in 1:6) { m <- tryCatch({ mm <- NULL; capture.output(mm <- suppressWarnings(normalmixEM(x, k = K, maxit = 5000, epsilon = 1e-8, verb = FALSE))); mm }, error = function(e) NULL)   # capture.output: keeps the console quiet
    if (!is.null(m) && all(m$sigma >= SIGMA_FLOOR * sd(x))) { ok <- ok + 1L; if (is.null(best) || m$loglik > best$loglik) best <- m }
    if (ok >= 3L) break }
  if (is.null(best)) NULL else best[c("lambda", "mu", "sigma", "loglik")] }
A2 <- function(u) { u <- pmin(pmax(u, 1e-6), 1 - 1e-6); unname(ad.test(u, "punif")$statistic) }
W2 <- function(u) { u <- pmin(pmax(u, 1e-6), 1 - 1e-6); unname(cvm.test(u, "punif")$statistic) }
one <- function(s, mo) { set.seed(20261129 + 100L * match(s, PLACES41) + mo, kind = "L'Ecuyer-CMRG")   # same per-city-month seed rule as 02_standardize.R
  tr <- cams[site == s & month == mo & year >= 2003 & year <= 2018]; fold <- (tr$year - 2003) %/% 4
  pit <- lapply(1:8, function(K) numeric(0))
  for (f in 0:3) { xtr <- tr$pm[fold != f]; xte <- tr$pm[fold == f]
    for (K in 1:8) { m <- fit_mix(xtr, K); pit[[K]] <- c(pit[[K]], if (is.null(m)) rep(NA, length(xte)) else pnormmix(xte, m)) } }
  data.table(site = s, month = mo, K = 1:8, A2 = sapply(pit, function(u) if (anyNA(u)) Inf else A2(u)), W2 = sapply(pit, function(u) if (anyNA(u)) Inf else W2(u))) }
PLACES41 <- fread(file.path(DATA_DIR, "places_41_with_cells.csv"))$site
keys <- CJ(site = nodes$site, month = 1:12); RNGkind("L'Ecuyer-CMRG"); set.seed(20261129)
R <- list(); t_start <- Sys.time(); SITES <- unique(keys$site)   # one city at a time, its 12 months in parallel, with a progress line
for (i in seq_along(SITES)) { R <- c(R, pmap(lapply(1:12, function(mo) list(s = SITES[i], mo = mo)), function(a) one(a$s, a$mo), pkgs = c("data.table", "mixtools", "goftest"), cores = 4))
  cat(sprintf("  K up to 8 (%s): city %d of %d done, %.1f min so far\n", SITES[i], i, length(SITES), as.numeric(difftime(Sys.time(), t_start, units = "mins")))); flush.console() }
R <- rbindlist(R)
fwrite(R, file.path(OUT, "tables", "T4_K8_sensitivity_cv.csv"))
b5 <- R[K <= 5][order(A2, W2), .SD[1], by = .(site, month)]; b8 <- R[order(A2, W2), .SD[1], by = .(site, month)]
m <- merge(b5, b8, by = c("site", "month"), suffixes = c("_5", "_8"))
cat("K chosen with cap 8:\n"); print(table(m$K_8))
cat("median A2 cap5", median(m$A2_5), " cap8", median(m$A2_8), "\n")
cat("median W2 cap5", median(m$W2_5), " cap8", median(m$W2_8), "\n")
cat("share city-months where K>5 chosen:", mean(m$K_8 > 5), "\n")
cat("share where K>5 lowers A2 by >0.1:", mean(m$A2_5 - m$A2_8 > 0.1), "\n")
cat("share where A2 cap5 < 0.75 (fit adequate at 5% level approx 2.49 crit; 0.75 ~ 50%):", mean(m$A2_5 < 2.49), "\n")
