# 00_bnfuns.R  Shared BN helpers for 04_bn.R and 05_embassy.R (sourced after 00_setup.R).
suppressPackageStartupMessages({ library(BiDAG); library(bnlearn); library(xgboost); library(parallel) })
B <- 200; THR <- 1.28
WEATHER <- c("BLH", "Wind", "Temp", "RH", "Rain", "Stag"); FIRE <- c("FireLocal", "FireUpwind", paste0("FireIndia_l", 0:3))
DRV <- c(WEATHER, FIRE, "Dust")
build_panel <- function(zfile, zcol, sites) {
  z <- fread(zfile)[site %in% sites, c("site", "date", zcol), with = FALSE]; setnames(z, zcol, "PM"); z[, date := as.IDate(date)]
  setorder(z, site, date); z[, Lag := fifelse(c(NA, diff(date)) == 1, shift(PM), NA_real_), by = site]
  a <- fread(file.path(DER, "drivers_daily_anomalies.csv.gz")); a[, date := as.IDate(date)]
  d <- merge(z, a, by = c("site", "date"))
  d[, season := fcase(month %in% WINTER, "winter", month %in% SUMMER, "summer", default = "other")]
  d[, sy := fifelse(month <= 2, year - 1L, year)]
  na.omit(d[season != "other"], cols = c("PM", "Lag", DRV)) }
blacklist_df <- function(V) { bl <- expand.grid(from = V, to = V, stringsAsFactors = FALSE); bl <- bl[bl$from != bl$to, ]
  idx <- function(x) suppressWarnings(as.integer(sub("FireIndia_l", "", x)))
  keep <- with(bl, from == "PM" | to == "Lag" | (from == "Lag" & to != "PM") | (from %in% c(FIRE, "Dust") & to %in% WEATHER) |
    (from %in% FIRE & to == "Dust") | (from == "Dust" & to %in% FIRE) |
    (grepl("FireIndia", from) & grepl("FireIndia", to) & idx(from) < idx(to)))
  bl[keep, ] }
bl_matrix <- function(V) { M <- matrix(0, length(V), length(V), dimnames = list(V, V)); b <- blacklist_df(V); M[cbind(b$from, b$to)] <- 1; M }
bidag_fit <- function(X) { V <- colnames(X); sp <- scoreparameters("bge", as.data.frame(X))
  fit <- learnBN(sp, algorithm = "orderIter", blacklist = bl_matrix(V), scoreout = TRUE, verbose = FALSE)
  smp <- sampleBN(sp, algorithm = "partition", scoretable = getSpace(fit), verbose = FALSE)
  ep <- as.matrix(edgep(smp, pdag = FALSE)); dimnames(ep) <- list(V, V)
  dag <- as.matrix(fit$DAG); dimnames(dag) <- list(V, V); list(dag = dag, ep = ep) }
pm_parents <- function(dag) rownames(dag)[dag[, "PM"] == 1]
p_ext <- function(tr, te, pa) { if (length(pa)) { f <- lm(reformulate(pa, "PM"), data = tr); mu <- predict(f, te); s <- sigma(f) } else { mu <- rep(mean(tr$PM), nrow(te)); s <- sd(tr$PM) }
  1 - pnorm((THR - mu) / s) }
r2_test <- function(tr, te, pa) { if (!length(pa)) return(0); f <- lm(reformulate(pa, "PM"), data = tr); 1 - mean((te$PM - predict(f, te))^2) / var(te$PM) }
total_effects <- function(fitted, V) { Bm <- matrix(0, length(V), length(V), dimnames = list(V, V))   # Bm[i, j] = direct effect of i on j
  for (v in V) { cf <- coef(fitted[[v]]); cf <- cf[names(cf) != "(Intercept)"]; if (length(cf)) Bm[names(cf), v] <- cf }
  Tm <- solve(diag(length(V)) - t(Bm)); Tm["PM", ] }                                                     # total effect of each node on PM
brier <- function(p, y) mean((p - y)^2)
xgb_p <- function(tr, te, X) { set.seed(SEED); dtr <- xgb.DMatrix(as.matrix(tr[, ..X]), label = as.numeric(tr$PM >= THR))
  m <- xgb.train(params = list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, nthread = NCORES),
                 data = dtr, nrounds = 300, verbose = 0); predict(m, xgb.DMatrix(as.matrix(te[, ..X]))) }
boot_bn <- function(tr, V, blockvec, B = 200) {   # block bootstrap: bnlearn hc (Gaussian BIC); link probability to PM and total effects
  trl <- split(tr[, ..V], blockvec); keys <- names(trl); bl <- blacklist_df(V)
  boot <- pmap(seq_len(B), function(b) { set.seed(SEED + b); pick <- sample(keys, length(keys), replace = TRUE)
    db <- as.data.frame(rbindlist(trl[pick])); dag <- hc(db, score = "bic-g", blacklist = bl)
    list(arcs = arcs(dag), te = total_effects(bn.fit(dag, db), V)) }, pkgs = c("data.table", "bnlearn"), mc.set.seed = FALSE)
  D <- setdiff(V, "PM")
  lp <- sapply(D, function(v) mean(sapply(boot, function(o) any(o$arcs[, "from"] == v & o$arcs[, "to"] == "PM"))))
  TE <- do.call(rbind, lapply(boot, `[[`, "te"))[, D, drop = FALSE]
  fitm <- bn.fit(hc(as.data.frame(tr[, ..V]), score = "bic-g", blacklist = bl), as.data.frame(tr[, ..V]))
  list(lp = lp, te = total_effects(fitm, V)[D], lo = apply(TE, 2, quantile, 0.025), hi = apply(TE, 2, quantile, 0.975)) }
