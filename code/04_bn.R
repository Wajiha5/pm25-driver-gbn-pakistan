# 04_bn.R  Gaussian Bayesian networks of the daily PM2.5 anomaly by region type and season (winter Nov-Feb, summer May-Aug).
# Structure: BiDAG (BGe score; iterative order MCMC for the search space, then partition MCMC for posterior edge probabilities).
# Check: bnlearn hill climbing (Gaussian BIC) refitted on 200 block-bootstrap samples (blocks = city x season-year, so the
#   day-to-day autocorrelation stays inside each block). Bootstrap link probabilities and total effects with 95% intervals.
# Forbidden links (physics): PM2.5 cannot cause weather, fires or dust; yesterday's PM2.5 (Lag) can only affect today's PM2.5;
#   fires and dust cannot cause weather; fires and dust do not cause each other; a later Indian fire lag cannot cause an earlier one.
# Prediction (held out): train season-years 2003-2018, test 2019-2025. Target: extreme day z >= 1.28 (top 10% of the training fit).
#   P(extreme) from the Gaussian conditional of PM2.5 given its parents in the BiDAG MAP network (PM has no children, so its
#   parents are its whole Markov blanket). Brier skill score (BSS) against the season-only baseline (training share of extreme days
#   per city x calendar month), against persistence (yesterday only), and gradient boosting (xgboost) as a benchmark only.
# Usage: Rscript 04_bn.R DATA_DIR OUT_DIR [ZCOL] [SOURCE]   ZCOL = z_kcgmd (main) or z_gamma / z_lnorm (T4 sensitivity);
#   SOURCE = cams (main) or cnn (NASA MERRA-2 CNN robustness run, from 02_standardize.R ... cnn)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
ZCOL <- if (length(args) >= 3) args[3] else "z_kcgmd"; SRC <- if (length(args) >= 4) args[4] else "cams"
TAG <- paste0(if (ZCOL == "z_kcgmd") "" else paste0("_", sub("z_", "", ZCOL)), if (SRC == "cams") "" else paste0("_", SRC))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_bnfuns.R"))
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE, .(site, region)]
d <- build_panel(file.path(DER, paste0("z_", SRC, "_daily.csv.gz")), ZCOL, nodes$site); d <- merge(d, nodes, by = "site")
V <- c("PM", "Lag", DRV); Vn <- c("PM", DRV)
skill <- list(); links <- list(); effects <- list()
RNGkind("L'Ecuyer-CMRG")
for (r in intersect(REGION_LEVELS, unique(d$region))) for (s in c("winter", "summer")) {
  g <- d[region == r & season == s]; tr <- g[sy %in% TRAIN_YEARS]; te <- g[sy %in% TEST_YEARS & year <= 2025]
  y <- as.numeric(te$PM >= THR); clim <- tr[, .(p0 = mean(PM >= THR)), by = .(site, month)]
  p0 <- merge(te[, .(site, month)], clim, by = c("site", "month"), all.x = TRUE, sort = FALSE)$p0; b0 <- brier(p0, y)
  set.seed(SEED); bd <- bidag_fit(as.matrix(tr[, ..V])); set.seed(SEED); bdn <- bidag_fit(as.matrix(tr[, ..Vn]))
  pa <- pm_parents(bd$dag); pan <- pm_parents(bdn$dag)
  p_full <- p_ext(tr, te, pa); p_nolag <- p_ext(tr, te, pan); p_pers <- p_ext(tr, te, "Lag")
  p_xgb <- xgb_p(tr, te, c("Lag", DRV)); p_xgbn <- xgb_p(tr, te, DRV)
  skill[[length(skill) + 1]] <- data.table(region = r, season = s, n_cities = uniqueN(g$site), n_train = nrow(tr), n_test = nrow(te),
    extreme_share_train = mean(tr$PM >= THR), extreme_share_test = mean(y),
    bss_bn = 1 - brier(p_full, y) / b0, bss_bn_nolag = 1 - brier(p_nolag, y) / b0, bss_persistence = 1 - brier(p_pers, y) / b0,
    bss_bn_vs_persistence = 1 - brier(p_full, y) / brier(p_pers, y), bss_xgb = 1 - brier(p_xgb, y) / b0, bss_xgb_nolag = 1 - brier(p_xgbn, y) / b0,
    r2_test_nolag = r2_test(tr, te, pan), pm_parents = paste(pa, collapse = ";"), pm_parents_nolag = paste(pan, collapse = ";"))
  # bnlearn block bootstrap on the training data (blocks = city x season-year)
  bb <- boot_bn(tr, V, paste(tr$site, tr$sy), B)
  links[[length(links) + 1]] <- data.table(region = r, season = s, driver = c("Lag", DRV), p_bnlearn_boot = bb$lp,
    p_bidag = bd$ep[c("Lag", DRV), "PM"], p_bidag_nolag = c(NA, bdn$ep[DRV, "PM"]))
  effects[[length(effects) + 1]] <- data.table(region = r, season = s, driver = c("Lag", DRV), total_effect = bb$te, lo95 = bb$lo, hi95 = bb$hi)
  cat(sprintf("%-26s %-6s BSS bn %.3f nolag %.3f pers %.3f xgb %.3f | parents: %s\n", r, s, skill[[length(skill)]]$bss_bn, skill[[length(skill)]]$bss_bn_nolag,
              skill[[length(skill)]]$bss_persistence, skill[[length(skill)]]$bss_xgb, paste(pan, collapse = ",")))
}
SK <- rbindlist(skill); LK <- rbindlist(links); EF <- rbindlist(effects)
fwrite(SK, file.path(RES, paste0("T1_skill", TAG, ".csv"))); fwrite(LK, file.path(RES, paste0("T2_link_prob", TAG, ".csv"))); fwrite(EF, file.path(RES, paste0("T5_total_effects", TAG, ".csv")))
# fixed rules
t1 <- SK[, .(types_bn = sum(bss_bn >= 0.10), types_nolag = sum(bss_bn_nolag >= 0.10)), by = season]
t2 <- LK[driver != "Lag", .(max = max(p_bnlearn_boot), min = min(p_bnlearn_boot)), by = .(season, driver)][max > 0.8 & min < 0.3]
cat("\nT1 (BSS >= 0.10 vs season-only, number of region types out of 6):\n"); print(t1)
cat("T2 (a driver link above 0.8 in one type and below 0.3 in another):\n"); print(t2)
fwrite(t1, file.path(RES, paste0("T1_rule", TAG, ".csv"))); fwrite(t2, file.path(RES, paste0("T2_rule", TAG, ".csv")))
