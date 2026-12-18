# 08_drift.R  Is the post-2015 rise in CAMS extremes explained by the drivers?
# For each region type and season, the no-yesterday BN (PM2.5 parents from T1_skill.csv, fitted on 2003-2018) gives every day's
# expected probability of an extreme day (z >= 1.28) from that day's weather, fires and dust. Each year we compare the observed share of
# extreme days with the expected share. If weather and fires explain the rise, observed - expected stays flat; if not, the rise comes
# from something the drivers do not carry (emission growth, or a change inside the CAMS product). Sen's slope + Mann-Kendall + Pettitt.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_bnfuns.R"))
suppressPackageStartupMessages(library(trend))
# Usage: Rscript 08_drift.R DATA_DIR OUT_DIR [SOURCE]   SOURCE = cams (main) or cnn (the same check on NASA MERRA-2 CNN)
SRC <- if (length(args) >= 3) args[3] else "cams"; SUF <- if (SRC == "cams") "" else paste0("_", SRC)
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE, .(site, region)]
d <- merge(build_panel(file.path(DER, paste0("z_", SRC, "_daily.csv.gz")), "z_kcgmd", nodes$site), nodes, by = "site")
SK <- fread(file.path(RES, paste0("T1_skill", SUF, ".csv"))); out <- list()
for (i in seq_len(nrow(SK))) { r <- SK$region[i]; s <- SK$season[i]; pa <- strsplit(SK$pm_parents_nolag[i], ";")[[1]]; pa <- pa[nzchar(pa)]
  g <- d[region == r & season == s & year <= 2025]; tr <- g[sy %in% TRAIN_YEARS]
  g[, p := p_ext(tr, g, pa)]; out[[i]] <- g[sy >= 2003, .(observed = mean(PM >= THR), expected = mean(p), mean_z = mean(PM)), by = .(region, season, sy)] }
Y <- rbindlist(out); Y[, gap := observed - expected]; setnames(Y, "sy", "season_year"); fwrite(Y, file.path(RES, paste0("D1_drift_observed_vs_expected", SUF, ".csv")))
TR <- Y[, { a <- sens.slope(observed); b <- sens.slope(expected); g <- sens.slope(gap); pt <- pettitt.test(gap)
  .(sen_observed_per_decade = 10 * a$estimates, p_observed = a$p.value, sen_expected_per_decade = 10 * b$estimates, p_expected = b$p.value,
    sen_gap_per_decade = 10 * g$estimates, p_gap = g$p.value, pettitt_gap_year = season_year[pt$estimate[1]], pettitt_p = pt$p.value,
    gap_2019_2025 = mean(gap[season_year >= 2019]), gap_2003_2010 = mean(gap[season_year <= 2010])) }, by = .(region, season)]
fwrite(TR, file.path(RES, paste0("D2_drift_trends", SUF, ".csv"))); print(TR)
suppressPackageStartupMessages(library(ggplot2))
Y[, region := factor(region, levels = intersect(REGION_LEVELS, unique(region)))]; Y[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter", "Summer"))]
L <- melt(Y, id.vars = c("region", "season", "season_year"), measure.vars = c("observed", "expected"))
L[, variable := factor(variable, labels = c(paste0("Observed (", toupper(SRC), ")"), "Expected from weather, fires and dust"))]
p <- ggplot(L, aes(season_year, 100 * value, colour = variable, linetype = variable)) + geom_hline(yintercept = 10, colour = "grey70", linewidth = 0.3) +
  annotate("rect", xmin = 2018.5, xmax = 2025.5, ymin = -Inf, ymax = Inf, alpha = 0.08) + geom_line(linewidth = 0.45) + facet_grid(season ~ region, labeller = labeller(region = label_wrap_gen(16))) +
  scale_colour_manual(values = c("#E69F00", "#0072B2"), name = NULL) + scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  labs(x = "Season-year", y = "Share of extreme days (%)") + scale_x_continuous(breaks = c(2005, 2015, 2025), labels = c("2005", "'15", "'25")) + theme_j(7) + theme(strip.text = element_text(size = 6))
save_fig(p, paste0("Fig10_drift_observed_vs_expected", SUF), 174, 85)
