# 12_results_figs.R  Results-section displays of the manuscript (15 Dec 2026). Runs last in RUN_ME.R; reads only the tables/ folder.
#   Fig4_events_and_drift : (a) extreme-event days per city per year by period, CAMS vs NASA CNN; (b) winter share of extreme days,
#                           observed (CAMS, CNN) vs expected from the drivers.
#   Fig5_checks           : (a) link probabilities, ground monitor vs CAMS (4 embassy cities); (b) total effects, CAMS vs NASA CNN.
#   Supplementary Fig S1 = figures/Fig2_standardisation_fit, Fig S2 = figures/Fig5_total_effects (made by 07_figures.R).
#   tables/TS1_sensitivity_checks.csv : numbers of Supplementary Table S1.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })
PER <- c("2003-2010", "2011-2018", "2019-2025")
SRC_COL <- c(CAMS = "#E69F00", "NASA CNN" = "#56B4E9", "Expected from drivers" = "#0072B2")
SRC_LT  <- c(CAMS = "solid", "NASA CNN" = "dotted", "Expected from drivers" = "dashed")
wrap <- labeller(region = label_wrap_gen(14))
# Region names as written in the manuscript (no hyphen); the result tables keep the old spelling.
RL <- sub("Crop-burning", "Crop burning", REGION_LEVELS); rl <- function(x) factor(sub("Crop-burning", "Crop burning", x), levels = RL)

# ---- Fig 4a: event days per city per year, by period ----
E <- rbind(fread(file.path(RES, "E3_period_summary.csv"))[, src := "CAMS"], fread(file.path(RES, "E3_period_summary_cnn.csv"))[, src := "NASA CNN"])[type == "extreme"]
E[, `:=`(region = rl(region), period = factor(period, levels = PER), src = factor(src, levels = names(SRC_COL)))]
p4a <- ggplot(E, aes(period, event_days_per_year, colour = src, linetype = src, group = src)) + geom_line(linewidth = 0.5) + geom_point(size = 1.1, show.legend = FALSE) +
  facet_grid(. ~ region, labeller = wrap) + scale_colour_manual(values = SRC_COL, name = NULL, drop = FALSE) + scale_linetype_manual(values = SRC_LT, name = NULL, drop = FALSE) +
  scale_x_discrete(labels = c("2003-\n2010", "2011-\n2018", "2019-\n2025")) + labs(x = NULL, y = "Event days per city\nper year") + theme_j(7) +
  theme(strip.text = element_text(size = 6.5), axis.text.x = element_text(size = 5.5)) + guides(colour = "none", linetype = "none")

# ---- Fig 4b: winter share of extreme days, observed vs expected ----
D <- fread(file.path(RES, "D1_drift_observed_vs_expected.csv")); Dc <- fread(file.path(RES, "D1_drift_observed_vs_expected_cnn.csv"))
W <- rbind(D[season == "winter", .(region, season_year, src = "CAMS", v = observed)], Dc[season == "winter", .(region, season_year, src = "NASA CNN", v = observed)],
           D[season == "winter", .(region, season_year, src = "Expected from drivers", v = expected)])
W[, `:=`(region = rl(region), src = factor(src, levels = names(SRC_COL)))]
p4b <- ggplot(W, aes(season_year, 100 * v, colour = src, linetype = src)) + geom_hline(yintercept = 10, colour = "grey70", linewidth = 0.3) +
  annotate("rect", xmin = 2018.5, xmax = 2025.5, ymin = -Inf, ymax = Inf, alpha = 0.08) + geom_line(linewidth = 0.45) + facet_grid(. ~ region, labeller = wrap) +
  scale_colour_manual(values = SRC_COL, name = NULL) + scale_linetype_manual(values = SRC_LT, name = NULL) +
  scale_x_continuous(breaks = c(2005, 2015, 2025), labels = c("2005", "'15", "'25")) + labs(x = "Winter (year in which it begins)", y = "Winter extreme\ndays (%)") +
  theme_j(7) + theme(strip.text = element_text(size = 6.5))
save_fig((p4a / p4b) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom"),
         "Fig4_events_and_drift", 174, 120)

# ---- Fig 5a: ground vs CAMS link probabilities ----
lab_drv <- c(BLH = "Mixing height", Wind = "Wind speed", Temp = "Temperature", RH = "Humidity", Rain = "Rain", Stag = "Stagnation run", FireLocal = "Fires within 150 km",
             FireUpwind = "Upwind fire power", FireIndia_l0 = "Indian Punjab fires, same day", FireIndia_l1 = "Indian Punjab fires, lag 1",
             FireIndia_l2 = "Indian Punjab fires, lag 2", FireIndia_l3 = "Indian Punjab fires, lag 3", Dust = "Dust")
O <- fread(file.path(RES, "T3_embassy_links.csv"))[driver != "Lag"]; L <- dcast(O, site + driver ~ source, value.var = "p_bnlearn_boot")
p5a <- ggplot(L, aes(cams, ground)) + geom_abline(colour = "grey60", linewidth = 0.3) + geom_point(aes(colour = site, shape = site), size = 1.5) +
  geom_text_repel(data = L[abs(ground - cams) >= 0.5], aes(label = lab_drv[driver]), size = 1.8, colour = "grey20", min.segment.length = 0, segment.size = 0.2,
                  segment.colour = "grey60", box.padding = 0.4, force = 5, max.overlaps = Inf, seed = SEED) +
  scale_colour_manual(values = OKABE[c(6, 5, 2, 1)], name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
  coord_equal(xlim = c(0, 1.05), ylim = c(0, 1.05)) + labs(x = "Link probability, CAMS", y = "Link probability, ground monitor") + theme_j(7) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# ---- Fig 5b: total effects CAMS vs NASA CNN ----
a <- fread(file.path(RES, "T5_total_effects.csv")); b <- fread(file.path(RES, "T5_total_effects_cnn.csv"))
m <- merge(a, b, by = c("region", "season", "driver"), suffixes = c("", "_cnn"))[driver != "Lag"]
m[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter", "Summer"))]
r <- m[, .(r = cor(total_effect, total_effect_cnn)), by = season]; setkey(r, season)
p5b <- ggplot(m, aes(total_effect, total_effect_cnn, colour = season, shape = season)) + geom_abline(colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) + geom_point(size = 1.2) +
  annotate("text", x = -0.40, y = c(0.42, 0.35), hjust = 0, size = 2.3, label = sprintf("%s r = %.2f", r$season, r$r)) +
  scale_colour_manual(values = c(Winter = "#0072B2", Summer = "#E69F00"), name = NULL) + scale_shape_manual(values = c(Winter = 16, Summer = 17), name = NULL) +
  coord_equal(xlim = c(-0.42, 0.45), ylim = c(-0.42, 0.45)) + labs(x = "Total effect, CAMS (SD per SD)", y = "Total effect, NASA CNN (SD per SD)") + theme_j(7)
save_fig((p5a | p5b) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom"), "Fig5_checks", 174, 92)

# ---- Fig 3 (main): total effects heatmap; bold = bootstrap link probability >= 0.8 ----
lab_all <- c(Lag = "SPM2.5I, previous day", lab_drv[names(lab_drv) != "Dust"], Dust = "Dust (MERRA-2)")
EF <- merge(a, fread(file.path(RES, "T2_link_prob.csv"))[, .(region, season, driver, p_bnlearn_boot)], by = c("region", "season", "driver"))
EF[, region := rl(region)]; EF[, driver := factor(lab_all[driver], levels = rev(lab_all))]
EF[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter (Nov-Feb)", "Summer (May-Aug)"))]
p3 <- ggplot(EF, aes(region, driver, fill = pmax(pmin(total_effect, 0.4), -0.4))) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", round(total_effect, 2) + 0), colour = p_bnlearn_boot >= 0.8, fontface = ifelse(p_bnlearn_boot >= 0.8, "bold", "plain")), size = 1.9) +
  scale_fill_gradient2(low = "#3B7BBF", mid = "white", high = "#E08A2C", midpoint = 0, limits = c(-0.4, 0.4), name = "Total effect on the SPM2.5I (SD per SD of the driver)",
                       guide = guide_colourbar(barwidth = unit(40, "mm"), title.position = "top", title.hjust = 0.5)) +
  scale_colour_manual(values = c(`TRUE` = "#1D2B3A", `FALSE` = "grey55"), guide = "none") + facet_wrap(~season) + labs(x = NULL, y = NULL) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) + theme_j() + theme(panel.grid = element_blank())
save_fig(p3, "Fig3_driver_effects_final", 174, 118)
# ---- Fig S2: total effects with 95% bootstrap intervals ----
ES <- a[driver %in% c("BLH", "Wind", "Temp", "RH", "Rain", "Stag", "FireUpwind", "FireIndia_l1", "Dust")]
ES[, driver := factor(lab_all[driver], levels = rev(lab_all))]; ES[, region := rl(region)]
ES[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter", "Summer"))]
pS2 <- ggplot(ES, aes(total_effect, driver, colour = season, shape = season)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo95, xmax = hi95), size = 0.15, linewidth = 0.35, position = position_dodge(width = 0.6)) + facet_wrap(~region, nrow = 2) +
  scale_colour_manual(values = c(Winter = "#0072B2", Summer = "#E69F00"), name = NULL) + scale_shape_manual(values = c(Winter = 16, Summer = 17), name = NULL) +
  labs(x = "Total effect on the SPM2.5I (SD per SD of the driver), 95% bootstrap interval", y = NULL) + theme_j()
save_fig(pS2, "FigS2_total_effects_CI", 174, 120)


# ---- Fig 3 (main, 15 Dec): fit of the mixture vs gamma and lognormal; two panels ----
Z <- fread(file.path(DER, "z_cams_daily.csv.gz"))[site == "Lahore"]; Z[, date := as.IDate(date)]
x <- Z[year(date) %in% TRAIN_YEARS & month(date) == 12, pm]
par <- fread(file.path(RES, "T4_mixture_parameters.csv"))[site == "Lahore" & month == 12]
lam <- as.numeric(strsplit(par$lambda, ";")[[1]]); mu <- as.numeric(strsplit(par$mu, ";")[[1]]); sg <- as.numeric(strsplit(par$sigma, ";")[[1]])
xs <- seq(min(x) * 0.8, max(x) * 1.1, length.out = 500)
MCOL <- c("Gaussian mixture" = "#0072B2", Gamma = "#E69F00", Lognormal = "#CC79A7")
dens <- rbind(data.table(x = xs, y = Reduce(`+`, lapply(seq_along(lam), function(j) lam[j] * dnorm(xs, mu[j], sg[j]))), m = "Gaussian mixture"),
              data.table(x = xs, y = dgamma(xs, par$gamma_shape, par$gamma_rate), m = "Gamma"),
              data.table(x = xs, y = dlnorm(xs, par$lnorm_meanlog, par$lnorm_sdlog), m = "Lognormal"))
dens[, m := factor(m, levels = names(MCOL))]
f3a <- ggplot() + geom_histogram(aes(x, after_stat(density)), data = data.table(x = x), bins = 40, fill = "#DCE9F2", colour = "white", linewidth = 0.2) +
  geom_line(data = dens, aes(x, y, colour = m, linetype = m), linewidth = 0.55) +
  scale_colour_manual(values = MCOL, name = NULL) + scale_linetype_manual(values = c("solid", "dashed", "dotted"), name = NULL) +
  labs(x = "PM2.5 (\u00b5g/m\u00b3), Lahore, December", y = "Density") + theme_j(7)
G <- fread(file.path(RES, "T4_cv_gof_all.csv")); G <- rbind(G[chosen == TRUE][, m := "Gaussian mixture"], G[method == "gamma"][, m := "Gamma"], G[method == "lnorm"][, m := "Lognormal"])
G[, m := factor(m, levels = names(MCOL))]
f3b <- ggplot(G, aes(m, A2, fill = m)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3, alpha = 0.75, show.legend = FALSE) + scale_y_log10() +
  scale_fill_manual(values = MCOL) + scale_x_discrete(labels = c("Gaussian\nmixture", "Gamma", "Lognormal")) +
  labs(x = NULL, y = "Anderson-Darling statistic,\nheld out years (log scale)") + theme_j(7)
save_fig((f3a | f3b) + plot_layout(widths = c(1.5, 1)) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom"),
         "Fig3_index_fit", 174, 72)

# ---- Supplementary Table S1 numbers ----
s1 <- fread(file.path(RES, "T1_skill.csv")); sc <- fread(file.path(RES, "T1_skill_cnn.csv")); sg <- fread(file.path(RES, "T1_skill_gamma.csv"))
g <- merge(a, fread(file.path(RES, "T5_total_effects_gamma.csv")), by = c("region", "season", "driver"), suffixes = c("", "_g"))
rng <- function(x) sprintf("%.2f to %.2f", min(x), max(x))
TS1 <- data.table(check = c("BSS full network, CAMS (main)", "BSS full network, NASA CNN", "BSS full network, gamma index",
                            "Correlation of total effects with main: NASA CNN winter / summer", "Correlation of total effects with main: gamma index"),
                  value = c(rng(s1$bss_bn), rng(sc$bss_bn), rng(sg$bss_bn), sprintf("%.2f / %.2f", r["Winter"]$r, r["Summer"]$r), sprintf("%.3f", cor(g$total_effect, g$total_effect_g))))
fwrite(TS1, file.path(RES, "TS1_sensitivity_checks.csv")); print(TS1); if (file.exists(file.path(RES, "T4_width_floor_sensitivity.csv"))) print(fread(file.path(RES, "T4_width_floor_sensitivity.csv")))
cat("Fig4, Fig5 and TS1 written\n")
