# 07_figures.R  All figures (vector PDF with embedded fonts + 300 dpi PNG), sized for a 174 mm double column.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2); library(sf); library(patchwork); library(ggnewscale); library(ggrepel) }); sf_use_s2(FALSE)
REGCOL <- setNames(OKABE[c(6, 1, 7, 5, 2, 3)], REGION_LEVELS); REGSHP <- setNames(c(16, 17, 15, 18, 4, 1), REGION_LEVELS)
nodes <- fread(file.path(DER, "regions_rule_based.csv")); nodes[, region := factor(region, levels = REGION_LEVELS)]
lab_drv <- c(Lag = "Yesterday's PM2.5", BLH = "Mixing height", Wind = "Wind speed", Temp = "Temperature", RH = "Humidity", Rain = "Rain",
             Stag = "Stagnation run", FireLocal = "Fires within 150 km", FireUpwind = "Upwind fire power", FireIndia_l0 = "Indian Punjab fires, same day",
             FireIndia_l1 = "Indian Punjab fires, lag 1", FireIndia_l2 = "Indian Punjab fires, lag 2", FireIndia_l3 = "Indian Punjab fires, lag 3", Dust = "Dust (MERRA-2)")
# ---- Fig 1 map ----
cn <- st_as_sf(rnaturalearthdata::countries50); st_crs(cn) <- NA
st <- st_as_sf(rnaturalearthdata::states50); st <- st[st$admin == "India" & st$name %in% c("Punjab", "Haryana"), ]; st_crs(st) <- NA
nd <- nodes[kept_as_node == TRUE]
poly_df <- function(x) { m <- as.data.table(st_coordinates(st_geometry(x))); L <- grep("^L", names(m), value = TRUE)
  m[, grp := do.call(paste, c(.SD, sep = "_")), .SDcols = L]; m }   # plain polygons, so the map needs no PROJ database
cn <- cn[cn$admin %in% c("Pakistan", "India", "Afghanistan", "Iran", "China", "Tajikistan", "Oman", "Turkmenistan"), ]
RL <- fread(file.path(DER, "relief_pakistan.csv.gz"))[land == TRUE]     # from 00_hillshade.R; sea left as panel background
p1 <- ggplot() + geom_raster(data = RL, aes(lon, lat, fill = elev)) +
  scale_fill_gradientn(colours = c("#EEF2E2", "#DCD9B6", "#CDB98F", "#B39B78", "#D9D3CC", "#FFFFFF"), values = scales::rescale(c(0, 300, 900, 2000, 4000, 7000)),
                       name = "Elevation (m)", breaks = c(0, 2000, 4000, 6000), guide = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(2.5, "mm"), order = 3)) +
  new_scale_fill() + geom_raster(data = RL, aes(lon, lat, alpha = 1 - hs), fill = "grey10", show.legend = FALSE) + scale_alpha(range = c(0, 0.45)) +
  geom_polygon(data = poly_df(cn[cn$admin != "Pakistan", ]), aes(X, Y, group = grp), fill = "white", alpha = 0.55, colour = "grey55", linewidth = 0.2) +
  geom_polygon(data = poly_df(st), aes(X, Y, group = grp), fill = "#F0E442", alpha = 0.45, colour = "grey40", linewidth = 0.25) +
  geom_polygon(data = poly_df(cn[cn$admin == "Pakistan", ]), aes(X, Y, group = grp), fill = NA, colour = "grey15", linewidth = 0.45) +
  geom_point(data = nd, aes(lon, lat, fill = region, shape = region), size = 2.1, stroke = 0.35, colour = "grey10") +
  geom_text_repel(data = nd, aes(lon, lat, label = sub(" \\(Swat\\)", "", site)), size = 1.9, colour = "grey10", min.segment.length = 0.2, segment.size = 0.2,
                  box.padding = 0.18, point.padding = 0.12, max.overlaps = Inf, seed = SEED, bg.color = "white", bg.r = 0.08) +
  annotate("text", x = 76.3, y = 30.1, label = "Indian Punjab\nand Haryana", size = 2, colour = "grey15", lineheight = 0.9) +
  scale_fill_manual(values = REGCOL, name = NULL) + scale_shape_manual(values = setNames(c(21, 24, 22, 23, 25, 21), REGION_LEVELS), name = NULL) +
  coord_quickmap(xlim = c(60.5, 78), ylim = c(23.5, 37.2), expand = FALSE) + labs(x = "Longitude (degrees E)", y = "Latitude (degrees N)") +
  theme_j() + theme(panel.grid = element_blank(), legend.box = "vertical", panel.background = element_rect(fill = "#DCEAF4", colour = NA), legend.key = element_rect(fill = NA, colour = NA)) + guides(fill = guide_legend(nrow = 2, order = 1), shape = guide_legend(nrow = 2, order = 1))
save_fig(p1, "Fig1_region_map", 140, 150)
# ---- Fig 2 standardisation: Lahore, December ----
cams <- rd("cams_eac4_daily_places_2003-01_to_2025-12.csv.gz")[n_steps == 8 & site == "Lahore", .(date = as.IDate(date_pkt), pm = pm2p5)]
x <- cams[year(date) %in% TRAIN_YEARS & month(date) == 12, pm]
par <- fread(file.path(RES, "T4_mixture_parameters.csv"))[site == "Lahore" & month == 12]
lam <- as.numeric(strsplit(par$lambda, ";")[[1]]); mu <- as.numeric(strsplit(par$mu, ";")[[1]]); sg <- as.numeric(strsplit(par$sigma, ";")[[1]])
xs <- seq(min(x) * 0.8, max(x) * 1.1, length.out = 400)
comp <- rbindlist(lapply(seq_along(lam), function(j) data.table(x = xs, y = lam[j] * dnorm(xs, mu[j], sg[j]), comp = paste("Component", j))))
mixd <- data.table(x = xs, y = Reduce(`+`, lapply(seq_along(lam), function(j) lam[j] * dnorm(xs, mu[j], sg[j]))))
MCOL <- c("K-CGMD" = "#0072B2", Gamma = "#E69F00", Lognormal = "#CC79A7")
pa <- ggplot() + geom_histogram(aes(x, after_stat(density)), data = data.table(x = x), bins = 40, fill = "#CFE3F0", colour = "white", linewidth = 0.2) +
  geom_line(data = comp, aes(x, y, group = comp), linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  geom_line(data = mixd, aes(x, y), linewidth = 0.6, colour = "#0072B2") + labs(x = "PM2.5 (\u00b5g/m\u00b3)", y = "Density") + theme_j()
pm <- function(q) { s <- 0; for (j in seq_along(lam)) s <- s + lam[j] * pnorm(q, mu[j], sg[j]); s }
emp <- ecdf(x)(sort(x)); xs2 <- sort(x)
pp <- rbind(data.table(method = "K-CGMD", th = pm(xs2), em = emp),
            data.table(method = "Gamma", th = pgamma(xs2, par$gamma_shape, par$gamma_rate), em = emp),
            data.table(method = "Lognormal", th = plnorm(xs2, par$lnorm_meanlog, par$lnorm_sdlog), em = emp))
pp[, method := factor(method, levels = names(MCOL))]
pb <- ggplot(pp, aes(th, em, colour = method, linetype = method)) + geom_abline(colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.55) +
  scale_colour_manual(values = MCOL, name = NULL) + scale_linetype_manual(values = c("K-CGMD" = "solid", Gamma = "dashed", Lognormal = "dotted"), name = NULL) +
  labs(x = "Theoretical CDF", y = "Empirical CDF") + coord_equal() + theme_j()
G <- fread(file.path(RES, "T4_cv_gof_all.csv")); G <- rbind(G[chosen == TRUE][, m := "K-CGMD"], G[method == "gamma"][, m := "Gamma"], G[method == "lnorm"][, m := "Lognormal"])
G[, m := factor(m, levels = names(MCOL))]
pc <- ggplot(G, aes(m, A2, fill = m)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3, alpha = 0.75, show.legend = FALSE) + scale_y_log10() +
  scale_fill_manual(values = MCOL) + scale_x_discrete(labels = c("K-CGMD", "Gamma", "Log-\nnormal")) + labs(x = NULL, y = "Anderson-Darling, held out") + theme_j()
save_fig((pa | pb | pc) + plot_layout(widths = c(1.15, 1, 0.9)) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom"),
         "Fig2_standardisation_fit", 174, 78)
# ---- Fig 3 link probabilities ----
L <- fread(file.path(RES, "T2_link_prob.csv")); L[, region := factor(region, levels = REGION_LEVELS)]
L[, driver := factor(lab_drv[driver], levels = rev(lab_drv))]; L[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter (Nov-Feb)", "Summer (May-Aug)"))]
p3 <- ggplot(L, aes(region, driver, fill = p_bnlearn_boot)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = paste0(sprintf("%.2f", p_bnlearn_boot), ifelse(p_bidag >= 0.9, "*", "")), colour = p_bnlearn_boot > 0.6), size = 1.9) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"), limits = c(0, 1), name = "Bootstrap link probability", guide = guide_colourbar(barwidth = unit(40, "mm"), title.position = "top", title.hjust = 0.5)) +
  scale_colour_manual(values = c(`FALSE` = "#1D2B3A", `TRUE` = "white"), guide = "none") + facet_wrap(~season) + labs(x = NULL, y = NULL) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", sub("Crop-", "Crop-\n", sub(" and ", " & ", x)))) +
  theme_j() + theme(panel.grid = element_blank())
save_fig(p3, "FigS1_driver_link_probability", 174, 115)
# Fig 3: total effects (the size of each link), with grey text where the bootstrap link probability is below 0.8
EF <- merge(fread(file.path(RES, "T5_total_effects.csv")), fread(file.path(RES, "T2_link_prob.csv"))[, .(region, season, driver, p_bnlearn_boot)], by = c("region", "season", "driver"))
EF[, region := factor(region, levels = REGION_LEVELS)]; EF[, driver := factor(lab_drv[driver], levels = rev(lab_drv))]
EF[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter (Nov-Feb)", "Summer (May-Aug)"))]
p3b <- ggplot(EF, aes(region, driver, fill = pmax(pmin(total_effect, 0.4), -0.4))) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", total_effect), colour = p_bnlearn_boot >= 0.8, fontface = ifelse(p_bnlearn_boot >= 0.8, "bold", "plain")), size = 1.9) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.4, 0.4), name = "Total effect on PM2.5 anomaly (SD per SD)",
                       guide = guide_colourbar(barwidth = unit(40, "mm"), title.position = "top", title.hjust = 0.5)) +
  scale_colour_manual(values = c(`TRUE` = "#1D2B3A", `FALSE` = "grey55"), guide = "none") + facet_wrap(~season) + labs(x = NULL, y = NULL) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", sub("Crop-", "Crop-\n", sub(" and ", " & ", x)))) +
  theme_j() + theme(panel.grid = element_blank())
save_fig(p3b, "Fig3_driver_effects", 174, 115)
# ---- Fig 4 held-out skill ----
S <- fread(file.path(RES, "T1_skill.csv")); S <- melt(S, id.vars = c("region", "season"), measure.vars = c("bss_persistence", "bss_bn_nolag", "bss_bn", "bss_xgb"))
S[, variable := factor(variable, labels = c("Persistence only", "BN, weather + fires + dust", "BN, all nodes", "Gradient boosting (benchmark)"))]
S[, region := factor(region, levels = rev(REGION_LEVELS))]; S[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter (Nov-Feb)", "Summer (May-Aug)"))]
p4 <- ggplot(S, aes(value, region, colour = variable, shape = variable)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0.10, colour = "grey40", linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) + facet_wrap(~season) +
  scale_colour_manual(values = c("grey50", "#56B4E9", "#0072B2", "#E69F00"), name = NULL) + scale_shape_manual(values = c(1, 17, 16, 4), name = NULL) +
  labs(x = "Brier skill score vs season-only baseline, 2019-2025 (held out)", y = NULL) + theme_j() + guides(colour = guide_legend(nrow = 2))
save_fig(p4, "Fig4_heldout_skill", 174, 85)
# ---- Fig 5 total effects ----
E <- fread(file.path(RES, "T5_total_effects.csv"))[driver %in% c("BLH", "Wind", "Temp", "RH", "Rain", "Stag", "FireUpwind", "FireIndia_l1", "Dust")]
E[, driver := factor(lab_drv[driver], levels = rev(lab_drv))]; E[, region := factor(region, levels = REGION_LEVELS)]
E[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter", "Summer"))]
p5 <- ggplot(E, aes(total_effect, driver, colour = season, shape = season)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo95, xmax = hi95), size = 0.15, linewidth = 0.35, position = position_dodge(width = 0.6)) + facet_wrap(~region, nrow = 2) +
  scale_colour_manual(values = c(Winter = "#0072B2", Summer = "#E69F00"), name = NULL) + scale_shape_manual(values = c(Winter = 16, Summer = 17), name = NULL) +
  labs(x = "Total effect on the PM2.5 anomaly (SD per SD of the driver), 95% bootstrap interval", y = NULL) + theme_j()
save_fig(p5, "Fig5_total_effects", 174, 120)
# ---- Fig 6 embassy check ----
O <- fread(file.path(RES, "T3_embassy_links.csv"))[driver != "Lag"]; W <- dcast(O, site + driver ~ source, value.var = "p_bnlearn_boot")
p6a <- ggplot(W, aes(cams, ground)) + geom_abline(colour = "grey60", linewidth = 0.3) + geom_point(aes(colour = site, shape = site), size = 1.6) +
  geom_text_repel(data = W[abs(ground - cams) >= 0.4], aes(label = lab_drv[driver]), size = 1.7, colour = "grey20", min.segment.length = 0, segment.size = 0.2,
                  segment.colour = "grey60", box.padding = 0.35, force = 4, max.overlaps = Inf, seed = SEED) +
  scale_colour_manual(values = OKABE[c(6, 5, 2, 1)], name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
  coord_equal(xlim = c(0, 1.12), ylim = c(0, 1.06), clip = "off") + labs(x = "Link probability, CAMS", y = "Link probability, ground monitor") + theme_j()
Sx <- melt(fread(file.path(RES, "T3_embassy_sensitivity.csv")), id.vars = c("source", "site"))
Sx[, variable := factor(variable, labels = c("Mixing height", "Wind speed", "Stagnation run"))]; Sx[, source := factor(source, labels = c("CAMS", "Ground"))]
p6b <- ggplot(Sx, aes(value, site, fill = source)) + geom_col(position = position_dodge(width = 0.7), width = 0.65) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(~variable) + scale_x_continuous(breaks = c(-0.5, 0, 0.5)) + scale_fill_manual(values = c(CAMS = "#0072B2", Ground = "#E69F00"), name = NULL) + labs(x = "Spearman correlation with PM2.5, winter days", y = NULL) + theme_j()
save_fig((p6a | p6b) + plot_layout(widths = c(1, 1.5)) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")"), "Fig6_ground_vs_cams", 174, 80)
# ---- Fig 7 event metrics by period ----
P <- fread(file.path(RES, "E3_period_summary.csv"))[type == "extreme"]; P[, region := factor(region, levels = REGION_LEVELS)]
P <- melt(P, id.vars = c("region", "period"), measure.vars = c("event_days_per_year", "mean_duration", "mean_magnitude", "severity_per_year"))
P[, variable := factor(variable, labels = c("(a) Frequency: event days per year", "(b) Duration: mean days per event", "(c) Magnitude: mean z during events", "(d) Severity: sum of z per year"))]
p7 <- ggplot(P, aes(period, value, colour = region, shape = region, linetype = region, group = region)) + geom_line(linewidth = 0.45) + geom_point(size = 1.6) +
  facet_wrap(~variable, scales = "free_y", nrow = 2) + scale_colour_manual(values = REGCOL, name = NULL) + scale_shape_manual(values = REGSHP, name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "dotdash", "longdash", "dotted", "twodash"), REGION_LEVELS), name = NULL) +
  labs(x = NULL, y = NULL) + theme_j() + theme(strip.text = element_text(hjust = 0)) + guides(colour = guide_legend(nrow = 2))
save_fig(p7, "Fig7_event_metrics_by_period", 174, 120)
# ---- Fig 8 trends ----
TC <- fread(file.path(RES, "E4_trends_by_city.csv"))[type == "extreme"]; TC[, region := factor(region, levels = REGION_LEVELS)]; TC[, sig := p_days < 0.05]
p8a <- ggplot(TC, aes(sen_days, reorder(sub(" \\(Swat\\)", "", site), sen_days), colour = region, shape = sig)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.6) + scale_colour_manual(values = REGCOL, name = NULL) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "Mann-Kendall p < 0.05", `FALSE` = "not significant"), name = NULL) +
  labs(x = "Sen's slope of extreme-event days (days per year)", y = NULL) + theme_j() + theme(axis.text.y = element_text(size = 5.5)) + guides(colour = "none", shape = guide_legend(nrow = 2))
R <- fread(file.path(RES, "E6_annual_by_region.csv"))[type == "extreme"]; R[, region := factor(region, levels = REGION_LEVELS)]
p8b <- ggplot(R, aes(year, event_days, colour = region, linetype = region)) + geom_line(linewidth = 0.45) + annotate("rect", xmin = 2018.5, xmax = 2025.5, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  scale_colour_manual(values = REGCOL, name = NULL) + scale_linetype_manual(values = setNames(c("solid", "dashed", "dotdash", "longdash", "dotted", "twodash"), REGION_LEVELS), name = NULL) +
  labs(x = "Year", y = "Extreme-event days per city") + theme_j() + guides(colour = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3))
save_fig((p8a | p8b) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom"), "Fig8_event_trends", 174, 110)
# ---- Fig 9 temporal plot of the index (the group's red/blue style), monthly mean z ----
Z <- fread(file.path(DER, "z_cams_daily.csv.gz"))[, .(site, date = as.IDate(date), z = z_kcgmd)]
rep_sites <- nd[, .SD[which.max(population)], by = region]$site
M <- Z[site %in% rep_sites, .(z = mean(z)), by = .(site, ym = as.IDate(sprintf("%d-%02d-01", year(date), month(date))))]
M <- merge(M, nd[, .(site, region)], by = "site"); M[, lab := paste0(sub(" \\(Swat\\)", "", site), " (", region, ")")]
p9 <- ggplot(M, aes(ym, z)) + geom_ribbon(aes(ymin = 0, ymax = pmax(z, 0)), fill = "#D55E00") + geom_ribbon(aes(ymin = pmin(z, 0), ymax = 0), fill = "#0072B2") +
  geom_vline(xintercept = as.IDate("2019-01-01"), linetype = "dashed", linewidth = 0.3) + facet_wrap(~lab, ncol = 2) +
  labs(x = NULL, y = "Monthly mean of the daily index z") + theme_j()
save_fig(p9, "Fig9_index_time_series", 174, 120)
# ---- Fig 11 robustness: total effects on CAMS vs NASA MERRA-2 CNN, and the K-mixture vs gamma index ----
if (file.exists(file.path(RES, "T5_total_effects_cnn.csv"))) {
  a <- fread(file.path(RES, "T5_total_effects.csv")); b <- fread(file.path(RES, "T5_total_effects_cnn.csv"))
  m <- merge(a, b, by = c("region", "season", "driver"), suffixes = c("", "_cnn"))[driver != "Lag"]
  m[, season := factor(season, levels = c("winter", "summer"), labels = c("Winter", "Summer"))]
  r <- m[, .(r = cor(total_effect, total_effect_cnn)), by = season]
  p11a <- ggplot(m, aes(total_effect, total_effect_cnn, colour = season, shape = season)) + geom_abline(colour = "grey60", linewidth = 0.3) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) + geom_point(size = 1.3) +
    annotate("text", x = -0.38, y = c(0.42, 0.36), hjust = 0, size = 2.3, label = sprintf("%s r = %.2f", r$season, r$r)) +
    scale_colour_manual(values = c(Winter = "#0072B2", Summer = "#E69F00"), name = NULL) + scale_shape_manual(values = c(Winter = 16, Summer = 17), name = NULL) +
    coord_equal(xlim = c(-0.42, 0.45), ylim = c(-0.42, 0.45)) + labs(x = "Total effect, CAMS (SD per SD)", y = "Total effect, NASA CNN (SD per SD)") + theme_j()
  g <- merge(a, fread(file.path(RES, "T5_total_effects_gamma.csv")), by = c("region", "season", "driver"), suffixes = c("", "_g"))
  p11b <- ggplot(g, aes(total_effect, total_effect_g)) + geom_abline(colour = "grey60", linewidth = 0.3) + geom_point(size = 1, colour = "#0072B2", alpha = 0.8) +
    annotate("text", x = -0.38, y = 0.5, hjust = 0, size = 2.3, label = sprintf("r = %.3f", cor(g$total_effect, g$total_effect_g))) +
    coord_equal(xlim = c(-0.42, 0.55), ylim = c(-0.42, 0.55)) + labs(x = "Total effect, K-mixture index", y = "Total effect, gamma index") + theme_j()
  save_fig((p11a | p11b) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")"), "Fig11_robustness_cnn_and_index", 174, 85) }
cat("figures written to", FIG, "\n")
