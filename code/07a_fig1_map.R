# 07a_fig1_map.R  Fig 1 region map, version 2 (1 Dec 2026): relief inside Pakistan only (neighbours plain), lighter shading,
# elevation scale inside the map (bottom right), region legend on the right, larger city names with a white halo.
# Usage: Rscript 07a_fig1_map.R DATA_DIR OUT_DIR   (needs derived_data/relief_pakistan.csv.gz from 00_hillshade.R)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2); library(sf); library(ggnewscale); library(ggrepel) }); sf_use_s2(FALSE)
REGCOL <- setNames(OKABE[c(6, 1, 7, 5, 2, 3)], REGION_LEVELS)
REGLAB <- setNames(c("Large plains cities", "Crop burning plains", "Other plains towns", "Northern foothill valleys", "Coastal", "Highland and remote"), REGION_LEVELS)
# legend order: longest region name first (set LEGEND_ASC=1 for shortest first)
LEG <- REGION_LEVELS[order(-nchar(REGLAB), REGLAB)]; if (Sys.getenv("LEGEND_ASC") == "1") LEG <- rev(LEG)
nodes <- fread(file.path(DER, "regions_rule_based.csv")); nodes[, region := factor(region, levels = REGION_LEVELS)]
nd <- nodes[kept_as_node == TRUE]
cn <- st_as_sf(rnaturalearthdata::countries50); st_crs(cn) <- NA
st <- st_as_sf(rnaturalearthdata::states50); st <- st[st$admin == "India" & st$name %in% c("Punjab", "Haryana"), ]; st_crs(st) <- NA
poly_df <- function(x) { m <- as.data.table(st_coordinates(st_geometry(x))); L <- grep("^L", names(m), value = TRUE)
  m[, grp := do.call(paste, c(.SD, sep = "_")), .SDcols = L]; m }
cn <- cn[cn$admin %in% c("Pakistan", "India", "Afghanistan", "Iran", "China", "Tajikistan", "Oman", "Turkmenistan"), ]
pk <- st_union(st_make_valid(cn[cn$admin == "Pakistan", ]))
RL <- fread(file.path(DER, "relief_pakistan.csv.gz"))[land == TRUE]
RL <- RL[lengths(st_intersects(st_as_sf(RL, coords = c("lon", "lat")), pk)) > 0]          # relief inside Pakistan only
ELEV_COLS <- c("#F1F3E6", "#E2DFC2", "#D3C3A0", "#BCA88A", "#DDD8D2", "#FFFFFF"); ELEV_AT <- c(0, 300, 900, 2000, 4000, 7000)
efill <- scale_fill_gradientn(colours = ELEV_COLS, values = scales::rescale(ELEV_AT), limits = c(0, 7000), guide = "none")
# elevation scale drawn inside the map, bottom right (over India, away from the cities)
bx <- data.table(x0 = seq(73.2, 77.4, length.out = 61)[-61], x1 = seq(73.2, 77.4, length.out = 61)[-1]); bx[, e := (x0 - 73.2) / 4.2 * 7000]
p1 <- ggplot() +
  geom_polygon(data = poly_df(cn[cn$admin != "Pakistan", ]), aes(X, Y, group = grp), fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_polygon(data = poly_df(st), aes(X, Y, group = grp), fill = "#F0E442", alpha = 0.35, colour = "grey45", linewidth = 0.25) +
  geom_raster(data = RL, aes(lon, lat, fill = elev)) + efill +
  geom_raster(data = RL, aes(lon, lat, alpha = 1 - hs), fill = "grey20", show.legend = FALSE) + scale_alpha(range = c(0, 0.28)) +
  geom_polygon(data = poly_df(cn[cn$admin == "Pakistan", ]), aes(X, Y, group = grp), fill = NA, colour = "grey15", linewidth = 0.45) +
  annotate("rect", xmin = 72.75, xmax = 77.85, ymin = 23.62, ymax = 25.05, fill = "white", alpha = 0.9, colour = "grey60", linewidth = 0.2) +
  geom_rect(data = bx, aes(xmin = x0, xmax = x1, ymin = 23.98, ymax = 24.28, fill = e)) +
  annotate("rect", xmin = 73.2, xmax = 77.4, ymin = 23.98, ymax = 24.28, fill = NA, colour = "grey40", linewidth = 0.2) +
  annotate("text", x = 73.2 + c(0, 2000, 4000, 6000) / 7000 * 4.2, y = 23.8, label = c("0", "2000", "4000", "6000"), size = 2.1) +
  annotate("text", x = 75.3, y = 24.6, label = "Elevation (m)", size = 2.3) +
  new_scale_fill() +
  geom_point(data = nd, aes(lon, lat, fill = region, shape = region), size = 2.3, stroke = 0.35, colour = "grey10") +
  geom_text_repel(data = nd, aes(lon, lat, label = sub(" \\(Swat\\)", "", site)), size = 2.3, colour = "black", min.segment.length = 0.2, segment.size = 0.2,
                  segment.colour = "grey30", box.padding = 0.2, point.padding = 0.14, max.overlaps = Inf, seed = SEED, bg.color = "white", bg.r = 0.15) +
  annotate("text", x = 76.4, y = 30.15, label = "Indian Punjab\nand Haryana", size = 2.2, colour = "grey15", lineheight = 0.9) +
  scale_fill_manual(values = REGCOL, labels = REGLAB, breaks = LEG, name = "Region") +
  scale_shape_manual(values = setNames(c(21, 24, 22, 23, 25, 21), REGION_LEVELS), labels = REGLAB, breaks = LEG, name = "Region") +
  coord_quickmap(xlim = c(60.5, 78), ylim = c(23.5, 37.2), expand = FALSE) + labs(x = "Longitude (degrees E)", y = "Latitude (degrees N)") +
  theme_j() + theme(panel.grid = element_blank(), legend.position = "right", legend.justification = c(0, 0.5),
                    panel.background = element_rect(fill = "#DCEAF4", colour = NA), legend.key = element_rect(fill = NA, colour = NA),
                    legend.title = element_text(size = 8), legend.text = element_text(size = 7.5))
save_fig(p1, if (Sys.getenv("LEGEND_ASC") == "1") "Fig1_region_map_legend_ascending" else "Fig1_region_map", 174, 140)
