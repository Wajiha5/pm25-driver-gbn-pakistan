# 01_regions.R  Region types by written rules, plus a k-means check on the same traits.
# Nodes: one city per CAMS 0.75 deg cell (cities sharing a cell carry identical CAMS values); the most populous city keeps the cell.
# Rules, applied in this order (the first rule that fits wins). Traits use no PM2.5 at all, so the grouping cannot be circular:
#   1 Coastal                    city within 50 km of the sea coast (Natural Earth 1:50m coastline)
#   2 Highland and remote        altitude 1000 m or more (SRTM; UNEP-WCMC mountain class boundary, Kapos et al. 2000)
#   3 Northern foothill valleys  altitude 300-1000 m (Potohar plateau and Peshawar valley edge, under the hills)
#   4 Large plains cities        population 1 million or more (PBS Census 2017), below 300 m
#   5 Crop-burning plains        Oct-Nov MODIS fire density within 50 km (2003-2018 mean) at or above the median of the remaining plains towns
#   6 Other plains towns         the rest
# Check: k-means (k = 6, 200 starts) on the same five traits, standardised; agreement by adjusted Rand index.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(sf); library(rnaturalearthdata) })
pl <- fread(file.path(DATA_DIR, "places_41_with_cells.csv")); alt <- fread(file.path(DER, "places_41_altitude.csv"))
pl <- merge(pl, alt[, .(site, elev_point_m, elev_median_10km_m, relief_10km_m)], by = "site")
# City population: PBS Census 2017 final results, Table-2 (urban localities; city municipal unit + same-city cantonments), file of 13 Dec 2026
# (places_41_census2017_city_population.csv, see its README). The earlier population column (source unknown) is kept as population_old.
# Gilgit is not in the PBS 2017 tables; it is classed by altitude (highland) before population is used, and it is alone in its CAMS cell,
# so its old value (216,760) is used only for the k-means log(population) trait, and population_source says so.
cen <- fread(file.path(DATA_DIR, "places_41_census2017_city_population.csv"))[, .(site, census2017_city_population)]
pl <- merge(pl, cen, by = "site", all.x = TRUE); setnames(pl, "population", "population_old")
pl[, population := as.numeric(census2017_city_population)]
pl[, population_source := fifelse(is.na(population), "old value (not in PBS 2017 tables; k-means only)", "PBS Census 2017")]
pl[is.na(population), population := population_old]
# Oct-Nov MODIS fire density within 50 km (fires per 1000 km2 per season), training years only
f <- rd("firms_pk_daily_025deg.csv.gz")[source == "MODIS"]; f[, date := as.IDate(date_pkt)]
f <- f[month(date) %in% 10:11 & year(date) %in% TRAIN_YEARS]
hav <- function(la1, lo1, la2, lo2) { r <- pi / 180; 2 * 6371 * asin(sqrt(sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2)) }
# distance to the coast: great-circle distance to the nearest vertex of the Natural Earth 1:50m coastline (vertices densified to <= 2 km)
cc <- as.data.table(st_coordinates(st_geometry(rnaturalearthdata::coastline50)))
cc <- cc[X > 55 & X < 80 & Y > 18 & Y < 30]; grp <- names(cc)[3]
cc <- cc[, { k <- .N; if (k < 2) .(X = X, Y = Y) else { m <- pmax(1, ceiling(sqrt(diff(X)^2 + diff(Y)^2) / 0.02))
  .(X = c(unlist(lapply(seq_len(k - 1), function(j) seq(X[j], X[j + 1], length.out = m[j] + 1)[-(m[j] + 1)])), X[k]),
    Y = c(unlist(lapply(seq_len(k - 1), function(j) seq(Y[j], Y[j + 1], length.out = m[j] + 1)[-(m[j] + 1)])), Y[k])) } }, by = grp]
cc <- as.matrix(cc[, .(X, Y)])
pl[, coast_km := sapply(seq_len(.N), function(i) min(hav(lat[i], lon[i], cc[, "Y"], cc[, "X"])))]
pl[, fire_octnov := sapply(seq_len(.N), function(i) sum(f$n_fires[hav(lat[i], lon[i], f$lat, f$lon) <= 50]) / length(TRAIN_YEARS) / (pi * 50^2 / 1000))]
# one city per CAMS cell
pl[, cell := paste(cams_lat, cams_lon)]; setorder(pl, -population)
pl[, keep := !duplicated(cell)]
nodes <- pl[keep == TRUE]
nodes[, region := fcase(coast_km <= 50, "Coastal", elev_point_m >= 1000, "Highland and remote",
                        elev_point_m >= 300, "Northern foothill valleys", population >= 1e6, "Large plains cities", default = NA_character_)]
thr <- median(nodes[is.na(region), fire_octnov])
nodes[is.na(region), region := fifelse(fire_octnov >= thr, "Crop-burning plains", "Other plains towns")]
nodes[, region := factor(region, levels = REGION_LEVELS)]
# k-means check on the same traits
X <- scale(nodes[, .(elev = elev_point_m, relief = log1p(relief_10km_m), coast = log1p(coast_km), pop = log(population), fire = log1p(fire_octnov))])
set.seed(SEED); km <- kmeans(X, centers = 6, nstart = 200, iter.max = 100)
nodes[, kmeans_cluster := km$cluster]
ari <- function(a, b) { t <- table(a, b); n <- sum(t); s <- function(x) sum(choose(x, 2))
  e <- s(rowSums(t)) * s(colSums(t)) / choose(n, 2); (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e) }
ARI <- ari(nodes$region, nodes$kmeans_cluster)
cat(sprintf("Crop-fire threshold: %.2f fires per 1000 km2 per Oct-Nov season\nAdjusted Rand index rules vs k-means: %.2f\n", thr, ARI))
print(table(nodes$region, nodes$kmeans_cluster))
out <- pl[, .(site, province, lat, lon, population, population_source, population_old, elev_point_m, relief_10km_m, coast_km = round(coast_km, 1), fire_octnov = round(fire_octnov, 2),
              cams_lat, cams_lon, kept_as_node = keep, cams_cell_shared_with)]
out <- merge(out, nodes[, .(site, region, kmeans_cluster)], by = "site", all.x = TRUE); setorder(out, region, -population)
fwrite(out, file.path(DER, "regions_rule_based.csv"))
fwrite(data.table(item = c("crop_fire_threshold_per1000km2", "adjusted_rand_index_rules_vs_kmeans", "n_nodes"), value = c(round(thr, 3), round(ARI, 3), nrow(nodes))),
       file.path(RES, "T0_region_rule_summary.csv"))
print(out[kept_as_node == TRUE, .(site, region, elev_point_m, coast_km, population, fire_octnov, kmeans_cluster)])
