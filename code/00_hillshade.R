# 00_hillshade.R  Background relief for the maps: AWS Terrain Tiles (terrarium encoding, zoom 7, about 1 km; Mapzen/AWS Open Data,
# built from SRTM and other public DEMs), decoded to elevation, resampled to a 0.02 degree lon/lat grid, and shaded with a light
# source from the north-west (azimuth 315 degrees, altitude 45 degrees). Writes derived_data/relief_pakistan.csv.gz. Needs internet once.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
options(timeout = max(1800, getOption("timeout")))
safe_download <- function(url, f, tries = 4) {
  for (k in seq_len(tries)) {
    ok <- tryCatch({ download.file(url, f, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && file.exists(f) && file.size(f) > 0) return(invisible(TRUE))
    if (file.exists(f)) file.remove(f); message("download retry ", k, ": ", basename(url)); Sys.sleep(5)
  }
  stop("download failed after ", tries, " tries: ", url) }
pre <- file.path(DATA_DIR, "relief_pakistan.csv.gz")
if (file.exists(pre)) { file.copy(pre, file.path(DER, "relief_pakistan.csv.gz"), overwrite = TRUE); message("relief grid taken from ", pre, " (terrain tile download skipped)"); quit(save = "no") }
suppressPackageStartupMessages(library(png))
z <- 7; n <- 2^z
tx <- function(lon) floor((lon + 180) / 360 * n); ty <- function(lat) floor((1 - log(tan(lat * pi / 180) + 1 / cos(lat * pi / 180)) / pi) / 2 * n)
tmp <- file.path(tempdir(), "terrarium"); dir.create(tmp, showWarnings = FALSE)
xs <- tx(60.5):tx(78); ys <- ty(37.2):ty(23.5)
E <- matrix(NA_real_, length(ys) * 256, length(xs) * 256)
for (i in seq_along(xs)) for (j in seq_along(ys)) {
  f <- file.path(tmp, sprintf("%d_%d_%d.png", z, xs[i], ys[j]))
  if (!file.exists(f)) safe_download(sprintf("https://s3.amazonaws.com/elevation-tiles-prod/terrarium/%d/%d/%d.png", z, xs[i], ys[j]), f)
  im <- readPNG(f) * 255; E[(j - 1) * 256 + 1:256, (i - 1) * 256 + 1:256] <- im[, , 1] * 256 + im[, , 2] + im[, , 3] / 256 - 32768 }
px_lon <- function(px) (xs[1] * 256 + px - 0.5) / (n * 256) * 360 - 180
px_lat <- function(py) { yy <- (ys[1] * 256 + py - 0.5) / (n * 256); atan(sinh(pi * (1 - 2 * yy))) * 180 / pi }
G <- CJ(lon = round(seq(60.5, 78, 0.02), 2), lat = round(seq(23.5, 37.2, 0.02), 2))
ilon <- approx(px_lon(seq_len(ncol(E))), seq_len(ncol(E)), G$lon, rule = 2)$y; ilat <- approx(px_lat(seq_len(nrow(E))), seq_len(nrow(E)), G$lat, rule = 2)$y
G[, elev := E[cbind(round(ilat), round(ilon))]]; G[elev < 0, elev := 0]
M <- dcast(G, lat ~ lon, value.var = "elev"); lat <- M$lat; Z <- as.matrix(M[, -1])       # rows = lat (south to north), cols = lon
dx <- 0.02 * 111320 * cos(lat * pi / 180); dy <- 0.02 * 110570
zx <- (cbind(Z[, -1], Z[, ncol(Z)]) - cbind(Z[, 1], Z[, -ncol(Z)])) / (2 * dx)
zy <- (rbind(Z[-1, ], Z[nrow(Z), ]) - rbind(Z[1, ], Z[-nrow(Z), ])) / (2 * dy)
az <- 315 * pi / 180; alt <- 45 * pi / 180; slope <- atan(sqrt(zx^2 + zy^2)); aspect <- atan2(-zx, -zy)
hs <- pmax(0, sin(alt) * cos(slope) + cos(alt) * sin(slope) * cos(az - aspect))
G <- merge(G, data.table(lat = rep(lat, ncol(Z)), lon = rep(round(as.numeric(colnames(Z)), 2), each = nrow(Z)), hs = as.vector(hs)), by = c("lat", "lon"))
suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)
land <- st_as_sf(rnaturalearthdata::countries50); st_crs(land) <- NA; land <- st_union(st_make_valid(land[land$continent == "Asia", ]))
G[, land := lengths(st_intersects(st_as_sf(G, coords = c("lon", "lat")), land)) > 0]
G[, `:=`(lon = round(lon, 2), lat = round(lat, 2))]
fwrite(G, file.path(DER, "relief_pakistan.csv.gz")); cat("relief grid", nrow(G), "cells; elevation range", range(G$elev), "\n")
