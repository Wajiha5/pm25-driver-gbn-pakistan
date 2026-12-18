# 00_altitude.R  Altitude of the 41 places from SRTM (NASA SRTM v3, 1 arc-second resampled to 3 arc-second "skadi" tiles,
# public AWS Terrain Tiles bucket s3://elevation-tiles-prod/skadi/, no login).
# Why: the region rules need altitude (hill and valley sites trap pollution differently from the plains).
# Output: places_41_altitude.csv with the point elevation, the median within 10 km (less sensitive to one pixel),
# the relief within 10 km (max - min: how hilly the surroundings are) and the median over the city's CAMS 0.75 deg cell.
# Usage: Rscript 00_altitude.R DATA_DIR OUT_DIR   (SRTM tiles, about 350 MB, are downloaded once into OUT_DIR/srtm_tiles)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
options(timeout = max(1800, getOption("timeout")))
safe_download <- function(url, f, tries = 4) {
  for (k in seq_len(tries)) {
    ok <- tryCatch({ download.file(url, f, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && file.exists(f) && file.size(f) > 0) return(invisible(TRUE))
    if (file.exists(f)) file.remove(f); message("download retry ", k, ": ", basename(url)); Sys.sleep(5)
  }
  stop("download failed after ", tries, " tries: ", url) }
places <- read.csv(file.path(DATA_DIR, "places_41_with_cells.csv")); tdir <- file.path(OUT_DIR, "srtm_tiles")
out <- file.path(DER, "places_41_altitude.csv")
dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
pre <- file.path(DATA_DIR, "places_41_altitude.csv")
if (file.exists(pre)) { file.copy(pre, out, overwrite = TRUE); message("altitude taken from ", pre, " (SRTM download skipped)"); quit(save = "no") }
cache <- new.env()
tile <- function(la, lo) {
  nm <- sprintf("N%02dE%03d", la, lo); if (!is.null(cache[[nm]])) return(cache[[nm]])
  f <- file.path(tdir, paste0(nm, ".hgt.gz"))
  if (!file.exists(f)) safe_download(sprintf("https://s3.amazonaws.com/elevation-tiles-prod/skadi/N%02d/%s.hgt.gz", la, nm), f)
  con <- gzfile(f, "rb"); v <- readBin(con, "integer", n = 3601^2, size = 2, signed = TRUE, endian = "big"); close(con)
  n <- as.integer(round(sqrt(length(v)))); v[v < -1000] <- NA
  m <- matrix(v, n, n, byrow = TRUE); cache[[nm]] <- m; m }
elev <- function(la, lo) mapply(function(a, b) { m <- tile(floor(a), floor(b)); n <- nrow(m)
  m[round((floor(a) + 1 - a) * (n - 1)) + 1, round((b - floor(b)) * (n - 1)) + 1] }, la, lo)
disc <- function(la, lo, km, step = 0.01) { g <- expand.grid(a = seq(-km/111, km/111, step), b = seq(-km/(111*cos(la*pi/180)), km/(111*cos(la*pi/180)), step))
  g <- g[(g$a*111)^2 + (g$b*111*cos(la*pi/180))^2 <= km^2, ]; elev(la + g$a, lo + g$b) }
res <- do.call(rbind, lapply(seq_len(nrow(places)), function(i) { p <- places[i, ]
  d <- disc(p$lat, p$lon, 10); g <- expand.grid(a = seq(-0.375, 0.35, 0.025), b = seq(-0.375, 0.35, 0.025))
  data.frame(site = p$site, lat = p$lat, lon = p$lon, elev_point_m = elev(p$lat, p$lon),
             elev_median_10km_m = round(median(d, na.rm = TRUE)), relief_10km_m = max(d, na.rm = TRUE) - min(d, na.rm = TRUE),
             elev_median_cams_cell_m = round(median(elev(p$cams_lat + g$a, p$cams_lon + g$b), na.rm = TRUE))) }))
write.csv(res, out, row.names = FALSE); print(res)
