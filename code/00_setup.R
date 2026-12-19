# 00_setup.R  Shared settings, sourced by every script of the Manuscript_13 full study.
# DATA_DIR and OUT_DIR are passed by RUN_ME.R as command-line arguments; the defaults below are used only otherwise.
#   DATA_DIR = folder holding the data files listed in data/README.md (only read, never changed)
#   OUT_DIR  = folder where every derived file, result table and figure is written
args <- commandArgs(TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else "../data"
OUT_DIR  <- if (length(args) >= 2) args[2] else "../results"
SEED <- 20261129; set.seed(SEED)
TRAIN_YEARS <- 2003:2018; TEST_YEARS <- 2019:2025
WINTER <- c(11, 12, 1, 2); SUMMER <- 5:8
DER <- file.path(OUT_DIR, "derived_data"); RES <- file.path(OUT_DIR, "tables"); FIG <- file.path(OUT_DIR, "figures")
for (d in c(DER, RES, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(data.table) })
NCORES <- if (.Platform$OS.type == "windows") 1L else max(1L, min(4L, parallel::detectCores()))   # mclapply cannot fork on Windows
# Parallel map (added 19 Dec 2026). Linux/macOS: forked mclapply, as before. Windows cannot fork, so a socket cluster of up to
# 4 workers (physical cores minus one) is used instead; before this change Windows ran every task on one core.
# Every task sets its own seed and the workers use the same random number generator, so results do not depend on the number of workers.
USE_PSOCK <- .Platform$OS.type == "windows" || Sys.getenv("M13_FORCE_PSOCK") == "1"
NWIN <- local({ nc <- suppressWarnings(parallel::detectCores(logical = FALSE)); if (is.na(nc)) nc <- 2L; max(1L, min(4L, nc - 1L)) })
.M13_CL <- NULL
pmap <- function(X, FUN, pkgs = "data.table", mc.set.seed = TRUE, cores = NCORES) {
  if (!USE_PSOCK) return(parallel::mclapply(X, FUN, mc.cores = cores, mc.set.seed = mc.set.seed))
  if (NWIN < 2L) return(lapply(X, FUN))
  if (is.null(.M13_CL)) {
    cl <- parallel::makeCluster(NWIN); rk <- RNGkind()
    parallel::clusterCall(cl, function(p, rk) { Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1"); RNGkind(rk[1], rk[2], rk[3])
      for (q in p) suppressPackageStartupMessages(library(q, character.only = TRUE)); invisible(NULL) }, pkgs, rk)
    parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
    .M13_CL <<- cl }
  parallel::parLapplyLB(.M13_CL, X, FUN) }
# On Linux/macOS start R with OPENBLAS_NUM_THREADS=1 (RUN_ME.R sets this): multithreaded BLAS inside forked workers spins and slows the bootstrap many times over.
rd <- function(f) fread(file.path(DATA_DIR, f), showProgress = FALSE)
# Abramowitz and Stegun (1964, eq. 26.2.23) inverse-normal approximation: the group's own stdn(), vectorised, unchanged maths.
stdn <- function(p) { p <- pmin(pmax(p, 1e-6), 1 - 1e-6); q <- ifelse(p > 0.5, 1 - p, p); t <- sqrt(log(1 / q^2))
  z <- t - (2.515517 + 0.802853 * t + 0.010328 * t^2) / (1 + 1.432788 * t + 0.189269 * t^2 + 0.001308 * t^3)
  ifelse(p > 0.5, z, -z) }
# Journal figure theme (reproducible-research-figures skill): white, thin axes, light grey strips, 8 pt text
theme_j <- function(base = 8) ggplot2::theme_bw(base_size = base) + ggplot2::theme(
  panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_line(linewidth = 0.25, colour = "grey90"),
  strip.background = ggplot2::element_rect(fill = "grey92", colour = NA), axis.line = ggplot2::element_blank(),
  panel.border = ggplot2::element_rect(linewidth = 0.4, colour = "grey30"), legend.position = "bottom",
  legend.key.size = ggplot2::unit(3, "mm"), plot.title = ggplot2::element_blank(),
  axis.text = ggplot2::element_text(colour = "black"), axis.ticks = ggplot2::element_line(colour = "grey30", linewidth = 0.3))
OKABE <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
save_fig <- function(p, name, w_mm, h_mm) { f <- file.path(FIG, name)
  ggplot2::ggsave(paste0(f, ".pdf"), p, width = w_mm, height = h_mm, units = "mm", device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(f, ".png"), p, width = w_mm, height = h_mm, units = "mm", dpi = 600, device = ragg::agg_png) }
REGION_LEVELS <- c("Large plains cities", "Crop-burning plains", "Other plains towns", "Northern foothill valleys", "Coastal", "Highland and remote")
