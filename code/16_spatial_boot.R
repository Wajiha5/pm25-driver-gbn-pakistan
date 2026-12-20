# 16_spatial_boot.R  Check of the bootstrap intervals for spatial dependence (added 20 Dec 2026). 04_bn.R resamples blocks of
#   city x season-year; neighbouring cities move together (residual Moran's I, 15_moran.R), so here each block is a whole
#   season-year with ALL cities of the region together, which keeps the between-city dependence inside each block.
#   Same networks, same 200 replicates, same seeds; only the block definition changes.
# Usage: Rscript 16_spatial_boot.R DATA_DIR OUT_DIR     Output: tables/T8_effects_spatial_block_bootstrap.csv
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "00_bnfuns.R"))
nodes <- fread(file.path(DER, "regions_rule_based.csv"))[kept_as_node == TRUE, .(site, region)]
d <- build_panel(file.path(DER, "z_cams_daily.csv.gz"), "z_kcgmd", nodes$site); d <- merge(d, nodes, by = "site")
V <- c("PM", "Lag", DRV); RNGkind("L'Ecuyer-CMRG"); out <- list()
for (r in intersect(REGION_LEVELS, unique(d$region))) for (s in c("winter", "summer")) {
  tr <- d[region == r & season == s & sy %in% TRAIN_YEARS]
  bb <- boot_bn(tr, V, as.character(tr$sy), B)
  out[[length(out) + 1]] <- data.table(region = r, season = s, driver = c("Lag", DRV), p_link_spatial = c(bb$lp),
    total_effect = bb$te, lo95_spatial = bb$lo, hi95_spatial = bb$hi); cat(r, s, "done\n") }
fwrite(rbindlist(out), file.path(RES, "T8_effects_spatial_block_bootstrap.csv"))
