## The FACS bars of Figure 3A and Figure 5B, on the calibrated scale.
##
## Each bar is a construct level divided by the level of the bar the panel sets to 1: the inert 50-bp insert for
## Figure 3A, the unedited line (clone #7) for Figure 5B. Bars show the mean +- SD between clones; a construct with one
## clone has the SD of its repeat readings instead (sd_kind says which).
##
## Run from the repository root:  Rscript 03_facs/02_figure_values.R
## Writes results/fig3a_facs.csv, fig5b_facs.csv
source("config.R")
source("R/facs_calibration.R")

readings <- annotate_facs_readings(read_facs_overview(FACS_WORKBOOK))
fit      <- calibrate_facs(readings)
levels   <- summarize_facs(fit$readings)$constructs

sd_of <- function(series, construct) {
  d <- levels[levels$series == series & levels$construct == construct, ]
  if (d$n_clones > 1) d$sd else facs_sd_readings(fit$readings, series, construct)
}

## Figure 3A. The -5SE bar can be read two ways: pMV001 is the 2.6-kb element flipped back in by RMCE, clone #7 carries
## it at its original position; the figure draws clone #7.
fig3a_rows <- data.frame(
  id        = c("inert", "pMV001", "clone7", "m45"),
  insert    = c("inert (50-bp)", "-5SE", "-5SE", "-45SE"),
  series    = c("#7", "#7", "#7", "CM2430"),
  construct = c("inert 50 bp", "2.6-kb -5SE", "WT -5SE (#7)", "partial -45SE"),
  stringsAsFactors = FALSE)
inert_level <- facs_level(levels, "#7", "inert 50 bp")
fig3a <- do.call(rbind, lapply(seq_len(nrow(fig3a_rows)), function(i) {
  q <- fig3a_rows[i, ]
  d <- levels[levels$series == q$series & levels$construct == q$construct, ]
  data.frame(q[c("id", "insert", "construct")], level = d$level, n_clones = d$n_clones, n_readings = d$n_read,
             norm = d$level / inert_level, sd = sd_of(q$series, q$construct) / inert_level, sd_kind = d$sd_kind)
}))

## Figure 5B. The single-site labels follow the Overview sheet of the workbook: <<< is pEC002 and >>> is pEC003.
fig5b_map <- data.frame(
  label     = c("WT", "Δ-5SE", "-5SE", ">>>", "<<<", "-5SE <<<", "-5SE >>>", "<<< -5SE", ">>> -5SE"),
  construct = c("WT -5SE (#7)", "inert 50 bp", "core", ">>>", "<<<", "core <<<", "core >>>", "<<< core", ">>> core"),
  group     = c(0, 0, 0, 1, 1, 2, 2, 3, 3),                   # the groups of bars the panel separates
  stringsAsFactors = FALSE)
wt_level <- facs_level(levels, "#7", "WT -5SE (#7)")
fig5b <- do.call(rbind, lapply(seq_len(nrow(fig5b_map)), function(i) {
  k <- fig5b_map$construct[i]
  d <- levels[levels$series == "#7" & levels$construct == k, ]
  data.frame(label = fig5b_map$label[i], construct = k, n_clones = d$n_clones, n_readings = d$n_read,
             v = d$level / wt_level, sd = sd_of("#7", k) / wt_level, sd_kind = d$sd_kind, group = fig5b_map$group[i])
}))

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
write.csv(fig3a, results_path("fig3a_facs.csv"), row.names = FALSE)
write.csv(fig5b, results_path("fig5b_facs.csv"), row.names = FALSE)
print(fig3a, digits = 4, row.names = FALSE); print(fig5b, digits = 4, row.names = FALSE)
