## The fold changes of every construct against the three references of Supplementary Table S4, with 95% intervals.
##
## Run from the repository root:  Rscript 03_facs/04_fold_changes.R
## Writes results/facs_fold_changes.csv (Supplementary Table S4, sheet Fold_changes)
##
## One row per construct, series and reference. `series` is the series the level comes from, or "combined" for the
## mean of the two where a construct was measured in both. The references are the unedited line (clone #7), the
## inert insert and the core; the core is a reference only within one series, because its ratio within a series
## needs no gain and so carries none of the calibration error.
##
## The 95% intervals carry the errors of the autofluorescence, of the gain and, across series, the series effect: 20,000
## draws of those error sources (seed SEED_FACS_MC), not a bootstrap of the three or four clones per construct.

source("config.R")
source("R/facs_calibration.R")

readings <- annotate_facs_readings(read_facs_overview(FACS_WORKBOOK))
fit      <- calibrate_facs(readings)
levels   <- summarize_facs(fit$readings)$constructs
spread   <- facs_variance_parts(fit)

set.seed(SEED_FACS_MC)
draws <- facs_intervals(fit, spread)

level_of <- function(series, construct) facs_level(levels, series, construct)
has <- function(series, construct) !is.na(level_of(series, construct))

WT <- "WT -5SE (#7)"; INERT <- "inert 50 bp"; CORE <- "core"
references <- c(WT, INERT, CORE)

rows <- list()
for (con in unique(levels$construct)) {
  l7 <- level_of("#7", con); lc <- level_of("CM2430", con)
  a  <- if (has("#7", con)) draws$series7[, con]
  b  <- if (has("CM2430", con)) draws$cm2430_dec[, con]
  cm <- if (has("CM2430", con)) draws$cm2430_apr[, con]
  combined_level <- if (!is.na(l7) && !is.na(lc)) (l7 + lc) / 2 else if (!is.na(l7)) l7 else lc
  combined <- if (!is.null(a) && !is.null(b)) (a + b) / 2 else if (!is.null(a)) a else b
  add <- function(series, ref, fold, num = NULL, den = NULL) {
    ## A construct against itself is exactly 1 and has no interval.
    ci <- if (!is.null(num) && con != ref) facs_ci(num / den) else c(NA_real_, NA_real_)
    rows[[length(rows) + 1L]] <<- data.frame(construct = con, series = series, reference = ref,
                                             fold = fold, lo = ci[1], hi = ci[2], stringsAsFactors = FALSE)
  }
  for (ref in c(WT, INERT)) {
    ref_level <- level_of("#7", ref); ref_draws <- draws$series7[, ref]
    if (!is.na(l7)) add("#7", ref, l7 / ref_level, a, ref_draws)
    if (!is.na(lc)) add("CM2430", ref, lc / ref_level, b, ref_draws)
    if (!is.na(combined_level) && (!is.na(l7) || !is.na(lc))) add("combined", ref, combined_level / ref_level, combined, ref_draws)
  }
  if (!is.na(l7)) add("#7", CORE, l7 / level_of("#7", CORE), a, draws$series7[, CORE])
  if (!is.na(lc)) add("CM2430", CORE, lc / level_of("CM2430", CORE), cm, draws$cm2430_apr[, CORE])
}
out <- do.call(rbind, rows)

write.csv(out, results_path("facs_fold_changes.csv"), row.names = FALSE)
