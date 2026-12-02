## Puts every analytical mTurquoise2 reading on the December 2024 scale (the calibration is in R/facs_calibration.R).
##
## Run from the repository root:  Rscript 03_facs/01_calibrate.R
## Reads data/facs_measurement_overview.xlsx
## Writes results/facs_readings.csv, facs_levels_clone.csv, facs_levels_construct.csv, facs_calibration.csv

source("config.R")
source("R/facs_calibration.R")

readings <- annotate_facs_readings(read_facs_overview(FACS_WORKBOOK))
fit      <- calibrate_facs(readings)
levels   <- summarize_facs(fit$readings)
spread   <- facs_variance_parts(fit)

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

write.csv(fit$readings[, c("date", "set", "sheet", "cell", "tube", "series", "plasmid", "clone",
                           "construct", "role", "use", "raw", "A", "g", "cal", "note")],
          results_path("facs_readings.csv"), row.names = FALSE)
write.csv(levels$clones,     results_path("facs_levels_clone.csv"),     row.names = FALSE)
write.csv(levels$constructs, results_path("facs_levels_construct.csv"), row.names = FALSE)

## The constants of the calibration, so that a reader can redo any single reading by hand.
constants <- data.frame(
  quantity = c(paste0("A, ", DEC_DATES), "A, 2024-08-04", "A, April 2026",
               "gain, August 2024", "gain, April 2026",
               "SD of the log2 gain between calibrators",
               "SD, measurement, level >= 2000", "SD, measurement, level < 2000",
               "SD, between clones, level >= 2000", "SD, between clones, level < 2000"),
  value = c(unname(fit$a_dec[DEC_DATES]), fit$a_aug, fit$a_apr, fit$g_aug, fit$g_apr,
            sd(log2(fit$g_apr_each)),
            spread$sd_tec_hi, spread$sd_tec_lo, spread$sd_bio_hi, spread$sd_bio_lo),
  stringsAsFactors = FALSE)
write.csv(constants, results_path("facs_calibration.csv"), row.names = FALSE)
