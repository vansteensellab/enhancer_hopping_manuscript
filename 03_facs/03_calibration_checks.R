## How much the FACS fold changes depend on the one quantity that was not measured.
##
## Run from the repository root:  Rscript 03_facs/03_calibration_checks.R
## Writes results/facs_calibration_scenarios.csv, facs_af_scan.csv
##
## The autofluorescence of the December 2024 readings is the weak point of the calibration: the
## control line used for it (#7-3-002G, which carries HyTK in place of the enhancer) may still
## make a little mTurquoise2, and no untagged cells were recorded on those days. This script
## re-runs the whole calibration under every defensible value and prints what the fold changes do.
## Nothing here feeds a figure; the printed ranges are quoted in the notes of Table S4.

source("config.R")
source("R/facs_calibration.R")

readings <- annotate_facs_readings(read_facs_overview(FACS_WORKBOOK))
fit      <- calibrate_facs(readings)

reported <- list(list("#7", "WT -5SE (#7)"), list("#7", "2.6-kb -5SE"), list("#7", "core"),
                 list("CM2430", "core"), list("#7", "2x core"), list("CM2430", "2x core"),
                 list("CM2430", "partial -45SE"), list("#7", "<<< core"), list("CM2430", "<<< core"),
                 list("#7", "core <<<"), list("CM2430", "core <<<"), list("#7", "<<<"),
                 list("#7", ">>>"), list("CM2430", ">>>"), list("#7", "delta-5SE (#7-3)"))

scen <- facs_scenarios(readings, fit, reported)
write.csv(scen, results_path("facs_calibration_scenarios.csv"), row.names = FALSE)

scan <- as.data.frame(facs_af_scan(fit, fit$a_apr))
write.csv(scan, results_path("facs_af_scan.csv"), row.names = FALSE)

cat("Autofluorescence of December 2024 (mean over the three days) per scenario:\n")
print(unique(scen[, c("scenario", "a_dec", "a_aug", "a_apr", "g_aug", "g_apr")]), row.names = FALSE)

cat("\nThe value at which the seven shared constructs agree best:",
    facs_best_af(facs_af_scan(fit, fit$a_apr)), "\n")

## The spread across scenarios is the honest error bar on a fold change, over and above the
## clone-to-clone spread the figures show.
cat("\nFold change against the inert insert, per scenario:\n")
w <- reshape(scen[, c("scenario", "key", "vs_inert")], idvar = "key",
             timevar = "scenario", direction = "wide")
names(w) <- sub("^vs_inert\\.", "", names(w))
print(w, digits = 3, row.names = FALSE)

rng <- apply(as.matrix(w[, -1]), 1, function(v) max(v, na.rm = TRUE) / min(v, na.rm = TRUE))
cat("\nLargest ratio between scenarios, per construct:\n")
print(setNames(round(rng, 3), w$key))
