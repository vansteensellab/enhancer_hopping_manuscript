## Puts every analytical mTurquoise2 reading on one scale.
##
## The readings come from three measurement sets (August 2024, December 2024, April 2026) taken
## at different detector settings, so raw medians cannot be compared across sets. Each reading is
## converted to cal = (raw - A) / g, where A is the autofluorescence of its measurement day and g
## the gain of its set relative to December 2024, which is the reference scale. December 2024 is
## the reference because it is the only set in which the same low samples were read on three
## consecutive days, which is what makes the day-to-day shift measurable.
##
## g is estimated from the constructs that were measured in both series ("bridges"): for a shared
## construct the true level is the same, so the ratio of its corrected readings is the gain. The
## geometric mean over the bridges is used, because the gain is multiplicative.
##
## Sourced by the scripts in 03_facs. Defines functions and constants only.

library(openxlsx)

## The six measurement sheets, with the column holding the tube name and the column holding the
## median of the mTurquoise2 channel. The columns differ per sheet because the sheets were typed
## by hand on the day of the measurement.
FACS_SHEETS <- list(
  list(date = "2024-08-04", set = "Aug2024", sheet = "mv20240804_measurements", tube_col = 1, med_col = 3),
  list(date = "2024-12-17", set = "Dec2024", sheet = "mv20241217_measurements", tube_col = 1, med_col = 5),
  list(date = "2024-12-18", set = "Dec2024", sheet = "mv20241218_measurements", tube_col = 1, med_col = 6),
  list(date = "2024-12-19", set = "Dec2024", sheet = "mv20241219_measurements", tube_col = 1, med_col = 5),
  list(date = "2026-04-01", set = "Apr2026", sheet = "mv20260401_measurements", tube_col = 2, med_col = 3),
  list(date = "2026-04-02", set = "Apr2026", sheet = "mv20260402_measurements", tube_col = 2, med_col = 3))

DEC_DATES <- c("2024-12-17", "2024-12-18", "2024-12-19")

## Position-equivalent names of the constructs. The #7 series carries its cassette in the reverse
## orientation, so three plasmid pairs change places between the series: what is upstream of the
## core in one series is downstream in the other. The names below are in genomic order with the
## Nanog promoter on the right, which is how the figures label them.
FACS_MAP_7 <- c(pMV001 = "2.6-kb -5SE", pME037 = "inert 50 bp", pEC001 = "core", pEC009 = "2x core",
                pEC010 = "partial -5SE", pEC020 = "partial +60SE", pEC002 = "<<<", pEC003 = ">>>",
                pEC004 = "core <<<", pEC005 = "core >>>", pEC006 = "<<< core", pEC007 = ">>> core")
FACS_MAP_CM <- c("#01" = "core", "#02" = ">>>", "#05" = "<<< core", "#07" = "core <<<",
                 "#09" = "2x core", "#10" = "partial -5SE", "#15" = "partial -45SE", "#20" = "partial +60SE")

FACS_CONSTRUCT_ORDER <- c("WT -5SE (#7)", "2.6-kb -5SE", "core", "2x core", "partial -5SE",
                          "partial -45SE", "partial +60SE", "<<< core", ">>> core", "core <<<",
                          "core >>>", "<<<", ">>>", "inert 50 bp", "delta-5SE (#7-3)", "HyTK (#7-3-002G)")

## The bridges. CAL_BRIDGE is used to estimate the April 2026 gain; TEST_BRIDGE is held back so
## that the two constructs of interest do not help set the gain they are then measured on.
## AUG_BRIDGE is every construct shared between August and December 2024.
FACS_CAL_BRIDGE  <- c("core", ">>>", "2x core", "partial -5SE", "partial +60SE")
FACS_TEST_BRIDGE <- c("<<< core", "core <<<")
FACS_AUG_BRIDGE  <- c("WT -5SE (#7)", "2.6-kb -5SE", "core <<<", "core >>>", "<<< core",
                      ">>> core", "partial -5SE")

## The four low samples read on all three December days. All four shift the same way between days,
## which is what shows the shift is a property of the day and not of one tube. #7-3-002G alone
## fixes the level of the autofluorescence; it cannot show the shift, and high samples are too far
## above the autofluorescence to feel it.
FACS_LOW_REPEATS <- c("#7 | HyTK (#7-3-002G) | #7-3-002G", "#7 | delta-5SE (#7-3) | #7-3",
                      "#7 | <<< | 2", "#7 | inert 50 bp | 2")

UNTAGGED_AF <- 2000   # what untagged cells read at these settings on days not in the workbook

geo_mean <- function(v) exp(mean(log(v)))

## ---- reading the workbook -------------------------------------------------------------------

## Asterisks in the workbook are flags the experimenter put on a reading, not part of the number.
facs_num <- function(x) suppressWarnings(as.numeric(gsub("[*]", "", x)))

read_facs_overview <- function(path) {
  rows <- lapply(FACS_SHEETS, function(s) {
    x <- read.xlsx(path, sheet = s$sheet, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
    v <- facs_num(x[[s$med_col]])
    keep <- which(!is.na(v))
    data.frame(date = s$date, set = s$set, sheet = s$sheet, row = keep,
               cell = paste0(LETTERS[s$med_col], keep),
               tube = as.character(x[[s$tube_col]][keep]),
               raw = v[keep], stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

## ---- what each tube is ----------------------------------------------------------------------

## The tube names are free text, so the series, plasmid, clone and construct of a reading have to
## be read off them. The rules below follow the Overview sheet of the workbook. `use` marks the
## readings that are averaged; the excluded ones are kept in the table with the reason, because a
## reader should be able to see what was left out without having the workbook.
annotate_facs_readings <- function(r) {
  r$series <- ""; r$plasmid <- ""; r$clone <- ""; r$construct <- ""
  r$use <- "yes"; r$role <- "sample"; r$note <- ""
  for (i in seq_len(nrow(r))) {
    t <- r$tube[i]
    if (r$set[i] == "Apr2026") {
      if (grepl("^CM", t)) {
        ## The lines without the mTurquoise2 tag are the autofluorescence control of this set.
        r$series[i] <- "no-mTurq lines"; r$plasmid[i] <- sub("_more$", "", t)
        r$clone[i] <- sub("_more$", "", t); r$construct[i] <- "no-mTurq"; r$role[i] <- "AF control"
        if (grepl("_more$", t)) r$note[i] <- "same tube recorded longer"
      } else {
        id <- sub("_.*", "", t)
        r$series[i] <- "CM2430"; r$plasmid[i] <- paste0("pEC", sub("#", "", id))
        r$clone[i] <- sub(".*_", "", t); r$construct[i] <- FACS_MAP_CM[[id]]
      }
      next
    }
    if (t %in% c("#7", "#1", "#2")) {
      r$series[i] <- "#7"; r$plasmid[i] <- "tag only"; r$clone[i] <- t
      r$construct[i] <- if (t == "#7") "WT -5SE (#7)" else "WT -5SE, other tag clones"
    } else if (t %in% c("#7-3", "#1-5", "#2-3")) {
      r$series[i] <- "#7"; r$plasmid[i] <- "tag only"; r$clone[i] <- t
      r$construct[i] <- if (t == "#7-3") "delta-5SE (#7-3)" else "delta-5SE, other clones"
    } else if (t == "#7-3-002G") {
      r$series[i] <- "#7"; r$plasmid[i] <- "HyTK"; r$clone[i] <- t
      r$construct[i] <- "HyTK (#7-3-002G)"; r$role[i] <- "AF control"
    } else if (t == "mixed_sample") {
      r$series[i] <- "none"; r$construct[i] <- "mixture"; r$use[i] <- "no"
      r$note[i] <- "pool of several lines (population SD 1567 on a median of 2329), no single construct"
    } else if (t == "WT_cells") {
      r$series[i] <- "none"; r$plasmid[i] <- "untagged"; r$construct[i] <- "untagged WT"; r$use[i] <- "no"
      r$note[i] <- "mean = median in both channels, mCherry SD 85% of the mean: the gate seems to hold only about 2 events"
    } else {
      s <- sub("^#7-3-002G_", "", t)
      p <- sub("#.*", "", s)
      r$series[i] <- "#7"; r$plasmid[i] <- p; r$construct[i] <- FACS_MAP_7[[p]]
      if (grepl("#", s)) {
        r$clone[i] <- sub(".*#", "", s)
      } else if (p == "pMV001") {
        ## Two tubes on 4 August 2024 carry the same name and are two different clones; the tube
        ## read on 18 and 19 December may be one of them, which is why it is counted separately.
        r$clone[i] <- if (r$set[i] == "Aug2024")
          paste0("Aug tube ", sum(r$plasmid[seq_len(i)] == "pMV001" & r$set[seq_len(i)] == "Aug2024")) else "Dec tube"
      } else {
        r$clone[i] <- "2"
      }
    }
  }

  x <- grepl("pEC006#4", r$tube)
  r$use[x] <- "no"; r$note[x] <- "wrong insertion in the selection cassette"
  x <- grepl("in medium 2 days", r$tube)
  r$tube[x] <- "pEC001#1 (in medium 2 days; not passaged)"
  r$use[x] <- "no"; r$note[x] <- "off protocol (2 days in medium, not passaged); reads 16% below the same clone on 17 Dec"
  x <- r$set == "Aug2024" & r$construct %in% c("delta-5SE (#7-3)", "delta-5SE, other clones")
  r$use[x] <- "no"
  r$note[x] <- "low voltage and close to the autofluorescence: an error of 125 in A moves it by 420 on the common scale; shown, not averaged"
  x <- r$tube == "pEC020#2" & r$date == "2024-12-17"
  r$use[x] <- "no"
  r$note[x] <- "same clone reads 5494 and 5466 on the next two days; population SD 2373 against 1777-1904 for its sister clones"
  r$note[r$set == "Dec2024" & r$plasmid == "pME037" & r$date != "2024-12-17"] <-
    "clone assumed to be #2 (the footnote names only the pEC plasmids)"
  r$note[r$set == "Aug2024" & r$plasmid == "pMV001"] <-
    "two tubes with one name; two different clones"

  r$key <- paste(r$series, r$construct, r$clone, sep = " | ")
  r
}

## ---- the calibration ------------------------------------------------------------------------

## How much brighter or dimmer each December day was, from the four low samples read on all three.
facs_day_shift <- function(r) {
  m <- sapply(DEC_DATES, function(d)
    sapply(FACS_LOW_REPEATS, function(k) r$raw[r$key == k & r$date == d]))
  colMeans(m - rowMeans(m))
}

facs_af_december <- function(r) {
  a <- r$raw[r$tube == "#7-3-002G" & r$set == "Dec2024"]
  mean(a) + facs_day_shift(r)
}

## The autofluorescence of April 2026: the mean of the four lines without the tag, each averaged
## over its own readings first so that a line recorded twice does not count double.
facs_af_april <- function(r) {
  x <- r[r$role == "AF control" & r$set == "Apr2026", ]
  tapply(x$raw, x$clone, mean)
}

## Per-construct levels of a set: average the readings of a clone first, then the clones, so a
## clone measured more often does not weigh more than its sisters.
by_clone_then_construct <- function(x, value) {
  cl <- aggregate(x[[value]], by = list(construct = x$construct, clone = x$clone), FUN = mean)
  tapply(cl$x, cl$construct, mean)
}

calibrate_facs <- function(r,
                           a_dec = facs_af_december(r),
                           a_aug = NULL,
                           a_apr = mean(facs_af_april(r)),
                           cal_bridge = FACS_CAL_BRIDGE) {
  if (is.null(a_aug)) {
    v <- r$raw[r$tube == "#7-3-002G" & r$set == "Aug2024"]
    ## One reading is expected. More than one would be recycled silently below, so stop instead.
    stopifnot(length(v) == 1)
    a_aug <- v
  }
  dec <- r[r$set == "Dec2024" & r$use == "yes", ]
  dec$cor <- dec$raw - a_dec[dec$date]
  levels_dec <- by_clone_then_construct(dec, "cor")
  levels_apr <- by_clone_then_construct(r[r$series == "CM2430", ], "raw")
  levels_aug <- by_clone_then_construct(r[r$set == "Aug2024" & r$use == "yes" & r$series == "#7", ], "raw")

  g_aug_each <- (levels_aug[FACS_AUG_BRIDGE] - a_aug) / levels_dec[FACS_AUG_BRIDGE]
  g_apr_each <- (levels_apr[cal_bridge] - a_apr) / levels_dec[cal_bridge]
  g_aug <- geo_mean(g_aug_each); g_apr <- geo_mean(g_apr_each)

  r$A <- unname(ifelse(r$set == "Dec2024", a_dec[r$date], ifelse(r$set == "Aug2024", a_aug, a_apr)))
  r$g <- unname(ifelse(r$set == "Dec2024", 1, ifelse(r$set == "Aug2024", g_aug, g_apr)))
  r$cal <- (r$raw - r$A) / r$g

  list(readings = r, a_dec = a_dec, a_aug = a_aug, a_apr = a_apr,
       g_aug = g_aug, g_apr = g_apr, g_aug_each = g_aug_each, g_apr_each = g_apr_each,
       levels_dec = levels_dec, levels_apr = levels_apr, levels_aug = levels_aug)
}

## ---- levels per clone and per construct -----------------------------------------------------

summarize_facs <- function(r) {
  x <- r[r$use == "yes" & r$role == "sample", ]
  per_clone <- do.call(rbind, lapply(
    split(x, paste(x$series, x$construct, x$clone, sep = "\r")), function(d)
      data.frame(series = d$series[1], construct = d$construct[1], clone = d$clone[1],
                 level = mean(d$cal), n_read = nrow(d), stringsAsFactors = FALSE)))
  rownames(per_clone) <- NULL
  per_construct <- do.call(rbind, lapply(
    split(per_clone, paste(per_clone$series, per_clone$construct, sep = "\r")), function(d)
      data.frame(series = d$series[1], construct = d$construct[1], n_clones = nrow(d),
                 n_read = sum(d$n_read), level = mean(d$level),
                 ## One clone has no spread between clones; its own readings are used instead and
                 ## the kind of SD is written next to the number so the two are never mixed up.
                 sd = if (nrow(d) > 1) sd(d$level) else NA_real_,
                 sd_kind = if (nrow(d) > 1) "between clones" else "between readings",
                 stringsAsFactors = FALSE)))
  rownames(per_construct) <- NULL
  ord <- order(match(per_construct$construct, FACS_CONSTRUCT_ORDER), per_construct$series)
  list(clones = per_clone[order(match(per_clone$construct, FACS_CONSTRUCT_ORDER), per_clone$series, per_clone$clone), ],
       constructs = per_construct[ord, ])
}

facs_level <- function(sm, series, construct) {
  v <- sm$level[sm$series == series & sm$construct == construct]
  if (length(v)) v else NA_real_
}

## The spread of the readings of one line, for the lines of which only one clone exists.
facs_sd_readings <- function(r, series, construct) {
  x <- r[r$use == "yes" & r$role == "sample" & r$series == series & r$construct == construct, ]
  sd(x$cal)
}

## ---- how much of the spread is measurement and how much is clone ---------------------------

## Two sources are separated: repeats of the same clone on different days within a set
## (measurement), and different clones of one construct on one day (clone-to-clone). Both are
## taken on the log2 scale, and split at 2,000 units because the dim samples sit close enough to
## the autofluorescence for its error to matter.
facs_variance_parts <- function(res) {
  x <- res$readings
  x <- x[x$use == "yes" & x$role == "sample" & x$cal > 0, ]
  x$l <- log2(x$cal)
  not_aug <- x[x$set != "Aug2024", ]        # August is a single day, so it has no repeats
  technical <- do.call(rbind, lapply(split(not_aug, paste(not_aug$key, not_aug$set)), function(d)
    if (nrow(d) > 1 && d$clone[1] != "not recorded")
      data.frame(set = d$set[1], construct = d$construct[1], lev = mean(d$cal), n = nrow(d), v = var(d$l)) else NULL))
  biological <- do.call(rbind, lapply(split(x, paste(x$date, x$series, x$construct)), function(d) {
    d <- d[d$clone != "not recorded", ]
    if (nrow(d) > 2)
      data.frame(date = d$date[1], set = d$set[1], construct = d$construct[1], lev = mean(d$cal), n = nrow(d), v = var(d$l)) else NULL
  }))
  pooled <- function(d) sqrt(sum(d$v * (d$n - 1)) / sum(d$n - 1))
  list(technical = technical, biological = biological,
       sd_tec_hi = pooled(technical[technical$lev >= 2000, ]),
       sd_tec_lo = pooled(technical[technical$lev < 2000, ]),
       sd_bio_hi = pooled(biological[biological$lev >= 2000, ]),
       sd_bio_lo = pooled(biological[biological$lev < 2000, ]))
}

## ---- intervals ------------------------------------------------------------------------------

## The error bars are not a bootstrap of the readings: with three or four clones per construct a
## bootstrap would be coarser than the quantity it estimates. Instead the known error sources are
## drawn from: the clone-to-clone spread, the error of the December autofluorescence, the error of
## the April autofluorescence, the error of the gain (as a t distribution on its own degrees of
## freedom), and, for the CM2430 series put on the December scale, the series effect.
facs_intervals <- function(res, vp, n_draw = 20000L) {
  sm <- summarize_facs(res$readings)$constructs
  ## The deviates are drawn one per row, so the row order decides which deviate a construct gets.
  ## It is pinned to the order the published intervals were drawn in, which is alphabetical by
  ## series and construct; reordering the table would change the intervals within Monte-Carlo noise.
  sm <- sm[order(paste(sm$series, sm$construct)), ]
  s7 <- sm[sm$series == "#7", ]; sc <- sm[sm$series == "CM2430", ]
  se7 <- ifelse(s7$level >= 2000, vp$sd_bio_hi, vp$sd_bio_lo) / sqrt(s7$n_clones)
  sec <- ifelse(sc$level >= 2000, vp$sd_bio_hi, vp$sd_bio_lo) / sqrt(sc$n_clones)
  a002 <- res$readings$raw[res$readings$tube == "#7-3-002G" & res$readings$set == "Dec2024"] - res$a_dec[DEC_DATES]
  sd_a_dec <- sd(a002) / sqrt(length(a002))
  lines26 <- facs_af_april(res$readings)
  sd_a_apr <- sd(lines26) / sqrt(length(lines26))
  sd_lambda <- sd(log2(res$g_apr_each))     # the calibrators' own spread: series plus construct effects
  se_g <- sd_lambda / sqrt(length(res$g_apr_each))

  y_apr <- res$levels_apr[sc$construct]
  d_cal <- res$levels_dec[names(res$g_apr_each)]
  y_cal <- res$levels_apr[names(res$g_apr_each)]
  draws7 <- matrix(NA_real_, n_draw, nrow(s7), dimnames = list(NULL, s7$construct))
  draws_apr <- matrix(NA_real_, n_draw, nrow(sc), dimnames = list(NULL, sc$construct))
  draws_dec <- draws_apr
  for (b in seq_len(n_draw)) {
    d_a <- rnorm(1, 0, sd_a_dec)
    a26 <- rnorm(1, res$a_apr, sd_a_apr)
    g <- geo_mean((y_cal - a26) / (d_cal - d_a)) * 2^(rt(1, length(d_cal) - 1) * se_g)
    draws7[b, ] <- (s7$level - d_a) * 2^rnorm(nrow(s7), 0, se7)
    ## Ratios within the CM2430 series need no gain, so they are drawn in 2026 units.
    draws_apr[b, ] <- (y_apr - a26) * 2^rnorm(nrow(sc), 0, sec)
    draws_dec[b, ] <- draws_apr[b, ] / g * 2^rnorm(nrow(sc), 0, sd_lambda)
  }
  list(series7 = draws7, cm2430_apr = draws_apr, cm2430_dec = draws_dec, s7 = s7, cm = sc)
}

facs_ci <- function(v) quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)

## ---- what the August 2024 autofluorescence would be under another December value ------------

## August and December 2024 share eight constructs, so their raw readings lie on a straight line.
## The line is fitted with weights 1/y^2 because the error of a reading grows with the reading.
## Reading the line at a December raw value gives the August reading at the same true level, which
## is how the August autofluorescence is moved when the December one is changed in a scenario.
facs_aug_line <- function(r, fit) {
  shared <- c(FACS_AUG_BRIDGE, "delta-5SE (#7-3)")
  ## The August delta-5SE reading is excluded from the averaged levels (too close to the
  ## autofluorescence) but it is the lowest point of the line and so the most informative here.
  y <- c(fit$levels_aug[FACS_AUG_BRIDGE],
         "delta-5SE (#7-3)" = r$raw[r$tube == "#7-3" & r$set == "Aug2024"])[shared]
  x <- unname(fit$levels_dec[shared] + mean(fit$a_dec))
  y <- unname(y)
  lm(y ~ x, weights = 1 / y^2)
}

facs_aug_af_at <- function(line, a_dec_level) unname(predict(line, data.frame(x = a_dec_level)))

## ---- scenarios ------------------------------------------------------------------------------

## If the December autofluorescence were right, the seven shared constructs would all give the
## same gain. Scanning it and watching the spread of the seven therefore locates it, as far as
## these data can: only the dim shared constructs feel the autofluorescence at all, so the
## minimum is shallow and this is a consistency check, not a measurement.
facs_af_scan <- function(fit, a_apr, grid = seq(1200, 2500, 10)) {
  shared <- c(FACS_CAL_BRIDGE, FACS_TEST_BRIDGE)
  y <- fit$levels_apr[shared] - a_apr
  raw_dec <- fit$levels_dec[shared] + mean(fit$a_dec)
  t(vapply(grid, function(a) {
    rr <- log2(y / (raw_dec - a))
    c(a_dec = a, g = 2^mean(rr), sd = sd(rr))
  }, numeric(3)))
}

facs_best_af <- function(scan) scan[which.min(scan[, "sd"]), "a_dec"]

## The December autofluorescence is the one quantity that is assumed rather than measured: the
## control line used for it still carries a trace of signal, and no untagged cells were recorded
## on those days. The scenarios below re-run the whole calibration under the plausible values, so
## that the figures can state how far the fold changes move. Scenario A is the one the figures use.
facs_scenarios <- function(r, fit, constructs) {
  shift <- facs_day_shift(r)
  line <- facs_aug_line(r, fit)
  lines26 <- facs_af_april(r)
  pure_gain <- geo_mean(fit$levels_apr[c(FACS_CAL_BRIDGE, FACS_TEST_BRIDGE)] /
                        (fit$levels_dec[c(FACS_CAL_BRIDGE, FACS_TEST_BRIDGE)] + mean(fit$a_dec)))
  defs <- list(
    list("A. Primary", "the HyTK line is the autofluorescence in 2024 (per day); the mean of the four untagged lines in 2026", fit),
    list("B. Best fit of the bridge", "the December autofluorescence at which the 2026 bridge scatters least",
         calibrate_facs(r, a_dec = facs_best_af(facs_af_scan(fit, fit$a_apr)) + shift)),
    list("C. Same gain for autofluorescence and signal",
         "December autofluorescence = the 2026 value divided by the pure gain, so the HyTK line keeps real signal",
         calibrate_facs(r, a_dec = fit$a_apr / pure_gain + shift,
                        a_aug = facs_aug_af_at(line, fit$a_apr / pure_gain))),
    list("D. Untagged cells",
         "untagged cells read about 2,000 at these settings on days that are not in the workbook",
         calibrate_facs(r, a_dec = UNTAGGED_AF + shift, a_aug = facs_aug_af_at(line, UNTAGGED_AF))),
    list("E. 2026 autofluorescence low", "the dimmest untagged line", calibrate_facs(r, a_apr = min(lines26))),
    list("F. 2026 autofluorescence high", "the brightest untagged line", calibrate_facs(r, a_apr = max(lines26))),
    list("G. Four calibrators", "only pEC01, pEC02, pEC09 and pEC20 bridge the series",
         calibrate_facs(r, cal_bridge = c("core", ">>>", "2x core", "partial +60SE"))),
    list("H. Seven calibrators", "the two held-back constructs bridge as well",
         calibrate_facs(r, cal_bridge = c(FACS_CAL_BRIDGE, FACS_TEST_BRIDGE))))
  do.call(rbind, lapply(defs, function(d) {
    sm <- summarize_facs(d[[3]]$readings)$constructs
    inert <- facs_level(sm, "#7", "inert 50 bp")
    wt <- facs_level(sm, "#7", "WT -5SE (#7)")
    lv <- vapply(constructs, function(k) facs_level(sm, k[[1]], k[[2]]), numeric(1))
    data.frame(scenario = d[[1]], why = d[[2]],
               a_dec = round(mean(d[[3]]$a_dec)), a_aug = round(d[[3]]$a_aug),
               a_apr = round(d[[3]]$a_apr), g_aug = round(d[[3]]$g_aug, 3), g_apr = round(d[[3]]$g_apr, 3),
               key = vapply(constructs, function(k) paste0(k[[2]], " [", k[[1]], "]"), character(1)),
               level = lv, vs_inert = lv / inert, vs_wt = lv / wt, stringsAsFactors = FALSE)
  }))
}
