## The screens the sort-seq figure tables are made of, and the helper that selects their rows. Sourced after config.R;
## reads the tables of 02_sortseq/02_locus_tables.R.
##
## seed_index is part of the result: every random draw of a screen is seeded with SEED_FIG + an offset for the kind of
## draw + seed_index. The values are those of the original run, which drew more screens than the paper shows; they are
## kept so that the profiles are the published ones.
figure_screens <- data.frame(
  key         = c("HP2396",          "HP2715",          "HP2396_GFP",       "HP2396_p3",        "HP2396_mT3",          "HP2712_sl_bc"),
  seed_index  = c(1L,                2L,                14L,                4L,                 5L,                    10L),
  locus_table = c("HP2396_pools1-3", "HP2715_pools1-3", "HP2396_pool3_GFP", "HP2396_pools1-3",  "HP2396_pool3_round2", "HP2712_slanted"),
  pool        = c("",                "",                "",                 "HP2396#3-mT_rep1", "",                    ""),
  baseline_corrected = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE)

## HP2712 (Figure 5C) is put on the common baseline of BASELINE_REFERENCE_POOLS: the offset between its baseline and
## the reference (both with the autofluorescence taken off) is subtracted from every score and bound. Its baseline is
## shifted, which is attributed to cell culture and not to the construct.
baseline_correct <- function(d, reference) {
  af <- AUTOFLUORESCENCE_MTURQ
  offset <- (unique(d$median_MFI_s) - af) - reference
  stopifnot(length(offset) == 1)
  for (column in c("mean_MFI", "MFI_lower_b", "MFI_upper_b")) d[[column]] <- d[[column]] - offset
  d$median_MFI_s <- reference + af
  response <- function(mfi) suppressWarnings(log2(mfi - af) - log2(reference))
  d$log2_MFI   <- response(d$mean_MFI)
  d$log2_lower <- response(d$MFI_lower_b)
  d$log2_upper <- response(d$MFI_upper_b)
  d
}

## Every screen with all its rows and a column `kept` (not set aside), in the order of figure_screens.
load_figure_screens <- function() {
  files <- list.files(RESULTS_DIR, pattern = "^sortseq_locus_.*\\.tsv$", full.names = TRUE)
  stopifnot("run 02_sortseq/02_locus_tables.R first" = length(files) > 0)
  loci <- lapply(files, read.delim, stringsAsFactors = FALSE, colClasses = c(set_aside = "character"))
  names(loci) <- vapply(loci, function(x) x$screen[1], "")

  pool_baseline <- unique(do.call(rbind, lapply(loci, function(x) x[, c("HP", "median_MFI_s")])))
  offset_to_zero <- setNames(pool_baseline$median_MFI_s - AUTOFLUORESCENCE_MTURQ, pool_baseline$HP)
  reference <- median(offset_to_zero[BASELINE_REFERENCE_POOLS])

  tables <- lapply(seq_len(nrow(figure_screens)), function(i) {
    spec <- figure_screens[i, ]
    d <- loci[[spec$locus_table]]
    if (nzchar(spec$pool)) d <- d[d$HP == spec$pool, ]
    d$kept <- d$set_aside == ""
    if (spec$baseline_corrected) d <- baseline_correct(d, reference)
    d
  })
  setNames(tables, figure_screens$key)
}

## The drawn rows of a screen on chr6 inside a window.
rows_in <- function(d, window, strict = FALSE) {
  inside <- if (strict) d$start > window[1] & d$start < window[2] else d$start >= window[1] & d$start <= window[2]
  d[d$kept & d$chr == "chr6" & inside, ]
}
