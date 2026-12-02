## The profile of a screen along the locus (Figures 2A, 3B, 3E, 4A, 5C) and the 5-kb bins around the Nanog TSS (Figure 3C).
##
## A profile is the median of N_INTERP lines, each a linear interpolation through a random subset of the integrations,
## drawn without replacement, of subset_size(n) = floor(min(n / 3, 5 sqrt(n))) integrations (config.R); the band is a
## quantile range of those lines: 2.5-97.5% for a whole screen, 5-95% for one strand (Figure 5C).
##
## Run from the repository root:  Rscript 02_sortseq/03_profiles.R   (about 2 minutes)
## Writes results/sortseq_profiles.tsv.gz, sortseq_profiles_strand.tsv.gz, sortseq_bins.tsv
source("config.R")
source("R/sortseq_screens.R")

screens <- load_figure_screens()
seed_of <- function(key) figure_screens$seed_index[figure_screens$key == key]
grid <- seq(INTERP_WIN[1], INTERP_WIN[2], by = GRID_BP)
round4 <- function(v) { v <- round(as.numeric(v), 4); v[!is.finite(v)] <- NA; v }

## Outside the outermost integrations of a subset a line has no value (rule = 1).
interpolate <- function(d, rows) suppressWarnings(approx(d$start[rows], d$log2_MFI[rows], xout = grid, rule = 1)$y)

subset_profile <- function(d, k, probs, seed) {
  set.seed(seed)
  m <- replicate(N_INTERP, interpolate(d, sample(nrow(d), size = k, replace = FALSE)))
  data.frame(position = grid,
             lower  = round4(apply(m, 1, quantile, probs = probs[1], na.rm = TRUE, names = FALSE)),
             median = round4(apply(m, 1, median, na.rm = TRUE)),
             upper  = round4(apply(m, 1, quantile, probs = probs[2], na.rm = TRUE, names = FALSE)))
}

## Whole screens
profiles <- do.call(rbind, lapply(c("HP2396", "HP2715", "HP2396_GFP"), function(key) {
  d <- rows_in(screens[[key]], INTERP_WIN)
  k <- subset_size(nrow(d))
  cbind(screen = key, n = nrow(d), k = k, subset_profile(d, k, INTERP_BAND, SEED_FIG + SEED_OFFSET_SUBSET + seed_of(key)))
}))

## Per strand (Figure 5C)
key <- "HP2712_sl_bc"
strict <- rows_in(screens[[key]], INTERP_WIN, strict = TRUE)
profiles_strand <- do.call(rbind, lapply(c("+", "-"), function(s) {
  d <- strict[strict$strand == s, ]
  seed <- SEED_FIG + SEED_OFFSET_STRAND + 2L * seed_of(key) + (s == "-")
  k <- subset_size(nrow(d))
  cbind(screen = key, strand = s, n = nrow(d), k = k, subset_profile(d, k, STRAND_BAND, seed))
}))

## 5-kb bins that meet at BIN_CENTER, so that upstream and downstream of the TSS are separate bins (the bin that starts
## at the centre is one base wide), over the zoom window: the median score and the number of integrations per bin.
bin_breaks <- sort(unique(c(seq(BIN_CENTER + 1, LOCUS_ZOOM[2] + BIN_BP, by = BIN_BP),
                            seq(BIN_CENTER, LOCUS_ZOOM[1] - BIN_BP, by = -BIN_BP))))
binned_medians <- function(key) {
  w <- rows_in(screens[[key]], LOCUS_ZOOM)
  w <- w[is.finite(w$log2_MFI), ]
  bin <- as.integer(cut(w$start, breaks = bin_breaks, include.lowest = TRUE, right = FALSE))
  side <- ifelse(w$start - BIN_CENTER < 0, "Upstream", "Downstream")
  out <- aggregate(log2_MFI ~ bin + side, data = data.frame(bin, side, log2_MFI = w$log2_MFI),
                   FUN = function(x) c(median = median(x), n = length(x)))
  data.frame(screen = key, bin_start = bin_breaks[out$bin], bin_end = bin_breaks[out$bin + 1], side = out$side,
             median = round4(out$log2_MFI[, "median"]), n = as.integer(out$log2_MFI[, "n"]))
}
bins <- do.call(rbind, lapply(c("HP2396", "HP2715"), binned_medians))
bins <- bins[order(bins$screen != "HP2396", bins$bin_start, bins$side), ]

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
write_gz <- function(tbl, name) { con <- gzfile(results_path(name), "w"); write.table(tbl, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con) }
write_gz(profiles, "sortseq_profiles.tsv.gz")
write_gz(profiles_strand, "sortseq_profiles_strand.tsv.gz")
write.table(bins, results_path("sortseq_bins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
