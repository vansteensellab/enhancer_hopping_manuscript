## The numbers the sort-seq panels print: the plus- against minus-strand correlation (Figure 2C), the comparisons of two
## screens (Figures 3C and 3F), the integration counts of the panel labels (Figures 2A, 3B, 3E, 5C) and the baseline and
## maximum of the histograms of Figure 3D. Nothing here is random.
##
## Run from the repository root:  Rscript 02_sortseq/04_screen_statistics.R
## Writes results/sortseq_statistics.tsv, sortseq_counts.tsv, sortseq_histograms.tsv
source("config.R")
source("R/sortseq_screens.R")

screens <- load_figure_screens()
bins <- read.delim(results_path("sortseq_bins.tsv"), stringsAsFactors = FALSE)
fit_line <- function(x, y) unname(coef(lm(y ~ x)))

## Figure 2C: STRAND_BINS equal bins over the zoom window; the median score of the plus- and of the minus-strand
## integrations of each bin, over the bins that have both.
strand_correlation <- function(d) {
  w <- rows_in(d, LOCUS_ZOOM, strict = TRUE)
  breaks <- seq(LOCUS_ZOOM[1], LOCUS_ZOOM[2], length.out = STRAND_BINS + 1)
  per_bin <- function(s) { e <- w[w$strand == s, ]; sapply(split(e$log2_MFI, droplevels(cut(e$start, breaks, include.lowest = TRUE))), median) }
  plus <- per_bin("+"); minus <- per_bin("-")
  shared <- intersect(names(plus), names(minus))
  x <- unname(plus[shared]); y <- unname(minus[shared])
  data.frame(n = sum(complete.cases(x, y)), pearson = cor(x, y), spearman = NA_real_, slope = fit_line(x, y)[2], intercept = fit_line(x, y)[1])
}

## Figure 3C: the 5-kb bins of 03_profiles.R that both screens have, with more than one integration each.
compare_bins <- function(x, y) {
  j <- merge(bins[bins$screen == x, ], bins[bins$screen == y, ], by = c("bin_start", "side"), suffixes = c(".x", ".y"))
  j <- j[j$n.x > 1 & j$n.y > 1, ]
  data.frame(n = nrow(j), pearson = cor(j$median.x, j$median.y), spearman = cor(j$median.x, j$median.y, method = "spearman"),
             slope = fit_line(j$median.x, j$median.y)[2], intercept = fit_line(j$median.x, j$median.y)[1])
}

## Figure 3F: per position (the median where a screen has two integrations at one position) over chr6:122.3-122.9 Mb.
compare_positions <- function(x, y, window = LOCUS_WIDE) {
  medians <- function(d) { w <- rows_in(d, window); sapply(split(w$log2_MFI, w$start), median, na.rm = TRUE) }
  mx <- medians(screens[[x]]); my <- medians(screens[[y]])
  shared <- intersect(names(mx), names(my))
  a <- unname(mx[shared]); b <- unname(my[shared])
  data.frame(n = length(shared), pearson = cor(a, b), spearman = cor(a, b, method = "spearman"),
             slope = fit_line(a, b)[2], intercept = fit_line(a, b)[1])
}

statistics <- rbind(
  cbind(panel = "2C", x = "HP2396 plus strand", y = "HP2396 minus strand", strand_correlation(screens[["HP2396"]])),
  cbind(panel = "3C", x = "HP2396", y = "HP2715", compare_bins("HP2396", "HP2715")),
  cbind(panel = "3F", x = "HP2396_p3", y = "HP2396_GFP", compare_positions("HP2396_p3", "HP2396_GFP")))

## Panel labels: the distinct integration positions in chr6:122.3-122.9 Mb, per strand for Figure 5C.
n_positions <- function(key, strand = NULL) { d <- rows_in(screens[[key]], LOCUS_WIDE); if (!is.null(strand)) d <- d[d$strand == strand, ]; length(unique(d$start)) }
counts <- data.frame(
  panel  = c("2A", "3B", "3E", "5C plus", "5C minus"),
  screen = c("HP2396", "HP2715", "HP2396_GFP", "HP2712_sl_bc", "HP2712_sl_bc"),
  n      = c(n_positions("HP2396"), n_positions("HP2715"), n_positions("HP2396_GFP"), n_positions("HP2712_sl_bc", "+"), n_positions("HP2712_sl_bc", "-")))

## Figure 3D: log2 of the bootstrap mean MFI of every integration of the screen, set-aside rows included. Baseline: the
## median outside the locus; maximum: the median between chr6:122,703,000 and the TSS bin.
histogram <- function(key) {
  d <- screens[[key]]
  v <- log2(d$mean_MFI_b)
  baseline <- median(v[d$nanog_region == "Outside Nanog locus"], na.rm = TRUE)
  maximum  <- median(v[d$start > 122703000 & d$start < BIN_CENTER], na.rm = TRUE)
  data.frame(screen = key, n = length(v), baseline = baseline, maximum = maximum, fold = 2^(maximum - baseline))
}
histograms <- rbind(histogram("HP2396_mT3"), histogram("HP2396_GFP"))

write_tsv <- function(tbl, name) write.table(tbl, results_path(name), sep = "\t", quote = FALSE, row.names = FALSE)
write_tsv(statistics, "sortseq_statistics.tsv")
write_tsv(counts, "sortseq_counts.tsv")
write_tsv(histograms, "sortseq_histograms.tsv")
print(statistics, digits = 3, row.names = FALSE); print(counts, row.names = FALSE); print(histograms, digits = 4, row.names = FALSE)
