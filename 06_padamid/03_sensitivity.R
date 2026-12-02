## How far the two things this analysis does that its description does not say move the domainograms of Figure 7:
##   * the random step: the 50,000 fragments of the LOESS fit are drawn with the seed of the published runs; other seeds give other draws;
##   * the pseudocount: the domainograms were computed with 10, not with the 30 of the profile (config.R, PADAMID_PSEUDO_DOMAINOGRAM).
## For the four comparisons of Figure 7 (each integration clone against the other four) it counts the fragments of the region in the highest
## and lowest 5% of the ranks, which is what is colored, and how many of them change when only that one thing changes.
##
## Not a figure panel.
## Run from the repository root, after 02_domainograms.R:  Rscript 06_padamid/03_sensitivity.R   (about 25 minutes)
## Writes results/padamid_sensitivity.tsv
source("config.R")
source("06_padamid/functions.R")

design <- comparison_design()
fragments <- read_fragments()
windows <- domainogram_windows()
shown <- windows[c(1L, length(windows) %/% 2L, length(windows))]      # smallest, middle and largest window of the draws; the pseudocount is tried on all
published <- read.delim(results_path("padamid_domainograms.tsv.gz"), stringsAsFactors = FALSE)
published <- published[published$mark == PADAMID_MARK, ]          # the sensitivity is that of Figure 7
published_ranks <- function(run, w) published[[paste0("quantile_", w)]][published$run == run]

## What the domainogram colors: 1 where the control exceeds the experimental profile among the highest PADAMID_TAIL of the genome, -1 among the lowest, 0 elsewhere.
call_of <- function(q) ifelse(q >= 1 - PADAMID_TAIL, 1L, ifelse(q <= PADAMID_TAIL, -1L, 0L))
changes <- function(run, variant, w, q, profile_shift = c(NA_real_, NA_real_)) {
  before <- call_of(published_ranks(run, w)); after <- call_of(as.vector(q))
  usable <- !is.na(before) & !is.na(after)
  data.frame(run = run, variant = variant, window_fragments = w, region_cells = sum(usable), called_published = sum(before[usable] != 0L),
             called_here = sum(after[usable] != 0L), call_changed = sum(before[usable] != after[usable]),
             profile_max_abs_difference = profile_shift[1], profile_p99_abs_difference = profile_shift[2], stringsAsFactors = FALSE)
}

out <- list()
for (allele in PADAMID_ALLELES) {
  here <- design[design$allele == allele, ]
  if (!nrow(here)) next
  counts <- allele_counts(allele)
  for (i in seq_len(nrow(here))) {
    run <- here[i, ]
    region <- PADAMID_REGIONS[PADAMID_REGIONS$name == run$region, ]
    controls <- strsplit(run$control, "+", fixed = TRUE)[[1]]
    inside <- region_rows(fragments, run$region)
    prepared <- prepare_comparison(counts[[paste(run$experimental, PADAMID_DAM)]], counts[[paste(run$experimental, PADAMID_MARK)]],
                                   pooled_counts(counts, controls, PADAMID_DAM), pooled_counts(counts, controls, PADAMID_MARK))
    fit <- fit_loess_correction(prepared$uncorrected, prepared$control)
    corrected <- apply_loess_correction(prepared$uncorrected, prepared$control, fit)
    ## the published profile is reproduced before it is varied, so that a difference below is the draw and nothing else
    stopifnot(isTRUE(all.equal(corrected[inside], published$experimental_log2[published$run == run$run], tolerance = 1e-12)))

    for (draw in seq_len(PADAMID_N_DRAWS)) {
      seed <- SEED_PADAMID + draw
      other_fit <- fit_loess_correction(prepared$uncorrected, prepared$control, seed)
      shift <- abs(apply_loess_correction(prepared$uncorrected, prepared$control, other_fit) - corrected)
      for (w in shown)
        out[[length(out) + 1L]] <- changes(run$run, paste("draw, seed", seed), w, comparison_domainogram(prepared, other_fit, inside, w),
                                           c(max(shift, na.rm = TRUE), unname(quantile(shift, 0.99, na.rm = TRUE))))
    }
    for (w in windows)
      out[[length(out) + 1L]] <- changes(run$run, paste("pseudocount", PADAMID_PSEUDO), w, comparison_domainogram(prepared, fit, inside, w, PADAMID_PSEUDO))
    cat(run$run, "done\n")
    rm(prepared, fit, corrected); invisible(gc())
  }
  rm(counts); invisible(gc())
}
sensitivity <- do.call(rbind, out)
write_table(sensitivity, "padamid_sensitivity.tsv")

cat("\nother draws of the 50,000 fragments (", PADAMID_N_DRAWS, " per comparison): largest change of the corrected profile, and share of the colored cells that change\n", sep = "")
draws <- sensitivity[grepl("^draw", sensitivity$variant), ]
print(aggregate(cbind(profile_max_abs_difference, call_changed, called_published) ~ run, draws, max), row.names = FALSE, digits = 3)
cat("\npseudocount 30 instead of 10 in the domainogram: cells whose color changes, of those colored (all 28 windows)\n")
pseudo <- sensitivity[sensitivity$variant == paste("pseudocount", PADAMID_PSEUDO), ]
print(aggregate(cbind(call_changed, called_published, called_here, region_cells) ~ run, pseudo, sum), row.names = FALSE)
