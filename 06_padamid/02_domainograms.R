## The comparisons of Figure 7 (H3K27me3) and Supplementary Figure S5 (H3K9me2): each integration clone against the other clones
## on the allele that carries its -5SE, from the count tables to the corrected profiles and the 28-window domainograms. The tables
## keep PADAMID_REGION_HALF either side of each site, and the numbers that describe each comparison as a whole.
##
## Run from the repository root:  Rscript 06_padamid/02_domainograms.R   (about 90 s per comparison, under 2.5 GB)
## Writes results/padamid_runs.tsv, padamid_windows.tsv, padamid_domainograms.tsv.gz
source("config.R")
source("06_padamid/functions.R")

design <- do.call(rbind, lapply(names(PADAMID_MARK_CLONES), comparison_design))
fragments <- read_fragments()
windows <- domainogram_windows()
fragment_width <- fragments$end - fragments$start + 1L          # the width of a range in the script's GRanges, which counts both ends

tracks <- list(); runs <- list(); sizes <- list()
for (mark in names(PADAMID_MARK_CLONES)) for (allele in PADAMID_ALLELES) {
  counts <- allele_counts(allele, PADAMID_MARK_CLONES[[mark]], mark)
  for (i in which(design$mark == mark & design$allele == allele)) {
    run <- design[i, ]
    region <- PADAMID_REGIONS[PADAMID_REGIONS$name == run$region, ]
    controls <- strsplit(run$control, "+", fixed = TRUE)[[1]]
    chrom_rows <- which(fragments$chr == region$chrom)
    key <- paste(mark, run$run)
    result <- run_comparison(counts[[paste(run$experimental, PADAMID_DAM)]], counts[[paste(run$experimental, mark)]],
                             pooled_counts(counts, controls, PADAMID_DAM), pooled_counts(counts, controls, mark), chrom_rows, windows)

    inside <- region_rows(fragments, run$region)
    ranks <- result$domainogram[match(inside, chrom_rows), , drop = FALSE]
    colnames(ranks) <- paste0("quantile_", windows)
    tracks[[key]] <- data.frame(mark = mark, run = run$run, start = fragments$start[inside], end = fragments$end[inside],
                                    experimental_log2 = result$experimental[inside], control_log2 = result$control[inside], ranks)
    runs[[key]] <- cbind(run, data.frame(
      chrom = region$chrom, center = region$center,
      libraries_experimental = length(PADAMID_REPLICATES), libraries_control = length(PADAMID_REPLICATES) * length(controls),
      capped_experimental_dam = result$n_capped[["experimental_dam"]], capped_experimental_antibody = result$n_capped[["experimental_antibody"]],
      capped_control_dam = result$n_capped[["control_dam"]], capped_control_antibody = result$n_capped[["control_antibody"]],
      loess_fragments = PADAMID_LOESS_N, loess_seed = SEED_PADAMID, no_value_from_correction = result$na_from_correction,
      pearson_raw = result$correlations[["pearson_raw"]], spearman_raw = result$correlations[["spearman_raw"]],
      pearson_corrected = result$correlations[["pearson_corrected"]], spearman_corrected = result$correlations[["spearman_corrected"]],
      tail_low = result$tails[1], tail_high = result$tails[2], region_fragments = length(inside),
      window_kb_genome = mean(fragment_width) * PADAMID_SMOOTH / 1e3, window_kb_region = mean(fragment_width[inside]) * PADAMID_SMOOTH / 1e3))
    sizes[[key]] <- data.frame(mark = mark, run = run$run, window_fragments = windows, window_kb = windows * mean(fragment_width[inside]) / 1e3)
    rm(result, ranks); invisible(gc())
  }
  rm(counts); invisible(gc())
}

by_design <- function(l) do.call(rbind, unname(l[paste(design$mark, design$run)]))
write_table(by_design(runs), "padamid_runs.tsv")
write_table(by_design(sizes), "padamid_windows.tsv")
write_table(by_design(tracks), "padamid_domainograms.tsv.gz")
