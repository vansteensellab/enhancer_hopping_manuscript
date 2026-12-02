## The calculation of the pA-DamID profiles and domainograms, and the reading of the count tables, shared by the scripts of this folder.
##
## The calculation is that of plot_domainograms_martijn2.R (V. Franceschini-Santos; adapted by M. Verkuilen), rewritten without its
## plotting and reading functions. Every step keeps the order of operations of the script, because the published runs are the reference
## and a cumulative sum of numbers with fractions is not associative: the same sums in a different order would differ in the last bits.
## The scripts of this folder source config.R first; this file needs its constants and data_path().

library_path <- function(clone, kind, replicate, allele = NULL) {
  tag <- if (is.null(allele)) "" else paste0("_", allele)
  data_path(PADAMID_COUNTS, sprintf("%s_%s_rep%d%s-gatc.counts.txt.gz", clone, kind, replicate, tag))
}

## Only the fourth column of a count table is read where the fragments are known: the strings of the chromosome column are what makes
## a table slow to parse.
read_counts <- function(path) data.table::fread(path, header = FALSE, select = 4L, showProgress = FALSE)[[1L]]

read_fragments <- function(path = library_path(PADAMID_CLONES[1], PADAMID_DAM, 1L, PADAMID_ALLELES[1])) {
  fragments <- data.table::fread(path, header = FALSE, select = 1:3, col.names = c("chr", "start", "end"), showProgress = FALSE)
  stopifnot("the fragment table is not the one of the paper" = nrow(fragments) == PADAMID_FRAGMENTS)
  fragments
}

## Replicates are added fragment by fragment. The sums stay integers until a fragment is capped, because the script took the mean of
## the integer vector, and R's mean of an integer vector is not always the mean of the same numbers stored as doubles in the last bit.
sum_replicates <- function(clone, kind, allele) {
  total <- NULL
  for (replicate in PADAMID_REPLICATES) {
    counts <- read_counts(library_path(clone, kind, replicate, allele))
    total <- if (is.null(total)) counts else total + counts
  }
  total
}

## The Dam-only and antibody counts of every clone on one allele, summed over the replicates: the two vectors of a clone are the
## building blocks of every comparison on that allele (a control is the sum of several clones).
allele_counts <- function(allele, clones = PADAMID_CLONES, mark = PADAMID_MARK) {
  counts <- list()
  for (clone in clones) for (kind in c(PADAMID_DAM, mark)) counts[[paste(clone, kind)]] <- sum_replicates(clone, kind, allele)
  counts
}

pooled_counts <- function(counts, clones, kind) Reduce(`+`, counts[paste(clones, kind)])

## ---- the comparisons -------------------------------------------------------------------------------------------------------
## Each integration clone against the other clones profiled for the mark, on the allele that carries its -5SE, centered on its site
## (Figure 7: H3K27me3; Supplementary Figure S5: H3K9me2). "region" is the name of the row in PADAMID_REGIONS.
comparison_design <- function(mark = PADAMID_MARK) {
  clones <- PADAMID_MARK_CLONES[[mark]]
  sites <- intersect(names(PADAMID_SITE_ALLELE), clones)
  data.frame(mark = mark, run = paste0(sites, "_vs_others"), design = "vs_others", experimental = sites,
             control = vapply(sites, function(cl) paste(setdiff(clones, cl), collapse = "+"), ""),
             allele = unname(PADAMID_SITE_ALLELE[sites]), region = sites, stringsAsFactors = FALSE, row.names = NULL)
}

## The window sizes of the domainogram. The script builds 67 * 1.15^(0:27) as odd numbers and then replaces the first window at or below the
## size of the profile by that size, so with 75 the first step is 75 -> 77.
domainogram_windows <- function(smooth = PADAMID_SMOOTH) {
  w <- round(PADAMID_WINDOW_BASE * PADAMID_WINDOW_FACTOR^(0:(PADAMID_N_WINDOWS - 1L))) %/% 2 * 2 + 1
  first <- Position(function(x) x > smooth, w) - 1L
  w <- w[first:PADAMID_N_WINDOWS]
  w[1L] <- smooth
  as.integer(w)
}

## ---- the profile -----------------------------------------------------------------------------------------------------------
## Fast running sum of Elzo de Wit's domainogram function: the sum of every n consecutive values, n - 1 values shorter than x.
running_sum <- function(x, n) diff(c(0, cumsum(x)), n)

## A fragment with more than PADAMID_CAP times the mean of the library is set to that mean. The mean is of all fragments of the
## genome, as the script took it, and it is taken before any fragment is replaced.
cap_extremes <- function(counts) {
  genome_mean <- mean(counts)
  extreme <- counts > PADAMID_CAP * genome_mean
  list(counts = replace(counts, extreme, genome_mean), n_capped = sum(extreme))
}

## log2((antibody + pseudocount) / (Dam + pseudocount)) over a window of consecutive fragments, centered on its genome-wide mean. The
## window slides over the fragments in file order across chromosome boundaries, as in the script, so the first and last windows of a
## chromosome also hold fragments of its neighbor. A window without a read in either library has no value.
smoothed_log_ratio <- function(dam, antibody, window, pseudocount) {
  stopifnot("window sizes must be odd" = window %% 2L == 1L)
  pad <- floor(window / 2)
  windowed <- function(counts) c(rep(NA, pad), running_sum(counts, window), rep(NA, pad))
  dam_sum <- windowed(dam); antibody_sum <- windowed(antibody)
  empty <- which(dam_sum == 0 & antibody_sum == 0)
  dam_sum[empty] <- NA; antibody_sum[empty] <- NA
  ratio <- log2((antibody_sum + pseudocount) / (dam_sum + pseudocount))
  ratio - mean(ratio, na.rm = TRUE)
}

## The LOESS curve of the difference between experimental and control against the control, fitted on PADAMID_LOESS_N fragments drawn at
## random from those with a value in both profiles. Each comparison of the paper was its own process that set the seed at its start, so
## the draw is made from a fresh stream here too.
fit_loess_correction <- function(experimental, control, seed = SEED_PADAMID) {
  usable <- which(!(is.na(experimental) | is.na(control)))
  set.seed(seed)
  drawn <- sample(usable, PADAMID_LOESS_N)
  stats::loess(experimental[drawn] - control[drawn] ~ control[drawn], span = PADAMID_LOESS_SPAN)
}

## Where a control value lies outside the range of the drawn ones, predict() has no value and the corrected profile has none either.
apply_loess_correction <- function(experimental, control, fit) experimental - stats::predict(fit, control)

## ---- the domainogram -------------------------------------------------------------------------------------------------------
## For each window size, the rank of control minus experimental among all fragments of the genome (the empirical distribution function of
## the difference, so 1 is the fragment where the control exceeds the experimental profile most), kept for the fragments in `rows` (the
## chromosome of the site). The experimental profile is corrected with the curve fitted on the profile of PADAMID_SMOOTH.
## The pseudocount is an argument because the script's was not the one of the profile (see PADAMID_PSEUDO_DOMAINOGRAM in config.R).
domainogram_ranks <- function(experimental_dam, experimental_antibody, control_dam, control_antibody, windows, fit, rows,
                              pseudocount = PADAMID_PSEUDO_DOMAINOGRAM) {
  ranks <- matrix(NA_real_, nrow = length(rows), ncol = length(windows), dimnames = list(NULL, windows))
  for (j in seq_along(windows)) {
    control <- smoothed_log_ratio(control_dam, control_antibody, windows[j], pseudocount)
    experimental <- apply_loess_correction(smoothed_log_ratio(experimental_dam, experimental_antibody, windows[j], pseudocount), control, fit)
    difference <- -(experimental - control)
    ranks[, j] <- stats::ecdf(difference)(difference)[rows]
  }
  ranks
}

## The counts of one comparison capped, and the two profiles before the LOESS correction. The counts are kept because the domainogram
## smooths them again at every window size.
prepare_comparison <- function(experimental_dam, experimental_antibody, control_dam, control_antibody) {
  capped <- lapply(list(experimental_dam = experimental_dam, experimental_antibody = experimental_antibody,
                        control_dam = control_dam, control_antibody = control_antibody), cap_extremes)
  counts <- lapply(capped, `[[`, "counts")
  profile <- function(who) smoothed_log_ratio(counts[[paste0(who, "_dam")]], counts[[paste0(who, "_antibody")]], PADAMID_SMOOTH, PADAMID_PSEUDO)
  list(counts = counts, n_capped = vapply(capped, `[[`, 0L, "n_capped"), control = profile("control"), uncorrected = profile("experimental"))
}

## The domainogram of a prepared comparison for the fragments in `rows`, with the LOESS correction `fit`.
comparison_domainogram <- function(prepared, fit, rows, windows = domainogram_windows(), pseudocount = PADAMID_PSEUDO_DOMAINOGRAM)
  domainogram_ranks(prepared$counts$experimental_dam, prepared$counts$experimental_antibody, prepared$counts$control_dam,
                    prepared$counts$control_antibody, windows, fit, rows, pseudocount)

## One comparison from the summed counts to the corrected profiles and the domainogram of one chromosome.
## `chrom_rows` are the positions in the fragment table of the chromosome the domainogram is made for. The profiles are returned for
## every fragment of the genome (about 50 MB each), the domainogram for the chromosome only.
run_comparison <- function(experimental_dam, experimental_antibody, control_dam, control_antibody, chrom_rows,
                           windows = domainogram_windows(), pseudocount_domainogram = PADAMID_PSEUDO_DOMAINOGRAM, seed = SEED_PADAMID) {
  prepared <- prepare_comparison(experimental_dam, experimental_antibody, control_dam, control_antibody)
  control <- prepared$control; uncorrected <- prepared$uncorrected
  fit <- fit_loess_correction(uncorrected, control, seed)
  experimental <- apply_loess_correction(uncorrected, control, fit)
  correlations <- c(pearson_raw = stats::cor(control, uncorrected, use = "p", method = "p"),
                    spearman_raw = stats::cor(control, uncorrected, use = "p", method = "s"),
                    pearson_corrected = stats::cor(control, experimental, use = "p", method = "p"),
                    spearman_corrected = stats::cor(control, experimental, use = "p", method = "s"))
  tails <- stats::quantile((experimental + control) / 2, c(PADAMID_TAIL, 1 - PADAMID_TAIL), na.rm = TRUE, names = FALSE)
  list(experimental = experimental, control = control, correlations = correlations, tails = tails,
       n_capped = prepared$n_capped, na_from_correction = sum(is.na(experimental) & !is.na(uncorrected)),
       domainogram = comparison_domainogram(prepared, fit, chrom_rows, windows, pseudocount_domainogram))
}

## The rows of the fragment table inside one region of PADAMID_REGIONS (fragments that lie entirely in the window, as the script selected them).
region_rows <- function(fragments, region) {
  r <- PADAMID_REGIONS[PADAMID_REGIONS$name == region, ]
  stopifnot(nrow(r) == 1L)
  which(fragments$chr == r$chrom & fragments$start >= r$center - PADAMID_REGION_HALF & fragments$end <= r$center + PADAMID_REGION_HALF)
}

write_table <- function(tbl, name, header = TRUE) {
  path <- results_path(name)
  con <- if (grepl("\\.gz$", name)) gzfile(path, "w") else path
  write.table(tbl, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = header)
  if (!is.character(con)) close(con)
}
