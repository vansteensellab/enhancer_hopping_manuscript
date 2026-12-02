## Reads every count table once: the reads per library (Table S2, sheet pADamID_samples) and the library quality quoted in the
## Methods ("per 100-kb bin, r of 0.75-0.94 between replicates and 0.90-0.98 between clones").
##
## Run from the repository root:  Rscript 06_padamid/01_gatc_counts_qc.R   (about 8 minutes, about 1 GB; 96 tables of 45 MB)
## Writes results/padamid_totals.tsv, padamid_bins_100kb.tsv.gz, padamid_qc_replicates.tsv, padamid_qc_clones.tsv
source("config.R")
source("06_padamid/functions.R")

## ---- the libraries -----------------------------------------------------------------------------------------------------------
## Sorted as the shell sorts file names (C locale), the order Supplementary Table S2 lists them in.
files <- sort(list.files(data_path(PADAMID_COUNTS), pattern = "-gatc\\.counts\\.txt\\.gz$"), method = "radix")
parts <- regmatches(files, regexec("^(cl[0-9]+)_([A-Za-z0-9]+)_rep([0-9]+)(_(129S1|CAS))?-gatc\\.counts\\.txt\\.gz$", files))
stopifnot("a count table has a name this script does not know" = all(lengths(parts) == 6L))
libraries <- data.frame(file = files, sample = sub("-gatc\\.counts\\.txt\\.gz$", "", files), clone = vapply(parts, `[`, "", 2L),
                        mark = vapply(parts, `[`, "", 3L), replicate = as.integer(vapply(parts, `[`, "", 4L)),
                        allele = ifelse(vapply(parts, `[`, "", 6L) == "", "all", vapply(parts, `[`, "", 6L)), stringsAsFactors = FALSE)
libraries <- libraries[libraries$clone %in% PADAMID_CLONES & libraries$mark %in% PADAMID_TOTALS_MARKS, ]
binned <- libraries$mark %in% c(PADAMID_DAM, PADAMID_MARK)

## ---- reads per library and per bin -------------------------------------------------------------------------------------------
fragments <- NULL
totals <- data.frame(sample = libraries$sample, reads = NA_integer_, fragments = NA_integer_, fragments_with_reads = NA_integer_)
bin_sums <- list()
for (i in seq_len(nrow(libraries))) {
  count_table <- data.table::fread(data_path(PADAMID_COUNTS, libraries$file[i]), header = FALSE, showProgress = FALSE)
  if (is.null(fragments)) {
    fragments <- count_table[, 1:3]; data.table::setnames(fragments, c("chr", "start", "end"))
    bin_start <- (fragments$start %/% PADAMID_BIN_BP) * PADAMID_BIN_BP
    key <- paste(fragments$chr, bin_start)
    first <- !duplicated(key)
    bin_of_fragment <- match(key, key[first])
    bins <- data.frame(chr = fragments$chr[first], bin_start = bin_start[first], stringsAsFactors = FALSE)
    rm(key, first)
  }
  ## One fragment table serves all libraries only if every library has it: a pair of tables with different fragments could not be summed.
  stopifnot("a library has other fragments than the first" = identical(count_table$V1, fragments$chr) && identical(count_table$V2, fragments$start) &&
              identical(count_table$V3, fragments$end))
  reads <- count_table$V4
  stopifnot(is.integer(reads))
  totals$reads[i] <- sum(reads); totals$fragments[i] <- length(reads); totals$fragments_with_reads[i] <- sum(reads > 0L)
  if (binned[i]) bin_sums[[libraries$sample[i]]] <- as.vector(rowsum(reads, bin_of_fragment, reorder = FALSE))
}
stopifnot(all(totals$fragments == PADAMID_FRAGMENTS))
bins <- cbind(bins, as.data.frame(bin_sums, check.names = FALSE))

write_table(totals, "padamid_totals.tsv")
write_table(bins, "padamid_bins_100kb.tsv.gz")

## ---- the quality of the libraries --------------------------------------------------------------------------------------------
## Bins of the autosomes and X only: Y has hardly any mappable fragment and its bins would only add noise.
B <- as.matrix(bins[, libraries$sample[binned]])
keep <- bins$chr %in% paste0("chr", c(1:19, "X"))
B <- B[keep, ]; chr <- bins$chr[keep]; bin_start <- bins$bin_start[keep]
sets <- c("all", PADAMID_ALLELES)
sample_name <- function(clone, kind, replicate, allele) paste0(clone, "_", kind, "_rep", replicate, if (allele != "all") paste0("_", allele))
log_ratio <- function(reads, dam) log2((reads + PADAMID_BIN_PSEUDO) / (dam + PADAMID_BIN_PSEUDO))

## Replicate agreement: the log ratio of each replicate against its own Dam-only library, in the bins where both replicates have enough
## Dam reads for the ratio to mean something. The Methods quote the set of all reads (r of 0.75-0.94, lowest for cl117).
replicates <- do.call(rbind, lapply(sets, function(allele) do.call(rbind, lapply(PADAMID_CLONES, function(clone) {
  dam <- sapply(PADAMID_REPLICATES, function(r) B[, sample_name(clone, PADAMID_DAM, r, allele)])
  mark <- sapply(PADAMID_REPLICATES, function(r) B[, sample_name(clone, PADAMID_MARK, r, allele)])
  usable <- dam[, 1] >= PADAMID_BIN_MIN_DAM & dam[, 2] >= PADAMID_BIN_MIN_DAM
  data.frame(mark = PADAMID_MARK, clone = clone, allele = allele, bins = sum(usable),
             pearson = cor(log_ratio(mark[usable, 1], dam[usable, 1]), log_ratio(mark[usable, 2], dam[usable, 2])), stringsAsFactors = FALSE)
}))))
write_table(replicates, "padamid_qc_replicates.tsv")

## Agreement between clones: the replicates are summed and each clone's log ratio is centered on the mean of its usable bins, which
## cannot change a correlation. A bin is usable for a clone with enough Dam reads.
clone_correlations <- do.call(rbind, lapply(sets, function(allele) {
  by_clone <- sapply(PADAMID_CLONES, function(clone) {
    dam <- Reduce(`+`, lapply(PADAMID_REPLICATES, function(r) B[, sample_name(clone, PADAMID_DAM, r, allele)]))
    mark <- Reduce(`+`, lapply(PADAMID_REPLICATES, function(r) B[, sample_name(clone, PADAMID_MARK, r, allele)]))
    ratio <- log_ratio(mark, dam)
    ratio <- ratio - mean(ratio[dam >= PADAMID_BIN_MIN_DAM])
    ratio[dam < PADAMID_BIN_MIN_DAM] <- NA
    ratio
  })
  r <- cor(by_clone, use = "pairwise.complete.obs")
  data.frame(allele = allele, a = rownames(r)[row(r)], b = colnames(r)[col(r)], r = c(r), stringsAsFactors = FALSE)
}))
write_table(clone_correlations, "padamid_qc_clones.tsv")

cat("replicate agreement, all reads (Pearson r of the log ratios, 100-kb bins):\n")
print(replicates[replicates$allele == "all", c("clone", "bins", "pearson")], row.names = FALSE, digits = 3)
off <- clone_correlations[clone_correlations$allele == "all" & clone_correlations$a < clone_correlations$b, "r"]
cat(sprintf("agreement between clones, all reads: r %.3f-%.3f\n", min(off), max(off)))
