## The sort-seq panels of Figure 1.
##   E  the integrations of the -5SE and -45SE screens across the Nanog TAD, counted in FIG1E_BIN_BP bins; an integration
##      found in two pools counts twice
##   F  the share of the cells of three integrations of one pool in each sorted bin (FIG1F_EXAMPLES): one inside the
##      Nanog-mTurquoise2 tag, one outside the TAD and one at the original position of the -5SE
##
## Run from the repository root:  Rscript 02_sortseq/05_figure1.R
## Writes results/fig1_integration_bins.tsv, fig1_gate_shares.tsv
source("config.R")
source("R/sortseq_screens.R")
suppressPackageStartupMessages(library(data.table))

## E
screens <- load_figure_screens()
ints <- rbindlist(lapply(c("HP2396", "HP2715"), function(k) {
  d <- rows_in(screens[[k]], LOCUS_WIDE)
  data.table(screen = k, start = d$start)
}))
breaks <- seq(LOCUS_WIDE[1], LOCUS_WIDE[2], by = FIG1E_BIN_BP)
ints[, bin_start := breaks[findInterval(start, breaks, rightmost.closed = TRUE)]]
bins <- dcast(ints[, .N, by = .(bin_start, screen)], bin_start ~ screen, value.var = "N", fill = 0L)
bins <- merge(data.table(bin_start = head(breaks, -1)), bins, by = "bin_start", all.x = TRUE)
for (k in c("HP2396", "HP2715")) set(bins, which(is.na(bins[[k]])), k, 0L)
bins[, integrations := HP2396 + HP2715]

## F: the integrations are identified by their position in the mapping reference, because the one inside the tag shares
## its mm10 position with others. Every bin of the pool is listed, with share 0 where the integration has no reads.
shares <- rbindlist(lapply(list.files(RESULTS_DIR, "^sortseq_gate_shares_.*\\.tsv$", full.names = TRUE), fread))
examples <- as.data.table(FIG1F_EXAMPLES)
f <- shares[examples, on = c("HP", "chr", "start_reference", "strand"), nomatch = 0]
stopifnot("an example of Figure 1F is not among the scored integrations" = uniqueN(f$phenotype) == nrow(examples))
gates <- fread(FLUORESCENCE_TABLE, colClasses = "character")[, .(HP, pool, mean_fluorescence = as.numeric(gsub(",", "", mean_fluorescence)))]
ids <- unique(f[, .(phenotype, screen, HP, chr, start, start_reference, strand)])
f <- merge(merge(ids, gates, by = "HP", allow.cartesian = TRUE), f[, .(phenotype, pool, share)], by = c("phenotype", "pool"), all.x = TRUE)
f[is.na(share), share := 0]
f <- f[order(phenotype, as.integer(sub("P", "", pool)))]

fwrite(bins, results_path("fig1_integration_bins.tsv"), sep = "\t")
fwrite(f[, .(phenotype, screen, HP, chr, start, start_reference, strand, bin = pool, bin_mfi = mean_fluorescence, share)],
       results_path("fig1_gate_shares.tsv"), sep = "\t")
