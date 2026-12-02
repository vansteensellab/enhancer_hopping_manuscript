## Agreement of the scores between replicate hopping pools, quoted in the Results ("reproducible between pools"); no
## figure panel. Inside the Nanog TAD, drawn integrations with a score only:
##   binned            the median score of each 3-kb (and 5-kb) bin, for bins with at least two integrations in both pools
##   same integration  the same position and strand found in both pools
##
## Run from the repository root:  Rscript 02_sortseq/08_pool_agreement.R   (seconds; needs 02_locus_tables.R)
## Writes results/sortseq_pool_agreement.tsv: one row per screen, pair of pools and bin width
source("config.R")
suppressPackageStartupMessages(library(data.table))
out <- list()
for (s in c("HP2396_pools1-3", "HP2715_pools1-3")) {
  d <- fread(results_path(sprintf("sortseq_locus_%s.tsv", s)))
  d <- d[nanog_region == "Inside Nanog locus" & set_aside == "" & is.finite(log2_MFI)]
  pools <- sort(unique(d$HP))
  for (i in seq_len(length(pools) - 1)) for (j in (i + 1):length(pools)) {
    a <- d[HP == pools[i]]; b <- d[HP == pools[j]]
    same <- merge(a[, .(chr, start, strand, ya = log2_MFI)], b[, .(chr, start, strand, yb = log2_MFI)], by = c("chr", "start", "strand"))
    for (w in c(3000, 5000)) {
      ba <- a[, .(ya = median(log2_MFI), na = .N), by = .(bin = floor(start / w))]
      bb <- b[, .(yb = median(log2_MFI), nb = .N), by = .(bin = floor(start / w))]
      mm <- merge(ba, bb, by = "bin")[na >= 2 & nb >= 2]
      out[[length(out) + 1]] <- data.table(screen = s, pool_a = pools[i], pool_b = pools[j], bin_kb = w / 1000, bins = nrow(mm),
        pearson_bins = if (nrow(mm) > 3) cor(mm$ya, mm$yb) else NA_real_,
        spearman_bins = if (nrow(mm) > 3) cor(mm$ya, mm$yb, method = "spearman") else NA_real_,
        same_integration_n = if (w == 3000) nrow(same) else NA_integer_,
        same_integration_pearson = if (w == 3000 && nrow(same) > 3) cor(same$ya, same$yb) else NA_real_)
    }
  }
}
res <- rbindlist(out)
fwrite(res, results_path("sortseq_pool_agreement.tsv"), sep = "\t")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
