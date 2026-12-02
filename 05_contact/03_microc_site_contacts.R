## Micro-C contact of every viewpoint with the bins around it, from the merged map of GSE286495 (mm39):
## the viewpoints are the enhancer sites of the RNA-seq clones and the Nanog and
## reporter TSSs. Feeds the per-site models of 04_rnaseq (contact between a site and a gene's TSS, Supplementary Figure S3C).
##
## For each viewpoint (mm10) and each resolution of MICROC_BIN_BP: the viewpoint is lifted to mm39 with the UCSC chain, the
## balanced and raw contacts of its bin with every bin within MICROC_RANGE_BP are kept, and so is the expected contact at the
## distance of each bin, the mean balanced contact on that diagonal in a square window around the viewpoint whose half-width is
## MICROC_EXPECTED_SPAN_BP, so that a downstream step can form observed over expected.
## A target position (a gene TSS) must be lifted to mm39 the same way before its bin is looked up.
##
## Run from the repository root:  Rscript 05_contact/03_microc_site_contacts.R   (about 3 minutes; reads the 31 GB map row by row)
## Writes results/microc_v4c.csv.gz
source("config.R")
source("R/cooler.R")
source("R/chain.R")

viewpoints <- read.csv(MICROC_VIEWPOINTS, stringsAsFactors = FALSE)
blocks <- chain_blocks(data_path(CHAIN_MM10_MM39))
lifted <- chain_lift(blocks, viewpoints$chrom, viewpoints$pos)
## a viewpoint with no counterpart, or one that lands on another chromosome, cannot be read from an mm39 map
bad <- is.na(lifted$q_pos) | lifted$q_chrom != viewpoints$chrom
if (any(bad)) message("not lifted, skipped: ", paste(viewpoints$name[bad], collapse = ", "))
viewpoints <- viewpoints[!bad, ]
viewpoints$pos39 <- as.integer(lifted$q_pos[!bad])

rows <- list()
for (res in MICROC_BIN_BP) {
  cool <- cooler_open(data_path(MICROC_MCOOL), res)
  nb   <- as.integer(MICROC_RANGE_BP %/% res)
  span <- as.integer(MICROC_EXPECTED_SPAN_BP[[as.character(res)]] %/% res)
  for (k in seq_len(nrow(viewpoints))) {
    vp <- viewpoints[k, ]
    chrom <- cool$chroms[cool$chroms$name == vp$chrom, ]
    c0 <- chrom$offset; c1 <- c0 + ceiling(chrom$length / res)          # the chromosome's bins, [c0, c1)
    vb <- cooler_bin_of(cool, vp$chrom, vp$pos39)
    lo <- max(c0, vb - nb); hi <- min(c1, vb + nb + 1L)               # the bins reported, [lo, hi)
    e0 <- max(c0, vb - span); e1 <- min(c1, vb + span + 1L)           # the window of the expected contact, [e0, e1)
    w <- cooler_window(cool, e0, e1 - 1L)
    n <- w$n
    ## the mean over the pairs that both have a weight; an empty diagonal is NA, which a window clipped by the end of the
    ## chromosome can give for the longest distances
    expected <- vapply(0:nb, function(d) {
      if (d >= n) return(NA_real_)
      v <- w$balanced[cbind(1:(n - d), (1 + d):n)]
      if (any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_
    }, numeric(1))
    bins <- lo:(hi - 1L)
    offset <- bins - vb
    i <- bins - e0 + 1L; j <- vb - e0 + 1L
    rows[[length(rows) + 1L]] <- data.frame(
      vp = vp$name, chrom = vp$chrom, vp_pos = vp$pos, vp_pos39 = vp$pos39, res = res, bin_start = (bins - c0) * res, offset_bins = offset,
      raw = w$counts[i, j], balanced = w$balanced[i, j], expected = expected[abs(offset) + 1L], stringsAsFactors = FALSE)
  }
  cooler_close(cool)
}
out <- do.call(rbind, rows)

## six significant digits, as in the table the published models read; a missing value is an empty field
six <- function(x) ifelse(is.na(x), "", formatC(x, digits = 6, format = "g"))
out$raw <- six(out$raw); out$balanced <- six(out$balanced); out$expected <- six(out$expected)
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
con <- gzfile(results_path(MICROC_V4C), "w")
write.table(out, con, sep = ",", quote = FALSE, row.names = FALSE)
close(con)
