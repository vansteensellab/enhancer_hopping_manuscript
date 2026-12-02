## The Micro-C contact maps beside the pA-DamID tracks of Figure 7, in the compact form the figure tool draws them from: for each
## region (MICROC_REGIONS, mm10) a window of 2 * MICROC_REGION_HALF_BP at 2 and 5 kb, the diagonal band to MICROC_REGION_BAND_BP,
## as log10 of the balanced contact quantised to 0..254 between the 1st and the 99.5th percentile of the band (255 = no data).
##
## The window is wider than the pA-DamID data (+-1 Mb) so that a map drawn as a rectangle has the flank it needs: a view of a given
## width needs half the band as flank on each side. The mm10 -> mm39 offset is taken at the center of each region and also reported
## at both edges, so that a window across a gap of the chain shows: each region has an offset of its own (-23,039 at cl326, -23,041 at
## Nanog, -124,254 at cl158), and it is the same at both edges except at cl158 (5 bp) and cl117 (1 bp). The maps are shown on the
## mm10 axis by the offset at their centers, so their edges are that many bp out at those two regions.
##
## Run from the repository root:  Rscript 05_contact/04_microc_regions.R
## Writes results/microc_regions.json
source("config.R")
source("R/cooler.R")
source("R/chain.R")

blocks <- chain_blocks(data_path(CHAIN_MM10_MM39))
regions <- list()
for (i in seq_len(nrow(MICROC_REGIONS))) {
  r <- MICROC_REGIONS[i, ]
  center39 <- chain_lift(blocks, r$chrom, r$center)$q_pos
  edges39 <- chain_lift(blocks, rep(r$chrom, 2), r$center + c(-1, 1) * MICROC_REGION_HALF_BP)$q_pos
  shift <- center39 - r$center
  out <- list(chrom = r$chrom, centre_mm10 = r$center, centre_mm39 = center39, shift = shift,
              shift_at_edges = edges39 - (r$center + c(-1, 1) * MICROC_REGION_HALF_BP), res = list())
  for (res in MICROC_REGION_BIN_BP) {
    cool <- cooler_open(data_path(MICROC_MCOOL), res)
    chrom_length <- cool$chroms$length[cool$chroms$name == r$chrom]
    start39 <- max(0, (center39 - MICROC_REGION_HALF_BP) %/% res * res)
    end39 <- min(chrom_length, start39 + 2 * MICROC_REGION_HALF_BP)
    first <- cooler_bin_of(cool, r$chrom, start39)
    w <- cooler_window(cool, first, first + ceiling((end39 - start39) / res) - 1)
    n <- w$n; dmax <- MICROC_REGION_BAND_BP %/% res
    ## diagonal by diagonal, distance 0 .. dmax bins: the band is what is drawn, and every bin pair in it counts once
    v <- unlist(lapply(0:dmax, function(d) w$balanced[cbind(1:(n - d), (1 + d):n)]))
    lv <- suppressWarnings(log10(ifelse(v > 0, v, NA)))
    lo <- quantile(lv, 0.01, na.rm = TRUE, names = FALSE); hi <- quantile(lv, 0.995, na.rm = TRUE, names = FALSE)
    q <- ifelse(is.finite(lv), pmin(pmax(round((lv - lo) / (hi - lo) * 254), 0), 254), 255)
    out$res[[as.character(res)]] <- list(n = n, dmax = dmax, layout = "band", start_mm39 = start39, start_mm10 = start39 - shift,
                                         lo = lo, hi = hi, q = jsonlite::base64_enc(as.raw(q)))
    cooler_close(cool)
  }
  regions[[r$name]] <- out
}
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
writeLines(jsonlite::toJSON(regions, auto_unbox = TRUE, digits = NA), results_path("microc_regions.json"), useBytes = TRUE)
