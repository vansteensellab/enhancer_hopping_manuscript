## The virtual 4C profile of the Nanog viewpoint from every RCMC map that is present, and the differential 4C of the
## RAD21-mAID line with and without auxin. Feeds the tracks of Figure 4A and, through 02_response_vs_contact.R, panels B-G.
##
## Per map (R/contact.R, virtual_4c_profile): the mean of the three viewpoint bins' balanced contacts with every bin of the
## window, masked in the viewpoint; a 7-bin rolling mean over the bins that have a value; the expected contact of each distance
## from the map's own diagonals; observed over expected. Differential 4C: the expected contact of the DMSO map times the ratio
## of the two O/E values.
##
## The bins of the window are the mm10 grid of the published figure: each mm39 bin of the map is placed on the mm10 axis
## by RCMC_BIN_SHIFT (23,000 bp, what the published numbers used; MM39_TO_MM10 = 23,041 is the true offset, and the 41 bp are
## discussed in the README). The viewpoint is the bin of RCMC_VIEWPOINT and the bin on either side.
##
## A map that is not in DATA_DIR is skipped. Without the DMSO and IAA maps, their tracks are read from the export of the
## RCMC Virtual 4C Viewer v2 that Figure 4 was drawn from (data/rcmc_viewer_tracks.tsv), and the differential 4C is rebuilt
## from those with the same formula.
##
## Run from the repository root:  Rscript 05_contact/01_virtual_4c.R   (seconds per map)
## Writes results/rcmc_virtual4c.tsv (one row per bin and map computed here) and rcmc_differential_4c.tsv
source("config.R")
source("R/cooler.R")
source("R/contact.R")

n_bins <- (RCMC_WINDOW[2] - RCMC_WINDOW[1]) %/% RCMC_BIN_BP     # the window is half-open: 901 bins, the last starting 500 bp before its end
bin_start_mm10 <- RCMC_WINDOW[1] + (seq_len(n_bins) - 1L) * RCMC_BIN_BP
vp_index <- (RCMC_VIEWPOINT - RCMC_WINDOW[1]) %/% RCMC_BIN_BP + 1L

profiles <- list()
for (set in names(RCMC_COOLERS)) {
  path <- data_path(RCMC_COOLERS[[set]])
  if (!file.exists(path)) { message(sprintf("%-4s not on this machine (%s): not computed", set, RCMC_COOLERS[[set]])); next }
  cool <- cooler_open(path, RCMC_BIN_BP)
  first <- cooler_bin_of(cool, "chr6", RCMC_WINDOW[1] - RCMC_BIN_SHIFT)
  w <- cooler_window(cool, first, first + n_bins - 1L)
  p <- virtual_4c_profile(w$balanced, vp_index, RCMC_VP_BINS, RCMC_SMOOTH_BINS)
  profiles[[set]] <- data.frame(set = set, bin_start = bin_start_mm10, bin_start_mm39 = bin_start_mm10 - RCMC_BIN_SHIFT, weight = !is.na(w$weight),
                                p[c("contact", "smoothed", "expected", "oe")], stringsAsFactors = FALSE)
  cooler_close(cool)
}
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
if (length(profiles)) write.table(do.call(rbind, profiles), results_path("rcmc_virtual4c.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

## ---- differential 4C -----------------------------------------------------------------------------------------------
if (all(c("DMSO", "IAA") %in% names(profiles))) {
  a <- profiles$DMSO; b <- profiles$IAA
  diff4c <- data.frame(bin_start = a$bin_start, DMSO_oe = a$oe, IAA_oe = b$oe, DMSO_decay = a$expected, source = "maps")
} else {
  stopifnot("neither the DMSO and IAA maps nor data/rcmc_viewer_tracks.tsv" = file.exists(VIEWER_TRACKS))
  v <- read.delim(VIEWER_TRACKS, stringsAsFactors = FALSE)
  stopifnot(identical(as.integer(v$bin_start), as.integer(bin_start_mm10)))
  diff4c <- data.frame(bin_start = v$bin_start, DMSO_oe = v$DMSO_oe, IAA_oe = v$IAA_oe, DMSO_decay = v$DMSO_decay, source = "viewer")
}
## The O/E of a bin without one is filled from its neighbors before the ratio is taken, as the viewer did, so that the track runs
## through the viewpoint and the gaps like the decay does; `gap_filled` marks those bins.
oe_dmso <- gap_fill(diff4c$DMSO_oe, diff4c$bin_start); oe_iaa <- gap_fill(diff4c$IAA_oe, diff4c$bin_start)
diff4c$gap_filled    <- !is.finite(diff4c$DMSO_oe) | !is.finite(diff4c$IAA_oe)
diff4c$diff_4c       <- differential_4c(diff4c$DMSO_decay, oe_dmso, oe_iaa)
diff4c$log2_oe_ratio <- log2(oe_dmso / oe_iaa)
write.table(diff4c, results_path("rcmc_differential_4c.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
message("differential 4C from the ", if (diff4c$source[1] == "maps") "maps" else "viewer export")
