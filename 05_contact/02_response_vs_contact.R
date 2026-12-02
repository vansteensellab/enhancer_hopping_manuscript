## The response of each integration of the -5SE screen against its contact with the Nanog promoter: the table of integrations
## with their contact values, and the Spearman and partial correlations of Figure 4B-G and Supplementary Figure S2. Feeds Figure 4 and S2.
##
## Which integrations count: every integration of the screen inside the window of the virtual 4C counts once per pool (n = 416 with a
## contact value, of 418); the 27 that lie in bins without a value (the viewpoint, and bins the balancing removed) are kept, with the
## O/E interpolated from the bins on either side; panel E leaves out the integrations inside the Nanog gene model and no others;
## the panels print rho only, and rho given the distance to the viewpoint is written here for the legend.
##
## Contact is expressed as a contact probability, the contact divided by the WT expected contact at RCMC_REF_BP from the viewpoint
## and capped at 1, in panels B-E; panels F and G use the O/E of the map after auxin. See README, "The panels of Figure 4 and Supplementary Figure S2".
##
## Run from the repository root, after 02_sortseq and 01_virtual_4c.R:  Rscript 05_contact/02_response_vs_contact.R
## Writes results/rcmc_integrations.tsv, rcmc_response_statistics.tsv and h3k27ac_track_100bp.tsv (Figure 4A)
source("config.R")
source("R/contact.R")
suppressMessages({ library(GenomicRanges); library(rtracklayer) })

## ---- the integrations ----------------------------------------------------------------------------------------------
## chr6 integrations inside the window of the virtual 4C that are not set aside (launch site, Nanog exon, removed by hand), one
## row per pool, in the order of the sort-seq table. 02_sortseq's score is the response: the log2 fold-change of the sorted MFI.
read_screen <- function(file, screen) {
  d <- read.delim(results_path(file), stringsAsFactors = FALSE, colClasses = c(set_aside = "character"))
  d <- d[d$chr == "chr6" & d$set_aside == "" & d$start >= RCMC_WINDOW[1] & d$start <= RCMC_WINDOW[2], ]
  data.frame(screen = screen, pool = d$HP, pos = d$start, strand = d$strand,
             log2_MFI = d$log2_MFI, log2_lower = d$log2_lower, log2_upper = d$log2_upper, read_total = d$read_total, stringsAsFactors = FALSE)
}
integrations <- rbind(read_screen("sortseq_locus_HP2396_pools1-3.tsv", "HP2396"), read_screen("sortseq_locus_HP2715_pools1-3.tsv", "HP2715"))
integrations$distance <- abs(integrations$pos - RCMC_VIEWPOINT)
## Nanog is on the plus strand, so upstream is towards lower coordinates
integrations$side <- ifelse(integrations$pos < RCMC_VIEWPOINT, "up", "down")
integrations$in_nanog_body <- integrations$pos >= NANOG_BODY[1] & integrations$pos <= NANOG_BODY[2]

## ---- the tracks ----------------------------------------------------------------------------------------------------
## DMSO and IAA from the maps when 01_virtual_4c.R computed them, otherwise from the viewer's export. Contact is in the units of
## whichever it is; only ratios are used below.
profiles <- if (file.exists(results_path("rcmc_virtual4c.tsv"))) read.delim(results_path("rcmc_virtual4c.tsv"), stringsAsFactors = FALSE) else NULL
if (!is.null(profiles) && all(c("DMSO", "IAA") %in% profiles$set)) {
  a <- profiles[profiles$set == "DMSO", ]; b <- profiles[profiles$set == "IAA", ]
  tracks <- data.frame(bin_start = a$bin_start, DMSO_contact = a$smoothed, DMSO_oe = a$oe, IAA_oe = b$oe, DMSO_decay = a$expected)
  tracks_from <- "maps"
} else {
  v <- read.delim(VIEWER_TRACKS, stringsAsFactors = FALSE)
  tracks <- v[c("bin_start", "DMSO_contact", "DMSO_oe", "IAA_oe", "DMSO_decay")]
  tracks_from <- "the viewer's export"
}

## the bin of an integration on the track: the mm10 grid of the published figure (RCMC_BIN_SHIFT), and, for the sensitivity,
## the bin that the true offset (MM39_TO_MM10) puts it in
bin_published <- (integrations$pos %/% RCMC_BIN_BP) * RCMC_BIN_BP
bin_exact <- ((integrations$pos - MM39_TO_MM10) %/% RCMC_BIN_BP) * RCMC_BIN_BP + RCMC_BIN_SHIFT
integrations$bin_start <- bin_published
integrations$bin_start_exact_offset <- bin_exact

## An integration in a bin without a value takes the O/E of the bins on either side (gap_fill, R/contact.R) and the decay of its
## own distance, and its contact is their product. The two integrations outside the first and last bin that have a value stay empty.
## NOTE: the bin's own value is the track's; the viewpoint bins and the gaps are what is filled.
contact_at <- function(bin) {
  i <- match(bin, tracks$bin_start)
  oe_dmso <- gap_fill(tracks$DMSO_oe, tracks$bin_start)[i]
  oe_iaa  <- gap_fill(tracks$IAA_oe,  tracks$bin_start)[i]
  decay   <- tracks$DMSO_decay[i]
  own     <- is.finite(tracks$DMSO_oe[i])
  data.frame(gap_filled = !own & is.finite(oe_dmso), DMSO_oe = oe_dmso, IAA_oe = oe_iaa, DMSO_decay = decay,
             DMSO_contact = ifelse(own, tracks$DMSO_contact[i], oe_dmso * decay),
             diff_4c = differential_4c(decay, oe_dmso, oe_iaa))
}
integrations <- cbind(integrations, contact_at(bin_published))

## ---- the reference decay ------------------------------------------------------------------------------------------
## The DMSO decay where the bin center is RCMC_REF_BP from the viewpoint, on the upstream side (the two sides differ in the
## last digits because the smoothing windows meet different gaps).
at_ref <- tracks$bin_start + RCMC_BIN_BP / 2 - RCMC_VIEWPOINT
reference_decay <- tracks$DMSO_decay[which(at_ref == -RCMC_REF_BP)]

integrations$p_contact  <- contact_probability(integrations$DMSO_contact, reference_decay)
integrations$p_decay    <- contact_probability(integrations$DMSO_decay,   reference_decay)
integrations$p_diff_4c  <- contact_probability(integrations$diff_4c,      reference_decay)

## ---- the WT map, when it was computed -----------------------------------------------------------------------------
integrations$WT_contact <- NA_real_
if (!is.null(profiles) && "WT" %in% profiles$set) {
  w <- profiles[profiles$set == "WT", ]
  i <- match(bin_published, w$bin_start)
  oe <- gap_fill(w$oe, w$bin_start)[i]
  integrations$WT_contact <- ifelse(is.finite(w$smoothed[i]), w$smoothed[i], oe * w$expected[i])
}

## ---- H3K27ac ------------------------------------------------------------------------------------------------------
## The per-base signal of the bigWig over CORE_REGION; a base without signal counts as zero.
track_file <- normalizePath(data_path(CHIP_TRACKS[["H3K27ac"]]), winslash = "/", mustWork = TRUE)
region <- GRanges("chr6", IRanges(CORE_REGION[1], CORE_REGION[2]))
back <- setwd(dirname(track_file))           # rtracklayer on Windows reads "C:" in a path as a URL protocol
per_base <- as.numeric(import(BigWigFile(basename(track_file)), which = region, as = "NumericList")[[1]])
setwd(back)
per_base[!is.finite(per_base)] <- 0
cumulative <- c(0, cumsum(per_base))
## What Figure 4G uses: the mean of the per-base signal over CHIP_SMOOTH_BP centered on the integration, bases x - 249 .. x + 250,
## the same window as the H3K27ac track of Figure 4A, so the value of an integration is the track's value at its position.
chip_centered_of <- function(x) {
  upper <- x - CORE_REGION[1] + 1L + CHIP_SMOOTH_BP / 2; lower <- upper - CHIP_SMOOTH_BP + 1L
  (cumulative[upper + 1L] - cumulative[lower]) / CHIP_SMOOTH_BP
}
integrations$h3k27ac_centered <- chip_centered_of(integrations$pos)

## The H3K27ac track of Figure 4A: the same mean every GRID_BP over INTERP_WIN (the window of the locus tracks).
track_at <- seq(INTERP_WIN[1], INTERP_WIN[2], by = GRID_BP)
upper <- track_at - CORE_REGION[1] + 1L + CHIP_SMOOTH_BP / 2; lower <- upper - CHIP_SMOOTH_BP + 1L
h3k27ac_track <- data.frame(position = track_at, mean_500bp = round((cumulative[upper + 1L] - cumulative[lower]) / CHIP_SMOOTH_BP, 2))

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
write.table(h3k27ac_track, results_path("h3k27ac_track_100bp.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(integrations, results_path("rcmc_integrations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

## ---- the statistics (panel_stats and its reasons are in R/contact.R) ---------------------------------------------------
screen <- integrations[integrations$screen == "HP2396", ]
statistics <- list()
add <- function(...) statistics[[length(statistics) + 1L]] <<- panel_stats(...)
add(screen, "B", screen$p_contact, screen$log2_MFI)
add(screen, "C", screen$p_decay,   screen$log2_MFI)
add(screen, "D", screen$p_diff_4c, screen$log2_MFI)
without_body <- screen[!screen$in_nanog_body, ]
add(without_body, "E", without_body$p_diff_4c, without_body$log2_MFI, "without the Nanog gene body")
add(screen, "F", screen$IAA_oe, screen$log2_MFI)
add(screen, "G", screen$IAA_oe, screen$h3k27ac_centered, "H3K27ac, mean of 500 bp centered on the integration")

## Supplementary Figure S2: the same three contact quantities against the response of the -45SE screen (HP2715), with and without
## the Nanog gene body
s2 <- integrations[integrations$screen == "HP2715", ]
s2_body <- s2[!s2$in_nanog_body, ]
add(s2, "S2 contact", s2$p_contact, s2$log2_MFI, "-45SE screen")
add(s2, "S2 decay", s2$p_decay, s2$log2_MFI, "-45SE screen")
add(s2, "S2 differential", s2$p_diff_4c, s2$log2_MFI, "-45SE screen")
add(s2_body, "S2 contact", s2_body$p_contact, s2_body$log2_MFI, "-45SE screen without the Nanog gene body")
add(s2_body, "S2 decay", s2_body$p_decay, s2_body$log2_MFI, "-45SE screen without the Nanog gene body")
add(s2_body, "S2 differential", s2_body$p_diff_4c, s2_body$log2_MFI, "-45SE screen without the Nanog gene body")

## Not drawn; numbers quoted in the text: what the inclusion rules, the side of the viewpoint, the parental map and the
## bin offset do to the coefficients
own <- screen[!screen$gap_filled, ]
add(own, "B", own$p_contact, own$log2_MFI, "without the gap-filled integrations")
add(own, "D", own$p_diff_4c, own$log2_MFI, "without the gap-filled integrations")
without_both <- screen[!(screen$in_nanog_body | (screen$pos >= 122727809 & screen$pos <= 122742745)), ]
add(without_both, "E", without_both$p_diff_4c, without_both$log2_MFI, "without the Nanog and the Slc2a3 gene bodies")
for (side in c("up", "down")) {
  s <- screen[screen$side == side, ]
  add(s, "B", s$p_contact, s$log2_MFI, paste("upstream/downstream:", side))
  add(s, "D", s$p_diff_4c, s$log2_MFI, paste("upstream/downstream:", side))
  add(s, "F", s$IAA_oe, s$log2_MFI, paste("upstream/downstream:", side))
}
if (any(is.finite(screen$WT_contact))) {
  add(screen, "B (WT map, computed here)", screen$WT_contact / reference_decay, screen$log2_MFI, "parental map against response")
  ok <- is.finite(screen$WT_contact) & is.finite(screen$DMSO_contact)
  statistics[[length(statistics) + 1L]] <- data.frame(panel = "WT against DMSO contact", variant = "same integrations", n = sum(ok),
    rho = spearman_rho(screen$WT_contact[ok], screen$DMSO_contact[ok]), rho_given_distance = NA_real_)
}
## the offset: every contact value looked up in the bin the true offset gives
exact <- cbind(screen[c("distance", "log2_MFI", "in_nanog_body")], contact_at(screen$bin_start_exact_offset))
for (nm in c("DMSO_contact", "DMSO_decay", "diff_4c")) exact[[nm]] <- contact_probability(exact[[nm]], reference_decay)
add(exact, "B", exact$DMSO_contact, exact$log2_MFI, "offset 23,041 (true) instead of 23,000")
add(exact, "C", exact$DMSO_decay, exact$log2_MFI, "offset 23,041 (true) instead of 23,000")
add(exact, "D", exact$diff_4c, exact$log2_MFI, "offset 23,041 (true) instead of 23,000")
add(exact, "F", exact$IAA_oe, exact$log2_MFI, "offset 23,041 (true) instead of 23,000")
statistics <- do.call(rbind, statistics)
statistics$rho_printed <- sprintf("%.2f", statistics$rho)
write.table(statistics, results_path("rcmc_response_statistics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

print(transform(statistics, rho = round(rho, 4), rho_given_distance = round(rho_given_distance, 4)), row.names = FALSE)
