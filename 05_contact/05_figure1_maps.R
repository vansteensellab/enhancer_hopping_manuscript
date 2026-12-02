## The Micro-C map and the ChIP-seq tracks of Figure 1A.
##
##   map   the balanced contacts of every bin of FIG1_REGION with the bins up to FIG1_MAP_BAND_BP downstream of it, at
##         FIG1_MAP_BIN_BP (an upper band: cell (i, d) is bin i against bin i + d); NaN where the balancing removed a bin,
##         0 where two kept bins have no contact
##   ChIP  the mean signal of each track of FIG1_CHIP in FIG1_CHIP_BIN_BP bins over FIG1_REGION
## The region is given on mm10; the map is mm39 and is placed on mm10 by the constant shift of this window (MM39_TO_MM10).
##
## Run from the repository root:  Rscript 05_contact/05_figure1_maps.R   (about a minute)
## Writes results/fig1_microc_band.tsv.gz, fig1_chip.tsv.gz
source("config.R")
source("R/cooler.R")
suppressPackageStartupMessages({ library(data.table); library(rtracklayer); library(GenomicRanges) })

cool <- cooler_open(data_path(MICROC_MCOOL), FIG1_MAP_BIN_BP)
res  <- FIG1_MAP_BIN_BP
n    <- as.integer(ceiling(diff(FIG1_REGION) / res))
first <- cooler_bin_of(cool, "chr6", FIG1_REGION[1] - MM39_TO_MM10)
w <- cooler_window(cool, first, first + n - 1L)
cooler_close(cool)
start_mm10 <- (first - cool$chroms$offset[cool$chroms$name == "chr6"]) * res + MM39_TO_MM10
starts <- start_mm10 + (seq_len(n) - 1L) * res
nd <- min(n, FIG1_MAP_BAND_BP %/% res + 1L)
band <- rbindlist(lapply(0:(nd - 1L), function(d) data.table(bin = seq_len(n - d), d = d, start = starts[seq_len(n - d)],
                                                              balanced = w$balanced[cbind(seq_len(n - d), seq_len(n - d) + d)])))

read_track <- function(f) {                       # rtracklayer on Windows needs a path without a drive letter
  old <- setwd(dirname(f)); on.exit(setwd(old))
  gr <- GRanges("chr6", IRanges(FIG1_REGION[1] + 1, FIG1_REGION[2]))
  bins <- tile(gr, width = FIG1_CHIP_BIN_BP)[[1]]
  cov <- coverage(import(BigWigFile(basename(f)), which = gr), weight = "score")[["chr6"]]
  data.table(start = start(bins) - 1L, mean = viewMeans(Views(cov, start(bins), end(bins))))
}
chip <- rbindlist(lapply(FIG1_CHIP, function(m) cbind(track = m, read_track(data_path(CHIP_TRACKS[[m]])))))

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
fwrite(band, results_path("fig1_microc_band.tsv.gz"), sep = "\t")
fwrite(chip, results_path("fig1_chip.tsv.gz"), sep = "\t")
