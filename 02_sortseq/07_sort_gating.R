## The gating of the cell sorts (Supplementary Figure S4): applies the digitized gates of data/sort_gating/ to the sorter's
## FCS files and counts the events in every gate, beside the counts the sorter printed.
##
## For each sort: cells (FSC-A x SSC-A), single cells on FSC (FSC-W x FSC-H) and on SSC (SSC-W x SSC-H); then for the sort-seq
## pools the mCherry gate and the sort gates P1-P8 on mTurquoise2 against FSC-A, or the intervals P9-P14 of the GFP histogram;
## for the GFP selection after tTA2 the GFP-negative and GFP-positive gates. Two printouts were made during the acquisition
## and count only the first events of their file (events_in_printout of samples.tsv); the counts here use the same events.
##
## Run from the repository root, with the FCS files in FCS_SORT_DIR:  Rscript 02_sortseq/07_sort_gating.R   (seconds)
## Writes results/sort_gating_counts.tsv (per sample and gate: events here and on the sorter's printout, percent of the
## parent gate) and results/sort_gating_events.tsv.gz (per event: the deepest gate it passed and its sort gate)
source("config.R")
source("R/fcs.R")
source("R/sort_gating.R")
suppressPackageStartupMessages(library(data.table))

sort_gate_pattern <- "^P[0-9]+$|^gneg$|^gpos$"
sg <- read_sort_gating()
counts <- list(); events <- list()
for (i in seq_len(nrow(sg$samples))) {
  s <- sg$samples[i, ]
  f <- file.path(FCS_SORT_DIR, s$fcs_file)
  if (!file.exists(f)) stop("missing FCS file ", f)
  ev <- read_fcs(f)$data
  ev <- ev[seq_len(min(nrow(ev), s$events_in_printout)), , drop = FALSE]
  m <- gate_events(ev, s$sample, sg)$member
  g <- unique(sg$gates[sg$gates$sample == s$sample, c("gate", "name", "parent")])
  g <- rbind(data.frame(gate = "all", name = "All events", parent = NA), g)
  here <- vapply(g$gate, function(k) sum(m[[k]]), 0)
  sorter <- sg$counts$sorter_events[match(paste(s$sample, g$gate), paste(sg$counts$sample, sg$counts$gate))]
  counts[[i]] <- data.table(sample = s$sample, fcs_file = s$fcs_file, gate = g$gate, name = g$name, parent = g$parent,
                            events = here, sorter_events = sorter, difference = here - sorter,
                            percent_of_parent = 100 * here / here[match(g$parent, g$gate)],
                            sorter_percent_of_parent = 100 * sorter / sorter[match(g$parent, g$gate)])
  nested <- intersect(c("cells", "sca", "scb", "mch"), names(m))
  level <- Reduce(`+`, lapply(nested, function(k) as.integer(m[[k]])))
  which_sort <- rep("", nrow(ev))
  for (k in grep(sort_gate_pattern, names(m), value = TRUE)) which_sort[m[[k]]] <- k
  events[[i]] <- data.table(sample = s$sample, event = seq_len(nrow(ev)), level = level, sort_gate = which_sort)
}
counts <- rbindlist(counts)
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
fwrite(counts, results_path("sort_gating_counts.tsv"), sep = "\t")
fwrite(rbindlist(events), results_path("sort_gating_events.tsv.gz"), sep = "\t")
