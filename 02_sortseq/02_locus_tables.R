## Marks the integrations that are set aside from the figures. Changes no score.
##
##   launch site  the position of the SB before it hopped (HOME_SITE): the pipeline reports several mismapped calls there,
##                and cells that kept the SB there cannot have restored the reporter
##   Nanog exon   the 5' UTR and exons of Nanog (NANOG_EXONS): an SB there can break the reading frame, so mTurquoise2 no
##                longer reports Nanog. Only in the Nanog-mTurquoise2 screens; the minCMV-GFP reporter does not depend on it.
##
## Run from the repository root:  Rscript 02_sortseq/02_locus_tables.R
## Writes results/sortseq_locus_<screen>.tsv: the scores of 01_score_integrations.R with a column set_aside ("" = drawn)
source("config.R")

mark_set_asides <- function(d) {
  on_chr6 <- d$chr == "chr6"
  frame_matters <- d$screen != "HP2396_pool3_GFP"
  set_aside <- ifelse(on_chr6 & d$start >= HOME_SITE[1] & d$start <= HOME_SITE[2], "launch site",
               ifelse(on_chr6 & frame_matters & d$start %in% NANOG_EXONS, "Nanog exon", ""))
  cbind(d[, 1:match("strand", names(d))], set_aside = set_aside, d[, -(1:match("strand", names(d)))])
}

score_files <- list.files(RESULTS_DIR, pattern = "^sortseq_scores_.*\\.tsv$", full.names = TRUE)
stopifnot("run 02_sortseq/01_score_integrations.R first" = length(score_files) > 0)
for (f in score_files) {
  locus <- mark_set_asides(read.delim(f, stringsAsFactors = FALSE))
  write.table(locus, results_path(sub("^sortseq_scores_", "sortseq_locus_", basename(f))),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(locus$screen[1], ": ", nrow(locus), " integrations, ",
          sum(locus$set_aside == "launch site"), " at the launch site, ", sum(locus$set_aside == "Nanog exon"), " in a Nanog exon")
}
