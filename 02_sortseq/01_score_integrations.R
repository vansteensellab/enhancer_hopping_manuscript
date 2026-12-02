## Scores every integration of the sort-seq screens: the Tn5 ends of an integration in each sorted bin give a weighted
## mean fluorescence (MFI), a Poisson bootstrap gives its 95% interval, and the score is expressed as a log2 fold-change
## over the baseline of its pool. Also writes the share of each integration's cells in each bin (Figure 1F).
##
## Run from the repository root:  Rscript 02_sortseq/01_score_integrations.R   (about 30 minutes, nearly all bootstrap)
## Writes results/sortseq_scores_<screen>.tsv and results/sortseq_gate_shares_<screen>.tsv
source("config.R")
source("R/sortseq_scoring.R")

score_screen <- function(spec, tn5_ends, fluorescence) {
  collapsed <- collapse_screen(spec, tn5_ends, fluorescence)
  scored <- collapsed %>%
    bootstrap_fluorescence_score() %>%
    normalize_nanog_expression(autofluorescence = spec$autofluorescence) %>%
    dplyr::filter(read_total >= spec$min_read_total)
  key <- c("HP", "chr", "start", "strand")
  shares <- gate_shares(collapsed) %>% semi_join(scored, by = key)

  # The gate shares must rebuild every score exactly.
  rebuilt <- shares %>%
    left_join(fluorescence, by = c("HP", "pool")) %>%
    summarise(mfi = sum(share * mean_fluorescence), .by = all_of(key)) %>%
    inner_join(dplyr::select(scored, all_of(key), mean_MFI), by = key)
  stopifnot(nrow(rebuilt) == nrow(scored), max(abs(rebuilt$mfi / rebuilt$mean_MFI - 1)) < 1e-12)

  list(scores = scored %>% convert_to_mm10() %>% mutate(screen = spec$screen, .before = 1),
       shares = shares %>% mutate(start_reference = start) %>% convert_to_mm10() %>% mutate(screen = spec$screen, .before = 1))
}

fluorescence <- read_fluorescence_table()
tn5_ends <- read_tn5_ends()
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
for (i in seq_len(nrow(screens))) {
  message("Scoring ", screens$screen[i])
  result <- score_screen(screens[i, ], tn5_ends, fluorescence)
  write.table(result$scores, results_path(paste0("sortseq_scores_", screens$screen[i], ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(result$shares, results_path(paste0("sortseq_gate_shares_", screens$screen[i], ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
