## The score of every integration from the 5' and from the 3' ITR library separately (Figure 2B). The two ITR libraries
## are independent PCR and library reactions on the same tagmented DNA, so their agreement measures the reproducibility of
## the library preparation, mapping and counting (not of the sort).
##
## The ITR of a Tn5 end is read from its orientation letter, r = 5' ITR and f = 3' ITR. This was deduced from the data: for
## an SB on the + strand the 5' ITR flank lies left of the integration site, for an SB on the - strand right of it, and
## 276 of the 278 single-orientation rows of HP2715#1 inside the Nanog TAD follow that assignment.
##
## Run from the repository root:  Rscript 02_sortseq/06_itr_scores.R   (about 2 minutes; needs 01_score_integrations.R)
## Writes results/sortseq_itr_scores_HP2396_pools1-3.tsv: per scored integration of the -5SE screen the MFI of each ITR and
## its log2 response over the baseline of the pool (NA where an ITR did not see the integration in two bins)
source("config.R")
source("R/sortseq_scoring.R")

ITR_OF_LETTER <- c(r = "5prime", f = "3prime")

itr_scores <- function(collapsed) {
  bin_weights(collapsed) %>%
    group_by(HP, chr, start, strand, direction) %>%
    summarise(mfi = if_else(all(is.na(weight)), NA_real_, sum(weight * mean_fluorescence, na.rm = TRUE)),
              n_bins = n_distinct(pool), .groups = "drop") %>%
    dplyr::filter(n_bins > 1) %>%
    mutate(itr = unname(ITR_OF_LETTER[direction])) %>%
    dplyr::select(HP, chr, start, strand, itr, mfi) %>%
    pivot_wider(names_from = itr, values_from = mfi, names_prefix = "mfi_")
}

fluorescence <- read_fluorescence_table()
tn5_ends <- read_tn5_ends()
spec <- screens[screens$screen == "HP2396_pools1-3", ]
wide <- itr_scores(collapse_screen(spec, tn5_ends, fluorescence)) %>%
  convert_to_mm10() %>%
  mutate(start = as.numeric(start)) %>%
  # integrations inside the tag all sit at the stop codon on mm10 and cannot be told apart
  group_by(HP, chr, start, strand) %>% dplyr::filter(n() == 1L) %>% ungroup()
for (column in c("mfi_5prime", "mfi_3prime")) if (!column %in% names(wide)) wide[[column]] <- NA_real_
af <- spec$autofluorescence
out <- read.delim(results_path(paste0("sortseq_scores_", spec$screen, ".tsv")), stringsAsFactors = FALSE) %>%
  mutate(start = as.numeric(start)) %>%
  dplyr::select(screen, HP, chr, start, strand, nanog_region, mean_MFI, median_MFI_s, log2_MFI) %>%
  left_join(wide, by = c("HP", "chr", "start", "strand")) %>%
  mutate(log2_5prime = suppressWarnings(log2((mfi_5prime - af) / (median_MFI_s - af))),
         log2_3prime = suppressWarnings(log2((mfi_3prime - af) / (median_MFI_s - af))))
write.table(out, results_path(paste0("sortseq_itr_scores_", spec$screen, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
