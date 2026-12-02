## Scoring of the sort-seq integrations, shared by 02_sortseq/01_score_integrations.R and 02_sortseq/06_itr_scores.R.
## Sourced after config.R.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
})

## Words: a pool (HP) is a hopping pool, a screen is the set of pools scored together, and a bin is a sorted gate.
## The tables keep the column names of the original processing script, which calls a bin "pool" (columns pool, n_pools).

## The E2861 tables of the first sort of pools 1-3 of the -5SE screen are named by pool number.
e2861_samples <- c(HP1_mindepth1 = "HP2396#1-mT_rep1",
                   HP2_mindepth1 = "HP2396#2-mT_rep1",
                   HP3_mindepth1 = "HP2396#3-mT_rep1")

## Library reactions left out before scoring. The reactions of one bin are technical replicates of the same tagmented
## DNA, so a real integration appears in all of them in proportion to their size. In these reactions integrations sit
## in only some reactions of the bin and are faint copies of sites that are deep in other pools: carry-over between
## wells of the library preparation, not clones. They were flagged on that pattern alone, without the scores.
tubes_excluded <- tribble(
  ~HP,                ~pool, ~tag_reaction,
  "HP2712#1-slanted", "P4",  "TAG1",
  "HP2712#1-slanted", "P4",  "TAG2",
  "HP2712#1-slanted", "P4",  "TAG3",
  "HP2396#2-mT_rep1", "P5",  "TAG1"
)

## The screen each pool is scored in. All pools were launched from the same site, 5 kb upstream of Nanog.
pools <- tribble(
  ~HP,                 ~screen,
  "HP2396#1-mT_rep1",  "HP2396_pools1-3",
  "HP2396#2-mT_rep1",  "HP2396_pools1-3",
  "HP2396#3-mT_rep1",  "HP2396_pools1-3",
  "HP2396#3-mT",       "HP2396_pool3_round2",
  "HP2396#3-GFP",      "HP2396_pool3_GFP",
  "HP2712#1-slanted",  "HP2712_slanted",
  "HP2715#1",          "HP2715_pools1-3",
  "HP2715#2",          "HP2715_pools1-3",
  "HP2715#3",          "HP2715_pools1-3"
)

## One row per screen. The pools of a screen share the filters and the value subtracted, and each pool is normalized to
## its own baseline. The thresholds were set per screen for its sequencing depth:
##   min_read_count  reads of the integration in all bins, from the collapsed table
##   min_reads       Tn5 ends of an integration in one bin and one library reaction
##   min_read_total  Tn5 ends of an integration after scoring
## The minCMV-GFP screen subtracts the floor calibrated on the RNA-seq clones (GFP_FLOOR, Supplementary Figure S1)
## instead of its measured autofluorescence.
screens <- tribble(
  ~screen,               ~min_read_count, ~min_reads, ~min_read_total, ~autofluorescence,
  "HP2396_pool3_round2", 5,               1,          10,              AUTOFLUORESCENCE_MTURQ,
  "HP2396_pool3_GFP",    10,              1,          10,              GFP_FLOOR,
  "HP2712_slanted",      10,              2,          20,              AUTOFLUORESCENCE_MTURQ,
  "HP2396_pools1-3",     5,               2,          10,              AUTOFLUORESCENCE_MTURQ,
  "HP2715_pools1-3",     5,               1,          20,              AUTOFLUORESCENCE_MTURQ
)

## The pipeline writes the bin and the library reaction of a Tn5 end as a letter (a = 1, b = 2, ...).
code_letters   <- letters[1:14]
bin_names      <- setNames(paste0("P", 1:14), code_letters)
reaction_names <- setNames(paste0("TAG", 1:14), code_letters)

## ---- reading ------------------------------------------------------------------------------------------
read_fluorescence_table <- function(path = FLUORESCENCE_TABLE) {
  raw <- read.delim(path, sep = ";", colClasses = "character")
  as_number <- function(x) as.numeric(gsub(",", "", x))      # the sorter export writes thousands separators
  tibble(HP = raw$HP, pool = raw$pool,
         mean_fluorescence = as_number(raw$mean_fluorescence),
         abundance = as_number(raw$abundance))
}

read_insertion_table <- function(file, sample) {
  raw <- read.delim(file, quote = "", colClasses = "character")
  tibble(HP = sample, chr = raw$chr, start = as.numeric(raw$start), strand = raw$strand,
         read_count = as.numeric(raw$read_count), mapq = as.numeric(raw$mapq), tn5_ends = raw$tn5_ends)
}

read_insertion_tables <- function() {
  files <- tibble(file = unlist(lapply(INSERTION_DIRS, function(d) list.files(data_path(d), recursive = TRUE, full.names = TRUE)))) %>%
    mutate(sample = str_remove(basename(file), "\\..*")) %>%
    dplyr::filter(!str_detect(sample, "_mindepth") | sample %in% names(e2861_samples)) %>%
    mutate(HP = coalesce(unname(e2861_samples[sample]), sample)) %>%
    dplyr::filter(HP %in% pools$HP)
  stopifnot("a pool has no insertion table" = all(pools$HP %in% files$HP),
            "a pool has more than one insertion table" = !anyDuplicated(files$HP))
  bind_rows(map2(files$file, files$HP, read_insertion_table))
}

## One row per Tn5 end, from codes such as "cc-233r1": bin, library reaction, offset, orientation letter (the ITR the
## end was read from), duplicate reads.
expand_tn5_ends <- function(insertions) {
  ends <- insertions %>%
    mutate(code = str_split(tn5_ends, ",")) %>%
    unnest(code) %>%
    extract(code, into = c("pool", "tag_reaction", "tn5_end", "direction", "duplicate_reads"),
            regex = "^([A-Za-z])([A-Za-z])(-?[0-9]+)([A-Za-z])([0-9]+)$") %>%
    mutate(pool = unname(bin_names[pool]),
           tag_reaction = unname(reaction_names[tag_reaction]),
           duplicate_reads = as.numeric(duplicate_reads)) %>%
    dplyr::select(HP, chr, start, strand, direction, read_count, mapq, pool, tag_reaction, duplicate_reads)
  stopifnot("a Tn5 end could not be parsed" = !anyNA(ends$pool), !anyNA(ends$tag_reaction), !anyNA(ends$direction))
  ends
}

read_tn5_ends <- function() {
  read_insertion_tables() %>%
    expand_tn5_ends() %>%
    anti_join(tubes_excluded, by = c("HP", "pool", "tag_reaction"))
}

## ---- scoring ------------------------------------------------------------------------------------------
## The mapping reference carried the launch-site cassette and the Nanog-P2A-mTurquoise2 tag, so positions past each
## insert are shifted back to mm10. An integration inside the tag has no mm10 position and is placed at the stop codon.
## Applied after scoring, so the baseline window is judged in reference coordinates (no integration falls in the
## 0.6-2.8 kb where the two differ).
convert_to_mm10 <- function(dt) {
  dt %>%
    mutate(
      start = if_else(chr == "chr6" & start > CASSETTE_SHIFT_AT, start + CASSETTE_SHIFT, start),
      start = case_when(
        chr == "chr6" & start >= TAG_SHIFT_AT & start <= TAG_SHIFT_AT + TAG_SHIFT ~ TAG_SHIFT_AT,
        chr == "chr6" & start > TAG_SHIFT_AT + TAG_SHIFT ~ start - TAG_SHIFT,
        TRUE ~ start))
}

## Tn5 ends -> reads per integration, ITR, bin and library reaction. A Tn5 end counts once, whatever its duplicate
## reads, so that PCR amplification does not weigh into the score.
collapse_tn5_reads <- function(tn5_ends, fluorescence, min_read_count, min_reads) {
  tn5_ends %>%
    dplyr::filter(read_count >= min_read_count, mapq >= MIN_MAPQ) %>%
    group_by(HP, chr, start, strand, direction, read_count, mapq, pool, tag_reaction) %>%
    summarise(reads = n(), .groups = "drop") %>%
    left_join(fluorescence, by = c("HP", "pool")) %>%
    dplyr::filter(reads >= min_reads)
}

## The weight of each bin for an integration and ITR: its reads in the bin as a share of all reads of that bin (which
## corrects for the sequencing depth of the bin), times the share of the sorted cells in the bin, normalized over the
## bins. This is the share of the integration's cells in each bin.
bin_weights <- function(raw_data) {
  reads_in_bin <- raw_data %>%
    group_by(HP, direction, pool) %>%
    summarise(read_count_pool = sum(reads, na.rm = TRUE), .groups = "drop")
  raw_data %>%
    group_by(chr, start, strand, direction, HP, pool, mean_fluorescence, abundance) %>%
    summarise(read_count = sum(reads), .groups = "drop") %>%
    left_join(reads_in_bin, by = c("HP", "direction", "pool")) %>%
    mutate(rel_abundance = (read_count / read_count_pool) * abundance) %>%
    group_by(HP, chr, start, strand, direction) %>%
    mutate(total_rel_abundance = sum(rel_abundance, na.rm = TRUE),
           weight = if_else(total_rel_abundance > 0, rel_abundance / total_rel_abundance, NA_real_)) %>%
    ungroup()
}

## The score: the mean fluorescence of the bins weighted by bin_weights(). The mean of a gate, not its median, so that
## the subtraction of the autofluorescence stays valid. Each ITR is scored on its own and the two scores are averaged.
calculate_fluorescence_score <- function(raw_data) {
  per_itr <- raw_data %>%
    group_by(HP, chr, start, strand, direction) %>%
    summarise(reads_total = sum(reads), n_pools = n_distinct(pool), .groups = "drop")
  mfi <- bin_weights(raw_data) %>%
    group_by(HP, chr, start, strand, direction) %>%
    summarise(mean_MFI = if_else(all(is.na(weight)), NA_real_, sum(weight * mean_fluorescence, na.rm = TRUE)),
              .groups = "drop")
  left_join(per_itr, mfi, by = c("HP", "chr", "start", "strand", "direction")) %>%
    dplyr::filter(n_pools > 1) %>%                     # in one bin the score would be that bin's MFI, whatever the integration
    group_by(HP, chr, start, strand) %>%
    summarise(mean_MFI = mean(mean_MFI, na.rm = TRUE),
              read_total = sum(reads_total),
              n_pools = mean(n_pools),
              .groups = "drop")
}

## Poisson bootstrap: every count of an integration in a bin and reaction is redrawn from a Poisson distribution with
## the observed count as its mean, and the score is recomputed. The seed is set per screen.
bootstrap_fluorescence_score <- function(collapsed, B = N_BOOT, seed = SEED) {
  set.seed(seed)
  scores <- calculate_fluorescence_score(collapsed)
  replicates <- map(seq_len(B), function(i) {
    collapsed %>%
      mutate(reads = rpois(n(), reads)) %>%
      calculate_fluorescence_score() %>%
      dplyr::select(HP, chr, start, strand, mean_MFI)
  })
  intervals <- bind_rows(replicates) %>%
    group_by(HP, chr, start, strand) %>%
    summarise(mean_MFI_b  = mean(mean_MFI, na.rm = TRUE),
              MFI_lower_b = quantile(mean_MFI, BOOT_CI[1], na.rm = TRUE, names = FALSE),
              MFI_upper_b = quantile(mean_MFI, BOOT_CI[2], na.rm = TRUE, names = FALSE),
              .groups = "drop")
  left_join(scores, intervals, by = c("HP", "chr", "start", "strand"))
}

## The response: log2((score - a) / (baseline - a)), a the value subtracted. The baseline of a pool is the median score
## of its well-measured integrations outside the Nanog locus. A score or bound at or below a has no log2 and stays NaN.
normalize_nanog_expression <- function(dt, autofluorescence) {
  dt <- dt %>%
    mutate(nanog_region = if_else(chr == "chr6" & start > LOCUS_WIDE[1] & start < LOCUS_WIDE[2],
                                  "Inside Nanog locus", "Outside Nanog locus"))
  baseline <- dt %>%
    dplyr::filter(nanog_region == "Outside Nanog locus", n_pools >= BASELINE_MIN_POOLS, read_total > BASELINE_MIN_READS) %>%
    group_by(HP) %>%
    summarise(median_MFI_s = median(mean_MFI, na.rm = TRUE), .groups = "drop")
  log2_response <- function(mfi, baseline) suppressWarnings(log2(mfi - autofluorescence) - log2(baseline - autofluorescence))
  dt %>%
    left_join(baseline, by = "HP") %>%
    arrange(HP, chr, start, strand) %>%
    relocate(nanog_region, read_total, .after = strand) %>%
    mutate(log2_MFI   = log2_response(mean_MFI, median_MFI_s),
           log2_lower = log2_response(MFI_lower_b, median_MFI_s),
           log2_upper = log2_response(MFI_upper_b, median_MFI_s))
}

## The share of an integration's cells in each bin (Figure 1F): the weights averaged over the ITRs as the score is (an
## ITR without reads in a bin counts 0 there), so that sum(share x bin MFI) is the integration's mean_MFI.
gate_shares <- function(raw_data) {
  itrs <- raw_data %>%
    group_by(HP, chr, start, strand, direction) %>%
    summarise(n_pools = n_distinct(pool), .groups = "drop") %>%
    dplyr::filter(n_pools > 1)
  bin_weights(raw_data) %>%
    semi_join(itrs, by = c("HP", "chr", "start", "strand", "direction")) %>%
    group_by(HP, chr, start, strand, pool) %>%
    summarise(share = sum(weight, na.rm = TRUE), .groups = "drop") %>%
    left_join(count(itrs, HP, chr, start, strand, name = "n_itr"), by = c("HP", "chr", "start", "strand")) %>%
    mutate(share = share / n_itr) %>%
    dplyr::select(-n_itr)
}

collapse_screen <- function(spec, tn5_ends, fluorescence) {
  tn5_ends %>%
    dplyr::filter(HP %in% pools$HP[pools$screen == spec$screen]) %>%
    collapse_tn5_reads(fluorescence, min_read_count = spec$min_read_count, min_reads = spec$min_reads)
}
