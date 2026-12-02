# 02_sortseq

Scores every SB integration of the sort-seq screens and turns the scores into the tables of the sort-seq panels.

| Script | What it does | Writes (`results/`) | Panels | Time |
|---|---|---|---|---|
| `01_score_integrations.R` | weighted mean fluorescence (MFI) of each integration from its Tn5 ends per sorted bin; Poisson bootstrap interval; log2 fold-change over the pool baseline; share of its cells per bin | `sortseq_scores_<screen>.tsv`, `sortseq_gate_shares_<screen>.tsv` | all sort-seq panels | ~30 min |
| `02_locus_tables.R` | marks the integrations left out of the figures (launch site; Nanog exons in the mTurquoise2 screens) | `sortseq_locus_<screen>.tsv` | all sort-seq panels | s |
| `03_profiles.R` | profiles along the locus: the median and band of 1,000 interpolated random subsets; 5-kb bins around the TSS | `sortseq_profiles.tsv.gz`, `sortseq_profiles_strand.tsv.gz`, `sortseq_bins.tsv` | 2A, 3B, 3C, 3E, 4A, 5C | ~2 min |
| `04_screen_statistics.R` | the correlations, counts and histogram lines the panels print | `sortseq_statistics.tsv`, `sortseq_counts.tsv`, `sortseq_histograms.tsv` | 2A, 2C, 3B-F, 5C | s |
| `05_figure1.R` | integrations per 5-kb bin; bin shares of three example integrations | `fig1_integration_bins.tsv`, `fig1_gate_shares.tsv` | 1E, 1F | s |
| `06_itr_scores.R` | the score from the 5' and from the 3' ITR library separately | `sortseq_itr_scores_HP2396_pools1-3.tsv` | 2B | ~2 min |
| `07_sort_gating.R` | applies the digitized sort gates to the sorter's FCS files and counts events per gate | `sort_gating_counts.tsv`, `sort_gating_events.tsv.gz` | S4 | s |
| `08_pool_agreement.R` | agreement between replicate pools (quoted in the Results, no panel) | `sortseq_pool_agreement.tsv` | | s |

Run in this order; 05-08 only need 01 and 02. Shared code: `R/sortseq_scoring.R` (scoring), `R/sortseq_screens.R` (which
screen each panel draws), `R/fcs.R` and `R/sort_gating.R` (07).

**Inputs.** The collapsed insertion tables of `01_integration_mapping` (`DATA_DIR/<INSERTION_DIRS>`), the MFI of every
sorted bin (`data/hopping_pool_fluorescence.csv`), and for 07 the FCS files (`FCS_SORT_DIR`) and `data/sort_gating/`.

## Screens

| Key in the figures | Locus table | Panels |
|---|---|---|
| `HP2396` | `HP2396_pools1-3` (-5SE, Nanog-mTurquoise2, pools 1-3) | 2A-C, 4, 6D |
| `HP2715` | `HP2715_pools1-3` (-45SE) | 3B, 3C, S2 |
| `HP2396_GFP` | `HP2396_pool3_GFP` (minCMV-GFP reporter) | 3D, 3E, 3F, S1 |
| `HP2396_p3` | `HP2396_pools1-3`, pool `HP2396#3-mT_rep1` | 3F |
| `HP2396_mT3` | `HP2396_pool3_round2` | 3D |
| `HP2712_sl_bc` | `HP2712_slanted`, on the common baseline | 5C |

## Choices worth knowing

- **Baseline.** A pool's baseline is the median score of integrations outside chr6:122.3-122.9 Mb that were seen in at
  least 3 bins with more than 30 reads. Autofluorescence (50 a.u. for mTurquoise2) is subtracted first; the GFP screen uses
  the floor of 567 a.u. calibrated in `04_rnaseq/06_gfp_floor.R`.
- **Read thresholds** differ per screen with sequencing depth (`screens` in `R/sortseq_scoring.R`).
- **Profiles.** Each line interpolates a random subset of floor(min(n / 3, 5 sqrt(n))) integrations, drawn without
  replacement: each integration is in at most a third of the lines, and screens above 225 integrations are capped at
  5 sqrt(n). Band: 2.5-97.5% of the lines for a whole screen, 5-95% per strand (Figure 5C).
- **HP2712** has a shifted baseline (attributed to culture); its scores are moved onto the median baseline of the -5SE
  round-1 and -45SE pools.
- **Excluded reactions.** Four library reactions with a carry-over pattern are left out (`tubes_excluded` in
  `R/sortseq_scoring.R`).
