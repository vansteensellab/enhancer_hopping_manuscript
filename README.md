# Code for *Systematic enhancer relocation reveals the impact of genomic context on regulatory activity*

Analysis code for the enhancer-hopping study of the *Nanog* locus: mapping of Sleeping Beauty (SB) integrations, sort-seq
scoring, FACS of single-copy insertion lines, allele-specific RNA-seq, contact frequency from RCMC and Micro-C, and pA-DamID.

The scripts write the tables the figures are drawn from into `results/`. `08_figures/` turns the saved figures into PDFs.
Supplementary Tables S1-S4 are in `supplementary_tables/` as published.

## Contents

| Folder | What it does |
|---|---|
| `01_integration_mapping/` | Snakemake workflow: SB integration sites from tagmentation-mapping reads (runs on a cluster) |
| `02_sortseq/` | per-integration fluorescence scores, the locus tables, profiles along the locus and the statistics the panels print |
| `03_facs/` | the single-copy insertion lines on one calibrated scale, and their fold changes |
| `04_rnaseq/` | allele-specific RNA-seq: counts, copy number, DESeq2 models per group and per site, the GFP floor |
| `05_contact/` | virtual 4C from RCMC and Micro-C, the response against contact, the maps of Figures 1A and 7 |
| `06_padamid/` | pA-DamID profiles and domainograms |
| `08_figures/` | renders the saved figures to PDF, one page per panel |
| `R/` | functions shared by more than one folder |
| `supplementary_tables/` | Supplementary Tables S1-S4 as published (not built by the scripts) |
| `data/` | small inputs (see `data/README.md`) |
| `config.R` | every path, coordinate, threshold and seed |

Each folder has a README with its scripts, inputs, outputs and the panels they feed.

## How to run

1. Install R 4.6.1 and the packages below.
2. Download the large inputs (see Data) into one folder and point `DATA_DIR` at it, either with the environment variable
   `NANOG_DATA` or in a file `config_local.R` next to `config.R`:
   ```r
   DATA_DIR <- "/path/to/data"
   ```
3. Run the numbered scripts of each folder in order, from the repository root (`Rscript 02_sortseq/01_score_integrations.R`),
   folder by folder in this order:
   ```
   01_integration_mapping (Snakemake)
   02_sortseq -> 03_facs -> 05_contact -> 04_rnaseq -> 06_padamid -> 08_figures
   ```
   `05_contact` comes before `04_rnaseq` because the per-site models read the Micro-C contacts; `04_rnaseq` needs the
   sort-seq scores of `02_sortseq`. Scripts read only from `data/`, `results/` and `DATA_DIR`, and write only to `results/`.

Run times on one desktop core: the sort-seq bootstrap about 30 minutes, the pA-DamID read counting about 8 minutes and the
domainograms about 10 minutes, the pA-DamID sensitivity about 25 minutes, the Micro-C extraction a few minutes; every other
script seconds to a few minutes.

## Seeds

Every random draw is seeded from `config.R`, so a second run gives the same tables:

| Seed | Draw |
|---|---|
| `SEED` (123) | Poisson bootstrap of the sort-seq scores |
| `SEED_FIG` + offset + `seed_index` | the random subsets of the sort-seq profiles; `seed_index` per screen is in `R/sortseq_screens.R` |
| `SEED_FACS_MC` | the error draws behind the FACS fold-change intervals |
| `SEED_GFP_FLOOR`, `SEED_GFP_RANGE` | the resampling behind the intervals of Supplementary Figure S1 |
| `SEED_PADAMID` (1818) | the 50,000 fragments of the pA-DamID LOESS fit |
| `set.seed(1)` in `map_insertions.R` | the pick among tied positions in the mapping workflow |

The bootstrap draws also depend on the row order of dplyr (1.1 or later). The mapping workflow resolves tied positions at
random with a fixed seed (`set.seed(1)` in `01_integration_mapping/map_insertions.R`); the published insertion tables were
made before that seed was added and can differ at tied positions.

## Figure panels

| Panel | Script | Output in `results/` |
|---|---|---|
| 1A | `05_contact/05_figure1_maps.R` | `fig1_microc_band.tsv.gz`, `fig1_chip.tsv.gz` |
| 1B-D | (schematics) | |
| 1E | `02_sortseq/05_figure1.R` | `fig1_integration_bins.tsv` |
| 1F | `02_sortseq/05_figure1.R` | `fig1_gate_shares.tsv` |
| 2A, 3B, 3E | `02_sortseq/03_profiles.R`, `04_screen_statistics.R` | `sortseq_profiles.tsv.gz`, `sortseq_locus_*.tsv`, `sortseq_counts.tsv` |
| 2B | `02_sortseq/06_itr_scores.R` | `sortseq_itr_scores_HP2396_pools1-3.tsv` |
| 2C | `02_sortseq/04_screen_statistics.R` | `sortseq_statistics.tsv` |
| 3A, 5B | `03_facs/02_figure_values.R` | `fig3a_facs.csv`, `fig5b_facs.csv` |
| 3C | `02_sortseq/03_profiles.R`, `04_screen_statistics.R` | `sortseq_bins.tsv`, `sortseq_statistics.tsv` |
| 3D | `02_sortseq/04_screen_statistics.R` | `sortseq_locus_*.tsv`, `sortseq_histograms.tsv` |
| 3F | `02_sortseq/04_screen_statistics.R` | `sortseq_statistics.tsv` |
| 4A | `05_contact/01_virtual_4c.R`, `02_response_vs_contact.R`; `02_sortseq/03_profiles.R` | `rcmc_virtual4c.tsv`, `rcmc_differential_4c.tsv`, `h3k27ac_track_100bp.tsv`, `sortseq_profiles.tsv.gz` |
| 4B-G, S2A-D | `05_contact/02_response_vs_contact.R` | `rcmc_integrations.tsv`, `rcmc_response_statistics.tsv` |
| 5A | (schematic) | |
| 5C | `02_sortseq/03_profiles.R`, `04_screen_statistics.R` | `sortseq_profiles_strand.tsv.gz`, `sortseq_counts.tsv` |
| 6A, 6B | `04_rnaseq/03_allele_deseq2.R` | `rnaseq_fig6_plotdata.rds`, `rnaseq_fig6_values.tsv` |
| 6C | `04_rnaseq/05_figure6_clones.R` (annotation: `03_allele_deseq2.R`) | `rnaseq_fig6C.tsv` |
| 6D, 6E | `04_rnaseq/05_figure6_clones.R` | `rnaseq_fig6DE_points.tsv`, `rnaseq_fig6_clone_values.tsv` |
| 6F | `04_rnaseq/05_figure6_clones.R` | `rnaseq_fig6F_pairs.tsv` |
| 7A-D | `06_padamid/02_domainograms.R`, `05_contact/04_microc_regions.R` | `padamid_domainograms.tsv.gz`, `padamid_windows.tsv`, `padamid_runs.tsv`, `microc_regions.json` |
| S1A-D | `04_rnaseq/06_gfp_floor.R` | `sortseq_gfp_floor*.tsv` |
| S3A-C | `04_rnaseq/04_site_models.R` (contacts: `05_contact/03_microc_site_contacts.R`) | `rnaseq_sites.tsv`, `rnaseq_site_pairs.tsv` |
| S4A-C | `02_sortseq/07_sort_gating.R` | `sort_gating_counts.tsv`, `sort_gating_events.tsv.gz` |
| S5A-C | `06_padamid/02_domainograms.R` | `padamid_domainograms.tsv.gz` |
| Table S2 (values) | `04_rnaseq/01_counts_to_core.R`, `03_allele_deseq2.R`; `06_padamid/01_gatc_counts_qc.R` | `rnaseq_library_depth.tsv`, the size factors in `rnaseq_core.rds`; `padamid_totals.tsv` |
| Table S4 (values) | `03_facs/01_calibrate.R`, `04_fold_changes.R` | `facs_readings.csv`, `facs_levels_*.csv`, `facs_fold_changes.csv` |

Every sort-seq panel starts from `02_sortseq/01_score_integrations.R` and `02_locus_tables.R`. The ChIP-seq, CTCF-site and
gene tracks along the locus are drawn from public data (see Data), not from a script here.

## Data

| Data | Accession | Read by |
|---|---|---|
| Tagmentation mapping of the hopping pools | *(to be filled in)* | `01_integration_mapping`; collapsed insertion tables: `02_sortseq` |
| FCS files of the sorts | *(to be filled in)* | `02_sortseq/07_sort_gating.R` |
| Allele-specific RNA-seq of the clones | *(to be filled in)* | `04_rnaseq` |
| pA-DamID (counts per GATC fragment) | *(to be filled in)* | `06_padamid` |
| RCMC of RAD21-mAID mESCs (Goel et al. 2023) | GSE207225 (GSM6281849, GSM6281851, GSM6281852) | `05_contact` |
| Micro-C of mESCs, merged (Jusuf et al. 2026) | GSE286495 | `05_contact` |
| ChIP-seq of E14 mESCs in 2i (H3K27ac GSM1856426, H3K4me3 GSM590112, H3K36me3 GSM590120, H3K27me3 GSM2779214, H3K9me2 GSM2051618), RAD21 (GSE137272), CTCF | see `CHIP_TRACKS` in `config.R` | `04_rnaseq`, `05_contact` |
| mm10-to-mm39 chain | UCSC Genome Browser | `04_rnaseq`, `05_contact` |
| GENCODE vM25 basic annotation | GENCODE | `04_rnaseq` |

The file names each script expects are in `config.R`.

## Software

R 4.6.1 with:

| Package | Version | | Package | Version |
|---|---|---|---|---|
| apeglm | 1.34.0 (Bioconductor) | | jsonlite | 2.0.0 |
| BiocGenerics | 0.58.1 (Bioconductor) | | openxlsx | 4.2.9 |
| data.table | 1.18.6.1 | | purrr | 1.2.2 |
| DESeq2 | 1.52.0 (Bioconductor) | | R.utils | 2.13.0 (for reading .gz with data.table) |
| dplyr | 1.2.1 | | rtracklayer | 1.72.0 (Bioconductor) |
| GenomicRanges | 1.64.0 (Bioconductor) | | stringr | 1.6.0 |
| hdf5r | 1.3.16 | | tibble | 3.3.1 |
| IRanges | 2.46.0 (Bioconductor) | | tidyr | 1.3.2 |

DESeq2 and apeglm versions are part of the result. The tools of the mapping workflow are listed in
`01_integration_mapping/README.md`; `08_figures` needs Google Chrome or Chromium.

## Citation and licence

*(to be filled in: `CITATION.cff` and `LICENSE`)*
