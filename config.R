## Paths, shared constants and seeds. Every script starts with source("config.R"). Reads no data.

## ---- paths ---------------------------------------------------------------
## The large inputs (count tables, coolers, FCS files) are not in the repository; README.md lists where to download
## them. Point DATA_DIR at that folder with the environment variable NANOG_DATA, or in config_local.R (git-ignored).
if (file.exists("config_local.R")) source("config_local.R")

DATA_DIR    <- Sys.getenv("NANOG_DATA", unset = if (exists("DATA_DIR")) DATA_DIR else "data")
RESULTS_DIR <- Sys.getenv("NANOG_RESULTS", unset = "results")

data_path    <- function(...) file.path(DATA_DIR, ...)
results_path <- function(...) file.path(RESULTS_DIR, ...)

## ---- genome and locus (mm10) ---------------------------------------------
## Allele-specific work uses the autosomes only: chrX is expressed almost only from the CAST/EiJ allele in these lines.
AUTOSOMES <- paste0("chr", 1:19)

BIN_CENTER  <- 122707600L                          # the 5-kb bins of Figure 3C meet here
LOCUS_ZOOM  <- c(122550000L, 122850000L)           # the window of the locus panels
LOCUS_WIDE  <- c(122300000L, 122900000L)           # the window the integration tables cover
INTERP_WIN  <- c(122500000L, 122900000L)           # the window of the interpolated profiles

## The position of the SB before hopping; integrations here are set aside (02_sortseq/02_locus_tables.R).
HOME_SITE   <- c(122702223L, 122702230L)

## 5' UTR and exons of Nanog, +-2 bp. Set aside in the Nanog-mTurquoise2 screens only.
NANOG_EXONS <- c(122707565:(122707934 + 2),
                 (122711538 - 2):(122711803 + 2),
                 (122712629 - 2):(122712715 + 2),
                 (122713114 - 2):(122713548 + 2))
NANOG_BODY  <- c(122707568L, 122714633L)           # integrations inside are left out of Figure 4E

## The mapping reference carried the launch-site cassette and the Nanog-P2A-mTurquoise2 tag, so positions past each
## insert are shifted back to mm10.
CASSETTE_SHIFT     <- 1354L                        # added past chr6:122,702,800
CASSETTE_SHIFT_AT  <- 122702800L
TAG_SHIFT          <- 787L                         # removed past the Nanog stop codon
TAG_SHIFT_AT       <- 122713548L                   # integrations inside the tag go to the stop codon

MM39_TO_MM10 <- 23041L                             # mm39 -> mm10 offset over this region (UCSC chain)

## ---- sort-seq (02_sortseq) -----------------------------------------------
N_BOOT   <- 1000L                                  # Poisson bootstrap replicates per integration
SEED     <- 123L                                   # seed of that bootstrap
BOOT_CI  <- c(0.025, 0.975)

INSERTION_DIRS     <- c("E3109_insertions_collapsed", "E2861_insertions_collapsed")   # under DATA_DIR
FLUORESCENCE_TABLE <- file.path("data", "hopping_pool_fluorescence.csv")              # MFI per sorted bin
FCS_SORT_DIR       <- data_path("fcs_files", "sorting")
SORT_GATING_DIR    <- file.path("data", "sort_gating")

## Autofluorescence subtracted from the sorted MFI (arbitrary units, as measured). The minCMV-GFP screen is scored
## with GFP_FLOOR instead, calibrated on the RNA-seq clones (Supplementary Figure S1; 04_rnaseq/06_gfp_floor.R).
AUTOFLUORESCENCE_MTURQ <- 50
AUTOFLUORESCENCE_GFP   <- 365
GFP_FLOOR        <- 567L
SEED_GFP_FLOOR   <- 20261111L
N_BOOT_GFP_FLOOR <- 1000L
GFP_NEAR         <- c(122701200L, 122706600L)      # the integrations next to the reporter (Supplementary Figure S1)
SEED_GFP_RANGE   <- 20261112L

MIN_MAPQ <- 10L                                    # median mapping quality of an integration's reads
## Baseline of a pool: the median score of the integrations outside the locus seen in at least BASELINE_MIN_POOLS
## sorted bins with more than BASELINE_MIN_READS reads in total.
BASELINE_MIN_POOLS <- 3L
BASELINE_MIN_READS <- 30L
## The pools whose baselines set the common reference of the baseline-corrected screen (Figure 5C).
BASELINE_REFERENCE_POOLS <- c("HP2396#1-mT_rep1", "HP2396#2-mT_rep1", "HP2396#3-mT_rep1", "HP2715#1", "HP2715#2", "HP2715#3")

## Figure 1E: bin width; Figure 1F: three integrations of one pool, by their position in the mapping reference.
FIG1E_BIN_BP   <- 5000L
FIG1F_EXAMPLES <- data.frame(phenotype = c("Delta mTurq2", "Delta -5SE", "WT"), HP = "HP2396#3-mT_rep1",
                             chr = c("chr6", "chr17", "chr6"), start_reference = c(122712707L, 24345810L, 122705256L),
                             strand = "+", stringsAsFactors = FALSE)

## Profiles (02_sortseq/03_profiles.R): N_INTERP random subsets per screen, interpolated onto a GRID_BP grid.
N_INTERP     <- 1000L
## Subset size: k = floor(min(n / 3, 5 sqrt(n))). Each integration is in at most a third of the lines, and large screens
## (n > 225) are capped at 5 sqrt(n) so that the dense region around the launch site does not set the resolution.
subset_size  <- function(n) floor(min(n / 3, 5 * sqrt(n)))
GRID_BP      <- 100L
INTERP_BAND  <- c(0.025, 0.975)
STRAND_BAND  <- c(0.05, 0.95)
BIN_BP       <- 5000L                              # Figure 3C
STRAND_BINS  <- 100L                               # Figure 2C: bins over LOCUS_ZOOM
## Seed of each draw: SEED_FIG + the offset of the kind of draw + the seed_index of the screen (R/sortseq_screens.R).
SEED_FIG           <- 20260924L
SEED_OFFSET_SUBSET <- 0L
SEED_OFFSET_STRAND <- 300L

## ---- FACS (03_facs) ------------------------------------------------------
FACS_WORKBOOK <- file.path("data", "facs_measurement_overview.xlsx")
SEED_FACS_MC  <- 20261101L                         # the draws behind the FACS error bars

## ---- allele-specific RNA-seq (04_rnaseq) ---------------------------------
## One folder per sequencing run under DATA_DIR, keyed by the seq_run column of the sample sheet.
RNASEQ_RUN_DIR  <- c(`7615` = "E2430_RNAseq_GCF7615", `7751` = "E2560_RNAseq_2")
RNASEQ_COUNTS   <- c(`7615` = "genecounts2.txt", `7751` = "total_count_test.csv")
RNASEQ_WASP     <- c(`7615` = "VF240326_gene_counts_WASP.tsv", `7751` = "VF240627_gene_counts_WASP.tsv")
rnaseq_path     <- function(run, file) data_path(RNASEQ_RUN_DIR[[as.character(run)]], file)
## GFP was counted in a separate mapping that also counted Sox2, which puts it on the scale of the other counts.
RNASEQ_GFP_SOX2 <- file.path("E2560_RNAseq_2", "mv20251004_GFP_Sox2_mapped_by_Vini.csv")
GENCODE_GTF     <- file.path("E2560_RNAseq_2", "gencode.vM25.basic.annotation.gtf.gz")
SAMPLE_SHEET    <- file.path("data", "sample_sheet.csv")
MICROC_V4C      <- "microc_v4c.csv.gz"             # written by 05_contact/03_microc_site_contacts.R into results/
CHAIN_MM10_MM39 <- "mm10ToMm39.over.chain"
CTCF_MOTIF_BED  <- file.path("data", "CTCF_mm10_motifs.bed")
CHIP_TRACKS <- c(CTCF     = file.path("chipseq", "6764_1_ME_E1_ATCACG_S1_R1_001.bw"),
                 RAD21    = file.path("chipseq", "GSE137272_Rad21-ChIPseq.bw"),
                 H3K27ac  = file.path("chipseq", "E14_2i_H3K27ac_GSM1856426_SRR2173759_MQ15_sample.bw"),
                 H3K4me3  = file.path("chipseq", "E14_2i_H3K4me3_GSM590112_SRR501771_MQ15_sample.bw"),
                 H3K36me3 = file.path("chipseq", "E14_2i_H3K36me3_GSM590120_SRR064965_MQ15_sample.bw"),
                 H3K27me3 = file.path("chipseq", "E14_2i_H3K27me3_GSM2779214_SRR6025412-5_MQ15_sample.bw"),
                 H3K9me2  = file.path("chipseq", "E14_2i_H3K9me2_GSM2051618_SRR3135538_MQ15_sample.bw"))

FIG6_WINDOW  <- c(122570000L, 122920000L)          # the locus panel of Figure 6C
CORE_REGION  <- c(121700000L, 123700000L)          # the region the locus contact tables cover
EP_LOCUS_RNG <- c(122300000L, 122900000L)          # the Nanog TAD: a site inside is a "locus" site, outside "ectopic"
## The reporter has no CAST copy and is tested on total counts; its TSS is the minCMV promoter.
GFP_REPORTER <- c(start = 122701794L, end = 122702618L, tss = 122702618L)
GFP_LENGTH   <- 720L

## Allelic copy number: a shift of the chromosome-wide median log2(129/CAST) beyond CN_THRESHOLD is divided out.
CN_THRESHOLD    <- 0.3
CN_MIN_READS    <- 20L
CN_EXCLUDE_WIN  <- 1e6                             # Nanog +- this is left out of that median
CN_LOCUS_CENTER <- 122707489L
## Partial gains (cl326 gained 129/Sv chr6 from about 84 to 124 Mb) are measured again from the genes
## EP_LOCAL_CN_GAP to EP_LOCAL_CN_FLANK away from a site.
EP_LOCAL_CN_FLANK     <- 5e6
EP_LOCAL_CN_GAP       <- 5e5
EP_LOCAL_CN_THRESHOLD <- 0.3

MIN_ALLELE_READS <- 10L                            # tested if reached in at least half the clones
MIN_TOTAL_READS  <- 10L                            # and this in at least MIN_TOTAL_LIBS libraries, for total counts
MIN_TOTAL_LIBS   <- 3L
EP_MIN_REF_READS <- 20L

EP_WINDOW        <- 2e5                            # the enhancer allele of a site is inferred from the pairs within this
EP_EXPORT_WINDOW <- 1e6
FIG6F_WINDOW     <- 250000L                        # Figure 6F, Supplementary Figure S3B,C
EP_NEAR_CONTROL  <- 1e6                            # a reference clone with its own site this close is dropped
## apeglm prior scale, estimated once over every allele-specific pair of the testing family and used for every site.
## 04_site_models.R estimates it and stops if the estimate differs.
APEGLM_PRIOR_SCALE_LOG2 <- 0.685
EP_SITE_WORKERS  <- 4L                             # parallel workers; no fit draws a random number

PROTEIN_WINDOW <- 1500L                            # a clone takes the median sort-seq score within this of its site

FIG6_GENES_C <- c("M6pr", "Phc1", "Rimklb", "Mfap5", "Apobec1",
                  "Gdf3", "Dppa3", "Slc2a3", "Foxj2", "Necap1")
FIG6_GENES_D <- c("Apobec1", "Gdf3", "Dppa3", "Nanog", "Slc2a3", "Foxj2", "Necap1")

## Multiple testing: BH over the genes within PADJ_WINDOW of the enhancer ("local") or over every tested gene ("genome").
PADJ_FAMILY_FIG6 <- "local"
PADJ_FAMILY_EP   <- "local"
PADJ_WINDOW      <- 1e6
ALPHA            <- 0.05

## ---- contact (05_contact) ------------------------------------------------
## RCMC of Goel et al. 2023 (GSE207225), all-capture, mm39, ICE-balanced. A map that is not in DATA_DIR is skipped;
## DMSO and IAA then enter through VIEWER_TRACKS.
RCMC_COOLERS <- c(DMSO = "GSM6281851_RCMC_BR1_merged_allCap_DMSO_mm39.merged.50.mcool",
                  IAA  = "GSM6281852_RCMC_BR1_merged_allCap_IAA_mm39.merged.50.mcool",
                  WT   = "GSM6281849_RCMC_BR1_merged_allCap_WT_mm39.merged.50.mcool")
RCMC_BIN_BP      <- 500L
RCMC_WINDOW      <- c(122473000L, 122923500L)      # mm10, 901 bins
RCMC_VIEWPOINT   <- 122707250L
RCMC_VP_BINS     <- 3L
RCMC_SMOOTH_BINS <- 7L
RCMC_REF_BP      <- 2000L                          # contacts relative to the WT expected contact at this distance
RCMC_BIN_SHIFT   <- 23000L                         # mm39 -> mm10 bin shift as published (MM39_TO_MM10 is 41 bp more)
VIEWER_TRACKS    <- file.path("data", "rcmc_viewer_tracks.tsv")
CHIP_SMOOTH_BP   <- 500L

## Micro-C of GSE286495 (merged, mm39).
MICROC_MCOOL      <- "GSE286495_mESC_merged_15.6B_mm39.mcool"
MICROC_VIEWPOINTS <- file.path("data", "microc_viewpoints.csv")
MICROC_BIN_BP     <- 2000L
MICROC_RANGE_BP   <- 1e6
MICROC_EXPECTED_SPAN_BP <- c(`2000` = 2e6)         # expected contact: mean over a window this wide around the viewpoint
## The maps beside the pA-DamID tracks of Figure 7.
MICROC_REGIONS <- data.frame(name   = c("cl326", "cl117", "cl158", "cl210", "Nanog"),
                             chrom  = c("chr6", "chr6", "chr1", "chr4", "chr6"),
                             center = c(118319449L, 91418134L, 153563828L, 154628396L, 122704605L), stringsAsFactors = FALSE)
MICROC_REGION_HALF_BP <- 1250000L
MICROC_REGION_BAND_BP <- 600000L
MICROC_REGION_BIN_BP  <- c(2000L, 5000L)
## Figure 1A
FIG1_REGION      <- c(122150000L, 123050000L)
FIG1_MAP_BIN_BP  <- 1000L
FIG1_MAP_BAND_BP <- 450000L
FIG1_CHIP        <- c("H3K27ac", "H3K4me3", "H3K36me3")
FIG1_CHIP_BIN_BP <- 200L

## ---- pA-DamID (06_padamid) -----------------------------------------------
## Count tables <clone>_<mark>_rep<n>[_<allele>]-gatc.counts.txt.gz in DATA_DIR/PADAMID_COUNTS, unpacked from
## gatc_counts.tar (gzip-compressed: tar -xzf).
PADAMID_COUNTS     <- "gatc_counts"
PADAMID_FRAGMENTS  <- 6669468L
PADAMID_CLONES     <- c("cl110", "cl117", "cl158", "cl210", "cl326")
PADAMID_REPLICATES <- 1:2
PADAMID_DAM        <- "DAM"
PADAMID_MARK       <- "H3K27me3"
PADAMID_MARK_CLONES <- list(H3K27me3 = PADAMID_CLONES, H3K9me2 = c("cl110", "cl117", "cl158", "cl326"))
PADAMID_TOTALS_MARKS <- c("DAM", "H3K27me3", "H3K9me2", "H3K9me3")   # H3K14ac is left out everywhere
PADAMID_SITE_ALLELE <- c(cl326 = "129S1", cl117 = "129S1", cl158 = "CAS", cl210 = "CAS")
PADAMID_ALLELES     <- c("129S1", "CAS")
PADAMID_REGIONS     <- MICROC_REGIONS
PADAMID_REGION_HALF <- 1e6
PADAMID_SMOOTH   <- 75L                            # GATC fragments per window of the profile
PADAMID_PSEUDO   <- 30                             # pseudocount of the profile
PADAMID_PSEUDO_DOMAINOGRAM <- 10                   # pseudocount of the domainograms, as run
PADAMID_CAP      <- 100
PADAMID_WINDOW_BASE   <- 67L                       # windows: round(BASE * FACTOR^(0:27)), odd, first = PADAMID_SMOOTH
PADAMID_WINDOW_FACTOR <- 1.15
PADAMID_N_WINDOWS     <- 28L
PADAMID_TAIL          <- 0.05
PADAMID_LOESS_SPAN <- 0.5
PADAMID_LOESS_N    <- 50000L
SEED_PADAMID       <- 1818L
PADAMID_N_DRAWS    <- 8L                           # 03_sensitivity.R: seeds SEED_PADAMID + 1 .. 8
PADAMID_BIN_BP      <- 100000L
PADAMID_BIN_MIN_DAM <- 100L
PADAMID_BIN_PSEUDO  <- 1
