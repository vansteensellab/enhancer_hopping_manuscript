# 04_rnaseq

Allele-specific RNA-seq of the clones (129/Sv x CAST/EiJ): what the -5SE does to the genes around it, at its native
position and at each re-integration site.

| Script | What it does | Writes (`results/`) | Panels |
|---|---|---|---|
| `01_counts_to_core.R` | total and allele-assigned (WASP) counts, gene annotation, GFP counts, per clone | `rnaseq_core.rds`, `rnaseq_library_depth.tsv` | all; Table S2 |
| `02_copy_number.R` | allelic copy number per clone and chromosome; shifts are divided out of every allele-specific model | adds to `rnaseq_core.rds`; `rnaseq_copy_number.tsv` | Table S2 |
| `03_allele_deseq2.R` | near-WT clones against the Delta-5SE reference (allele-specific and total counts); the annotation of 6C; library size factors | `rnaseq_allele_WT_vs_del.tsv`, `rnaseq_total_WT_vs_del.tsv`, `rnaseq_fig6_plotdata.rds`, `rnaseq_fig6_values.tsv` | 6A, 6B, 6C |
| `04_site_models.R` | one allele-specific and one total-count model per re-integration site; contact between site and TSS | `rnaseq_sites.tsv`, `rnaseq_site_pairs.tsv` | 6C-F, 7, S1, S3; Table S2 |
| `05_figure6_clones.R` | the per-clone panels: locus genes, Nanog protein (sort-seq) and GFP mRNA against Nanog mRNA, effect against baseline | `rnaseq_fig6C.tsv`, `rnaseq_fig6DE_points.tsv`, `rnaseq_fig6F_pairs.tsv`, `rnaseq_fig6_clone_values.tsv` | 6C-F |
| `06_gfp_floor.R` | the fluorescence floor of the minCMV-GFP screen, calibrated on the RNA-seq clones | `sortseq_gfp_floor*.tsv` | S1; the GFP floor of `02_sortseq` |

Run after `02_sortseq` (05 and 06 read the sort-seq scores) and `05_contact/03_microc_site_contacts.R` (04 reads the
contacts). Each script takes seconds to a few minutes; 04 runs the site models on `EP_SITE_WORKERS` cores.

**Inputs** (in `DATA_DIR`): the count tables of the two sequencing runs (`RNASEQ_RUN_DIR`, `RNASEQ_COUNTS`, `RNASEQ_WASP`),
the GFP/Sox2 counts, GENCODE vM25, the ChIP-seq bigWigs of `CHIP_TRACKS`, the mm10-to-mm39 chain; `data/sample_sheet.csv`,
`data/CTCF_mm10_motifs.bed`.

## Models

Every test is a DESeq2 Wald test. The allele-specific model compares the 129/CAST ratio of a clone with that ratio in the
Delta-5SE reference clones, with a clone term, so library size and anything acting on both alleles cancel. Total-count
models include the sequencing run. Per site, the clone itself and any reference clone with a site within 1 Mb are left
out of the reference. Effects are shrunk with apeglm under one prior scale (0.685 log2), estimated once over all
allele-specific pairs of the testing family; `04_site_models.R` stops if its estimate differs. Multiple testing:
Benjamini-Hochberg over the genes within 1 Mb of the enhancer.

The GFP reporter has no CAST copy and is tested on total counts.
