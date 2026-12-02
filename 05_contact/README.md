# 05_contact

Contact frequency at the Nanog locus from RCMC (Goel et al. 2023) and Micro-C (GSE286495), and the response of the sort-seq
integrations against it. Contact maps are read with `R/cooler.R`; the virtual 4C and the statistics are in `R/contact.R`.

| Script | What it does | Writes (`results/`) | Panels | Time |
|---|---|---|---|---|
| `01_virtual_4c.R` | virtual 4C of the Nanog viewpoint from each RCMC map present; differential 4C of RAD21-mAID with and without auxin | `rcmc_virtual4c.tsv`, `rcmc_differential_4c.tsv` | 4A | s |
| `02_response_vs_contact.R` | each integration of the -5SE and -45SE screens with its contact values; Spearman and partial correlations | `rcmc_integrations.tsv`, `rcmc_response_statistics.tsv`, `h3k27ac_track_100bp.tsv` | 4A-G, S2 | s |
| `03_microc_site_contacts.R` | Micro-C contacts (2 kb) of every re-integration site and TSS with the bins within 1 Mb | `microc_v4c.csv.gz` | S3C (through `04_rnaseq`) | ~3 min |
| `04_microc_regions.R` | the Micro-C maps beside the pA-DamID tracks | `microc_regions.json` | 7 | s |
| `05_figure1_maps.R` | the Micro-C map and ChIP-seq tracks of Figure 1A | `fig1_microc_band.tsv.gz`, `fig1_chip.tsv.gz` | 1A | ~1 min |

Run 02 after `02_sortseq`. Inputs: the `.mcool` files in `DATA_DIR` (`RCMC_COOLERS`, `MICROC_MCOOL`), the H3K27ac and Figure
1A ChIP bigWigs, the mm10-to-mm39 chain, `data/microc_viewpoints.csv` and `data/rcmc_viewer_tracks.tsv`.

## Notes

- **Virtual 4C.** Mean of the three viewpoint bins' balanced contacts with every 500-bp bin, a 7-bin rolling mean,
  expected contact per distance from the map's own diagonals, observed over expected. Differential 4C: the DMSO expected
  contact times the ratio of the DMSO and auxin O/E.
- **DMSO and auxin maps.** Figure 4 was drawn with the RCMC Virtual 4C Viewer v2 from GSM6281851 (DMSO) and GSM6281852
  (auxin). Its per-bin tracks are `data/rcmc_viewer_tracks.tsv`; `01_virtual_4c.R` uses the maps instead when they are in
  `DATA_DIR`. The recipe in `R/contact.R` reproduces the viewer on the parental map (GSM6281849).
- **mm39 to mm10.** The maps are mm39. Contact bins are placed on mm10 with a shift of 23,000 bp, as in the published
  figure (the chain gives 23,041; `rcmc_response_statistics.tsv` also holds the correlations with 23,041).
- **Contact probability** (4B-E) is contact divided by the WT expected contact at 2 kb from the viewpoint, capped at 1;
  4F-G use the O/E of the auxin map. 4E leaves out the integrations inside the Nanog gene.
- No p-values: neighbouring integrations share contact bins and are not independent.
