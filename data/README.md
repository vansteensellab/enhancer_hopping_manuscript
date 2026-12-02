# data

Small inputs. Everything large is read from `DATA_DIR` (see the top-level README).

| File | What it is | Used by |
|---|---|---|
| `hopping_pool_fluorescence.csv` | MFI and share of the sorted cells per bin of each sorted sample | `02_sortseq` |
| `sort_gating/` | the sort gates digitized from the sorter's printouts: samples, plots, axes, gate outlines, the sorter's counts | `02_sortseq/07_sort_gating.R` |
| `facs_measurement_overview.xlsx` | every analytical FACS reading, with its day | `03_facs` |
| `sample_sheet.csv` | the RNA-seq libraries: clone, allele, sequencing run | `04_rnaseq` |
| `CTCF_mm10_motifs.bed` | CTCF motif positions, mm10 | `04_rnaseq` (Figure 6C) |
| `microc_viewpoints.csv` | the mm10 positions the Micro-C contacts are read from (re-integration sites, Nanog and reporter TSSs) | `05_contact/03_microc_site_contacts.R` |
| `rcmc_viewer_tracks.tsv` | the per-bin tracks of the DMSO and auxin RCMC maps as the RCMC Virtual 4C Viewer v2 computed them for Figure 4 | `05_contact` |
