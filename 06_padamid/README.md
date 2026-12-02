# 06_padamid

pA-DamID of H3K27me3 (Figure 7) and H3K9me2 (Supplementary Figure S5) in five clones, per allele: each clone with a
re-integrated -5SE against the other clones, on the allele that carries the -5SE.

| Script | What it does | Writes (`results/`) | Used for | Time |
|---|---|---|---|---|
| `functions.R` | reading the count tables, the profiles, LOESS correction and domainograms (sourced by 01-03) | | | |
| `01_gatc_counts_qc.R` | reads per library; replicate and clone correlations in 100-kb bins (quoted in the Methods) | `padamid_totals.tsv`, `padamid_bins_100kb.tsv.gz`, `padamid_qc_replicates.tsv`, `padamid_qc_clones.tsv` | Table S2, Methods | ~8 min |
| `02_domainograms.R` | corrected profiles and 28-window domainograms of each comparison | `padamid_runs.tsv`, `padamid_windows.tsv`, `padamid_domainograms.tsv.gz` | 7A-D, S5A-C | ~10 min |
| `03_sensitivity.R` | how far other LOESS seeds and a pseudocount of 30 move the colored domainogram cells | `padamid_sensitivity.tsv` | (no panel) | ~25 min |

Input: the count tables `<clone>_<mark>_rep<n>[_<allele>]-gatc.counts.txt.gz` in `DATA_DIR/gatc_counts` (unpack
`gatc_counts.tar` with `tar -xzf`; it is gzip-compressed). H3K14ac libraries are not used.

## The calculation

That of `plot_domainograms_martijn2.R` (V. Franceschini-Santos), without its plotting: a fragment with more than 100x the library
mean is set to the mean, log2 ratio of antibody to Dam over 75-fragment windows (pseudocount 30), a LOESS correction of the
experimental against the control profile fitted on 50,000 random fragments (seed 1818), and domainograms over 28 window
sizes (75 to 2,917 fragments) that rank the difference genome-wide; the top and bottom 5% are colored. The domainograms use
a pseudocount of 10, the default of the original function. The order of operations is kept, so the results match the
published runs to the last bit.
