## The per-clone panels of Figure 6, all drawn from each clone's own site model (04_site_models.R): allele-specific
## counts, and total counts for the GFP reporter, which has no CAST/EiJ copy.
##  C  the genes of the locus in the clones with a site in it: the apeglm-shrunken log2 fold-change, with the padj
##     of the pooled family of the site models (the same family as Figure 7 and Supplementary Figure S3)
##  D  Nanog-mTurquoise2 protein against Nanog mRNA: the median sort-seq score of the -5SE screen (pools 1-3,
##     02_sortseq) over the integrations within PROTEIN_WINDOW of a clone's site, against the clone's unshrunken
##     allele-specific log2 fold-change; a clone without such an integration has no protein value
##  E  GFP mRNA against Nanog mRNA in the clones that carry the reporter
##  F  the genes near every site in and outside the TAD: shrunken log2 fold-change against baseline expression
##
## Run from the repository root, after 02_sortseq and 04_site_models.R:  Rscript 04_rnaseq/05_figure6_clones.R
## Writes results/rnaseq_fig6C.tsv, rnaseq_fig6DE_points.tsv, rnaseq_fig6F_pairs.tsv, rnaseq_fig6_clone_values.tsv
## (the statistics the panels print, and the ones quoted in the text)

source("config.R")
suppressPackageStartupMessages(library(data.table))

core   <- readRDS(results_path("rnaseq_core.rds"))
clones <- core$clones; cn_flag <- core$cn_flag
pairs  <- fread(results_path("rnaseq_site_pairs.tsv"))

## ---- C ---------------------------------------------------------------------------------------------
## Every site in the panel's window, and every gene of the window that its model tested. The figure shows a
## chosen subset of these rows.
in_fig6 <- function(pos) pos >= FIG6_WINDOW[1] & pos <= FIG6_WINDOW[2]
fig6c <- pairs[site_chr == "chr6" & in_fig6(site) & in_fig6(tss) & (!is.na(ase_p) | gene == "GFP" & !is.na(tot_p)),
               .(clone, site, gene, tss, test = fifelse(gene == "GFP", "total counts", "allele-specific"),
                 lfc = fifelse(gene == "GFP", tot_lfc, ase_shr), lfc_mle = fifelse(gene == "GFP", tot_lfc, ase_lfc),
                 se_mle = fifelse(gene == "GFP", tot_se, ase_se), padj = fifelse(gene == "GFP", tot_q, ase_q))][order(site, tss)]

## ---- D and E ---------------------------------------------------------------------------------------
own <- function(g) {
  d <- pairs[gene == g, .(clone, lfc = if (g == "GFP") tot_lfc else ase_lfc, se = if (g == "GFP") tot_se else ase_se)]
  d[is.finite(lfc)]
}
nanog <- own("Nanog"); gfp <- own("GFP")
chr6_clones <- clones[group %in% c("WT", "locus") & integration_chr == "chr6", .(clone, group, pos = integration_pos, has_gfp)]

## The scores of the -5SE screen as the figures draw them: the rows that are not set aside, on chr6.
ss <- fread(results_path("sortseq_locus_HP2396_pools1-3.tsv"))[chr == "chr6" & set_aside == "" & is.finite(log2_MFI)]
protein <- chr6_clones[, {
  v <- ss[abs(start - pos) <= PROTEIN_WINDOW, log2_MFI]
  if (length(v)) list(n_int = length(v), protein = median(v), protein_q25 = unname(quantile(v, 0.25)),
                      protein_q75 = unname(quantile(v, 0.75))) else NULL
}, by = .(clone, group, pos)]
pts_d <- merge(protein, nanog, by = "clone")[, .(panel = "D", clone, group, pos, x = lfc, x_se = se, y = protein,
                                                 y_q25 = protein_q25, y_q75 = protein_q75, n_int)]

## E: the near-WT and Nanog-TAD clones that carry the reporter, without two of them:
## the one with an allelic copy-number change of chromosome 6 (cn_flag) and the one whose site lies outside the TAD.
e_clones <- chr6_clones[has_gfp == TRUE & pos > EP_LOCUS_RNG[1] & pos < EP_LOCUS_RNG[2] &
                          !clone %in% rownames(cn_flag)[cn_flag[, "chr6"]]]
pts_e <- merge(merge(e_clones[, .(clone, group, pos)], nanog, by = "clone"), gfp, by = "clone", suffixes = c("", "_gfp"))[
  , .(panel = "E", clone, group, pos, x = lfc, x_se = se, y = lfc_gfp, y_se = se_gfp)]

stats_of <- function(d, panel) {
  pr <- cor.test(d$x, d$y); fit <- lm(y ~ x, d); ci <- confint(fit)
  data.table(panel = panel, quantity = c("n clones", "Pearson r", "Pearson r, 95% CI lower", "Pearson r, 95% CI upper",
                                         "Spearman rho", "LS slope", "LS slope, 95% CI lower", "LS slope, 95% CI upper",
                                         "LS intercept"),
             value = c(nrow(d), unname(pr$estimate), pr$conf.int, cor(d$x, d$y, method = "spearman"),
                       coef(fit)[[2]], ci[2, ], coef(fit)[[1]]))
}
values <- rbind(stats_of(pts_d, "D"), stats_of(pts_e, "E"))

## ---- F ---------------------------------------------------------------------------------------------
## The sites in and outside the TAD (the near-WT lines are not part of it), every gene with a TSS within FIG6F_WINDOW that
## has an allele-specific test: the shrunken log2 fold-change of the enhancer allele against the baseline expression of
## that allele in the reference clones. The line goes through the significant pairs only.
pts_f <- pairs[kind %in% c("locus", "ectopic") & abs(tss - site) <= FIG6F_WINDOW & !is.na(ase_q),
               .(clone, kind, gene, dist, baseline_tpm = tpm_enh_ref, shr_enh, padj = ase_q, significant = ase_q < ALPHA)]
sig <- pts_f[significant == TRUE]
ct  <- cor.test(log10(sig$baseline_tpm), sig$shr_enh); fit_f <- lm(shr_enh ~ log10(baseline_tpm), sig)
values <- rbind(values, data.table(panel = "F",
  quantity = c("sites", "sites in the TAD", "testable pairs", "significant pairs", "significant pairs at TAD sites",
               "Pearson r, significant pairs", "Pearson r, p-value", "LS slope per log10 TPM", "LS intercept"),
  value = c(uniqueN(pts_f$clone), uniqueN(pts_f[kind == "locus", clone]), nrow(pts_f), nrow(sig), sig[kind == "locus", .N],
            unname(ct$estimate), ct$p.value, coef(fit_f)[[2]], coef(fit_f)[[1]])))

fwrite(fig6c, results_path("rnaseq_fig6C.tsv"), sep = "\t")
fwrite(rbind(pts_d, pts_e, fill = TRUE), results_path("rnaseq_fig6DE_points.tsv"), sep = "\t")
fwrite(pts_f, results_path("rnaseq_fig6F_pairs.tsv"), sep = "\t")
fwrite(values, results_path("rnaseq_fig6_clone_values.tsv"), sep = "\t")
print(values[, .(panel, quantity, value = signif(value, 4))])
