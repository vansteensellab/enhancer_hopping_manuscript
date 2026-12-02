## One model per re-integration site: what the genes around a site do when the -5SE lands there.
##
## Each site gets its own pair of fits. The allele-specific one is the Figure 6 model with the
## reference set adjusted per site, so that a Delta-5SE clone can be tested against the other
## Delta-5SE clones. The total-count one needs no allele assignment but dilutes a one-allele
## effect by the unaffected allele, so it is reported beside, not instead.
##
## Run from the repository root, after 05_contact/03_microc_site_contacts.R:  Rscript 04_rnaseq/04_site_models.R
## Writes results/rnaseq_sites.tsv (one row per site) and rnaseq_site_pairs.tsv (one row per site x gene within
## EP_EXPORT_WINDOW): Figures 6C-F and 7, Supplementary Figures S1 and S3, Table S2.

source("config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(parallel)
})

core <- readRDS(results_path("rnaseq_core.rds"))
list2env(core[c("samples", "clones", "ctrl_clones", "wt_clones", "ann", "ann_uniq", "tot", "tpm",
                "C129", "CCAST", "cn_shift", "cn_flag")], environment())

## ---- the sites -----------------------------------------------------------
sites <- clones[!is.na(integration_pos), .(clone, chr = integration_chr, pos = integration_pos,
                                           allele = integration_allele, group, control)]
sites[, kind := fifelse(group == "WT", "WT",
               fifelse(chr == "chr6" & pos > EP_LOCUS_RNG[1] & pos < EP_LOCUS_RNG[2],
                       "locus", "ectopic"))]

## The reference of a site is the Delta-5SE set without the clone itself, without a control whose
## own site is within EP_NEAR_CONTROL of this one (it would carry the same effect), and without a
## control with an allelic copy-number change of this chromosome.
ctrl_sites <- sites[control == TRUE]
cn_on <- function(ch) if (ch %in% colnames(cn_flag)) rownames(cn_flag)[cn_flag[, ch]] else character()
sites[, ref := lapply(seq_len(.N), function(i) {
  near <- ctrl_sites[chr == sites$chr[i] & abs(pos - sites$pos[i]) < EP_NEAR_CONTROL, clone]
  setdiff(ctrl_clones, c(clone[i], near, cn_on(chr[i])))
})]
sites[, n_ref := lengths(ref)]

## ---- allelic copy number of part of a chromosome --------------------------
## 02_copy_number.R corrects whole chromosomes. A gain of part of one escapes that median, so the
## shift is measured again from the genes EP_LOCAL_CN_GAP to EP_LOCAL_CN_FLANK away from the site,
## the chromosome-wide shift already corrected is subtracted, and what is left is divided out for
## the genes near the site.
g_chr <- ann_uniq[match(rownames(C129), gene), chr]
g_pos <- ann_uniq[match(rownames(C129), gene), tss]
lr <- log2((C129 + 0.5) / (CCAST + 0.5))
lr[(C129 + CCAST) < CN_MIN_READS] <- NA
sites[, local_shift := mapply(function(cl, ch, ps, rf) {
  if (!cl %in% colnames(lr)) return(NA_real_)
  g <- which(g_chr == ch & abs(g_pos - ps) > EP_LOCAL_CN_GAP & abs(g_pos - ps) < EP_LOCAL_CN_FLANK)
  if (length(g) < 20) return(NA_real_)     # too few genes for a median to mean anything
  ref_med <- median(apply(lr[g, intersect(rf, colnames(lr)), drop = FALSE], 2, median, na.rm = TRUE))
  ch_shift <- if (ch %in% colnames(cn_shift) && cl %in% rownames(cn_shift)) cn_shift[cl, ch] else 0
  median(lr[g, cl], na.rm = TRUE) - ref_med - ch_shift
}, clone, chr, pos, ref)]
sites[, local_flag := !is.na(local_shift) & abs(local_shift) > EP_LOCAL_CN_THRESHOLD]

## ---- one fit per site ----------------------------------------------------
tss_of <- ann[type != "reporter", .(gene_id, gene, chr, tss, strand, type, tx_start, tx_end)]
near_genes <- function(ch, ps, w) tss_of[chr == ch & abs(tss - ps) <= w]
gene_chr <- setNames(ann_uniq$chr, ann_uniq$gene)

## The allele-specific model of one site. Used twice: by fit_site, and again by shrink_site below,
## because the shrinkage needs one prior scale for all sites and the 39 fitted models are too large
## to keep in memory until then.
ase_model <- function(s) {
  test <- s$clone; rf <- s$ref[[1]]
  if (!test %in% colnames(C129)) return(NULL)
  win <- near_genes(s$chr, s$pos, EP_EXPORT_WINDOW)
  cls <- c(intersect(rf, colnames(C129)), test); n <- length(cls)
  cnt <- cbind(C129[, cls], CCAST[, cls])
  colnames(cnt) <- c(paste0(cls, "_129"), paste0(cls, "_CAST"))
  cd <- data.frame(clone = factor(rep(cls, 2), levels = cls),
                   allele = factor(rep(c("129", "CAST"), each = n), c("CAST", "129")))
  mm <- cbind(model.matrix(~ clone + allele, cd),
              test129 = as.numeric(cd$allele == "129" & cd$clone == test))
  tot_al <- C129[, cls] + CCAST[, cls]
  ## A gene near the site is kept on the weaker condition that the reference clones together
  ## have enough reads, so that a gene silent in the tested clone can still be tested.
  keep <- rowSums(tot_al >= MIN_ALLELE_READS) >= ceiling(n / 2) |
          (rownames(C129) %in% win$gene &
             rowSums(tot_al[, cls != test, drop = FALSE]) >= EP_MIN_REF_READS)
  dds <- DESeqDataSetFromMatrix(cnt[keep, ], cd, ~ 1)
  sf  <- estimateSizeFactorsForMatrix(tot_al[keep, ])
  gch <- gene_chr[rownames(dds)]
  sh  <- matrix(0, nrow(dds), n)
  hit <- gch %in% colnames(cn_shift)
  rows_cn <- intersect(cls, rownames(cn_shift))
  sh[hit, match(rows_cn, cls)] <- t(cn_shift[rows_cn, gch[hit], drop = FALSE])
  if (isTRUE(s$local_flag)) {
    lw <- rownames(dds) %in% near_genes(s$chr, s$pos, EP_LOCAL_CN_FLANK)$gene
    sh[lw, n] <- sh[lw, n] + s$local_shift
  }
  nf <- cbind(t(sf * t(2^(sh / 2))), t(sf * t(2^(-sh / 2))))
  normalizationFactors(dds) <- nf / exp(rowMeans(log(nf)))
  dds <- DESeq(dds, full = mm, betaPrior = FALSE, quiet = TRUE)
  list(dds = dds, cls = cls, tot_al = tot_al, wg = intersect(win$gene, rownames(dds)))
}

fit_site <- function(i) {
  s <- sites[i]; test <- s$clone; rf <- s$ref[[1]]
  win <- near_genes(s$chr, s$pos, EP_EXPORT_WINDOW)
  res <- list()
  ## ---- allele-specific
  am <- ase_model(s)
  if (!is.null(am)) {
    dds <- am$dds; cls <- am$cls; tot_al <- am$tot_al; wg <- am$wg
    r <- results(dds, name = "test129", independentFiltering = FALSE)
    qg <- setNames(p.adjust(r$pvalue, "BH"), rownames(r))
    res$ase <- data.table(
      clone = test, gene = wg, lfc = r[wg, "log2FoldChange"], se = r[wg, "lfcSE"],
      p = r[wg, "pvalue"], q_genome = unname(qg[wg]),
      reads_ref = rowSums(tot_al[wg, cls != test, drop = FALSE]),
      reads_test = tot_al[wg, test],
      frac129_ref = rowSums(C129[wg, setdiff(cls, test), drop = FALSE]) /
        pmax(1, rowSums(tot_al[wg, cls != test, drop = FALSE])))
  }
  ## ---- total counts
  libs <- samples[clone %in% c(rf, test)]
  cd <- as.data.frame(libs[, .(library, run = droplevels(run),
                               level = factor(ifelse(clone == test, "test", "ref"),
                                              c("ref", "test")))])
  both <- nlevels(cd$run) > 1 && all(table(cd$run[cd$level == "ref"]) > 0)
  m <- tot[, libs$library]
  win_ids <- c(win$gene_id, if (s$kind %in% c("WT", "locus")) "GFP")
  keep <- rowSums(m >= MIN_TOTAL_READS) >= MIN_TOTAL_LIBS | (rownames(m) %in% win_ids & rowSums(m) > 0)
  d5 <- DESeqDataSetFromMatrix(m[keep, ], cd, if (both) ~ run + level else ~ level)
  d5 <- DESeq(d5, quiet = TRUE)
  r5 <- results(d5, name = "level_test_vs_ref", independentFiltering = FALSE)
  qg5 <- setNames(p.adjust(r5$pvalue, "BH"), rownames(r5))
  wi <- intersect(win_ids, rownames(d5))
  res$tot <- data.table(clone = test, gene_id = wi, lfc = r5[wi, "log2FoldChange"],
                        se = r5[wi, "lfcSE"], p = r5[wi, "pvalue"], q_genome = unname(qg5[wi]),
                        tpm_ref = rowMeans(tpm[wi, libs[clone != test, library], drop = FALSE]),
                        tpm_test = rowMeans(tpm[wi, libs[clone == test, library], drop = FALSE]),
                        reads_test = rowSums(m[wi, libs$clone == test, drop = FALSE]))
  res
}

## Workers only divide the run time: no fit draws a random number.
if (EP_SITE_WORKERS > 1L) {
  cl <- makePSOCKcluster(EP_SITE_WORKERS)
  invisible(clusterEvalQ(cl, suppressPackageStartupMessages({ library(DESeq2); library(data.table) })))
  clusterExport(cl, c("sites", "C129", "CCAST", "tot", "tpm", "samples", "cn_shift", "gene_chr",
                      "tss_of", "near_genes", "MIN_ALLELE_READS", "MIN_TOTAL_READS",
                      "MIN_TOTAL_LIBS", "EP_MIN_REF_READS", "EP_EXPORT_WINDOW",
                      "EP_LOCAL_CN_FLANK", "ase_model"), envir = environment())
  fits <- parLapplyLB(cl, seq_len(nrow(sites)), fit_site)
  ## the cluster stays up for the shrinkage below and is released after it
} else {
  fits <- lapply(seq_len(nrow(sites)), fit_site)
}
names(fits) <- sites$clone
res_ase <- rbindlist(lapply(fits, `[[`, "ase"))
res_tot <- rbindlist(lapply(fits, `[[`, "tot"))

## ---- shrunken log2 fold-changes (apeglm) ------------------------------------
## apeglm shrinks each estimate towards 0 under a Cauchy prior whose scale it estimates, with its
## own estimator, from the estimates it is handed. The genes near one site (13-63 within 1 Mb) are
## too few for that: per site the scale ran from apeglm's lower bound, where every gene with a
## moderate effect is set to 0, to its upper bound. So the scale is estimated once, on every
## allele-specific pair of the testing family (all genes within EP_EXPORT_WINDOW of the paper's
## sites), and given to every site's model through apeglm's multiplier. No p-value depends on it.
prior_set <- res_ase[is.finite(lfc) & is.finite(se)]
prior_scale <- min(sqrt(apeglm:::priorVar(log(2) * cbind(prior_set$lfc, prior_set$se))), 1)  # natural log; apeglm caps it at 1
if (abs(prior_scale / log(2) - APEGLM_PRIOR_SCALE_LOG2) > 5e-4)
  stop("APEGLM_PRIOR_SCALE_LOG2 in config.R is ", APEGLM_PRIOR_SCALE_LOG2, " but the estimate is ",
       signif(prior_scale / log(2), 4), ": set it and run 03_allele_deseq2.R again")
shrink_site <- function(i, scale) {
  am <- ase_model(sites[i])
  if (is.null(am) || !length(am$wg)) return(NULL)
  d <- am$dds[am$wg, ]
  ape <- function(m) lfcShrink(d, coef = "test129", type = "apeglm", quiet = TRUE,
                               returnList = TRUE, multiplier = m)
  own <- ape(1)                    # apeglm's scale for these genes alone, replaced through the multiplier
  one <- ape(scale / sqrt(own$fit$prior.control$prior.var))
  stopifnot(abs(one$fit$prior.control$prior.scale - scale) < 1e-9)
  data.table(clone = sites$clone[i], gene = rownames(d),
             lfc_shr = one$res[, "log2FoldChange"], sd_shr = one$res[, "lfcSE"])
}
shr_tab <- rbindlist(if (EP_SITE_WORKERS > 1L) parLapplyLB(cl, seq_len(nrow(sites)), shrink_site, scale = prior_scale)
                     else lapply(seq_len(nrow(sites)), shrink_site, scale = prior_scale))
if (EP_SITE_WORKERS > 1L) stopCluster(cl)
res_ase[shr_tab, on = c("clone", "gene"), `:=`(lfc_shr = i.lfc_shr, sd_shr = i.sd_shr)]


## ---- site x gene pairs ---------------------------------------------------
## Contact is the virtual 4C of the deep genome-wide micro-C map, viewpoint at the site, at 2 kb (Supplementary
## Figure S3C). The map is mm39, so positions are lifted before the lookup.
mc <- fread(results_path(MICROC_V4C))      # written by 05_contact
chain39 <- rtracklayer::import.chain(data_path(CHAIN_MM10_MM39))
to39 <- function(ch, pos) {
  l <- rtracklayer::liftOver(GenomicRanges::GRanges(ch, IRanges::IRanges(pos, width = 1)), chain39)
  v <- rep(NA_real_, length(pos)); h <- lengths(l) == 1
  v[h] <- BiocGenerics::start(unlist(l[h]))
  v
}
contact_at <- function(vp_name, ch, pos, bin_res) {
  d <- mc[vp == vp_name & res == bin_res]
  if (!nrow(d)) return(list(bal = rep(NA_real_, length(pos)), exp = rep(NA_real_, length(pos)),
                            same = rep(NA, length(pos))))
  k <- match((to39(ch, pos) %/% bin_res) * bin_res, d$bin_start)
  list(bal = d$balanced[k], exp = d$expected[k], same = d$offset_bins[k] == 0)
}
add_contact <- function(w, s) {
  cc <- contact_at(s$clone, s$chr, w$tss, 2000)
  set(w, j = "c2k", value = cc$bal)
  set(w, j = "same2k", value = cc$same)            # site and TSS in the same bin
  w
}
pairs <- rbindlist(lapply(seq_len(nrow(sites)), function(i) {
  s <- sites[i]; w <- near_genes(s$chr, s$pos, EP_EXPORT_WINDOW)
  if (!nrow(w)) return(NULL)
  w[, `:=`(clone = s$clone, kind = s$kind, site_chr = s$chr, site = s$pos,
           allele_known = s$allele, local_shift = s$local_shift, local_flag = s$local_flag)]
  ## Positive distance means the site lies 5' of the TSS; negative means it is downstream, in or
  ## past the gene body.
  w[, dist := (tss - site) * fifelse(strand == "-", -1, 1)]
  w[, in_body := site >= pmin(tx_start, tx_end) & site <= pmax(tx_start, tx_end)]
  add_contact(w, s)
}), fill = TRUE)

## The reporter sits in the launch pad at the original -5SE position, so it is a gene of every
## site in the locus even though no annotation carries it.
gfp <- data.table(gene_id = "GFP", gene = "GFP", chr = "chr6", tss = GFP_REPORTER[["tss"]],
                  strand = "-", type = "reporter", tx_start = GFP_REPORTER[["start"]],
                  tx_end = GFP_REPORTER[["end"]])
gfp_rows <- which(sites$kind %in% c("WT", "locus") & sites$chr == "chr6" &
                    sites$clone %in% clones[has_gfp == TRUE, clone])
pairs <- rbind(pairs, rbindlist(lapply(gfp_rows, function(i) {
  s <- sites[i]; w <- copy(gfp)
  w[, `:=`(clone = s$clone, kind = s$kind, site_chr = s$chr, site = s$pos,
           allele_known = s$allele, local_shift = s$local_shift, local_flag = s$local_flag,
           dist = (tss - s$pos) * -1, in_body = FALSE)]
  add_contact(w, s)
})), fill = TRUE)

pairs[res_ase, on = c("clone", "gene"),
      `:=`(ase_lfc = i.lfc, ase_se = i.se, ase_p = i.p, ase_qg = i.q_genome, ase_shr = i.lfc_shr,
           ase_shr_sd = i.sd_shr, reads_ref = i.reads_ref, reads_test = i.reads_test, frac129_ref = i.frac129_ref)]
pairs[res_tot, on = c("clone", "gene_id"),
      `:=`(tot_lfc = i.lfc, tot_se = i.se, tot_p = i.p, tot_qg = i.q_genome, tpm_ref = i.tpm_ref,
           tpm_test = i.tpm_test, tot_reads_test = i.reads_test)]

## The family is every site x gene pair within PADJ_WINDOW, over all sites and gene types, one
## family per test type. The figures then work on the pairs within a smaller distance (FIG6F_WINDOW, EP_WINDOW),
## a subset chosen by distance alone and never by the p-values, and keep this family's padj.
pairs[, in_family := abs(tss - site) <= PADJ_WINDOW]
pairs[, in_window := abs(tss - site) <= EP_WINDOW]
pairs[in_family == TRUE, ase_q := p.adjust(ase_p, "BH")]
pairs[in_family == TRUE, tot_q := p.adjust(tot_p, "BH")]
## ase_qg and tot_qg are the other family: BH over every gene that site's own model tested.
## PADJ_FAMILY_EP picks which of the two the analyses use, and nothing else in the file changes.
pairs[, ase_q_fig := if (PADJ_FAMILY_EP == "genome") ase_qg else ase_q]
pairs[, tot_q_fig := if (PADJ_FAMILY_EP == "genome") tot_qg else tot_q]

## Which allele carries the enhancer: recorded where it is known, otherwise read off the direction
## of the strongest significant allele-specific response at that site, and left unknown if there
## is none, in which case the estimates keep their 129/Sv orientation.
inf <- pairs[in_window == TRUE & !is.na(ase_q_fig) & ase_q_fig < ALPHA & gene != "GFP"][
  order(ase_p)][, .SD[1], by = clone][
  , .(clone, inferred = fifelse(ase_lfc > 0, "129", "CAST"), by_gene = gene)]
sites[inf, on = "clone", `:=`(allele_inferred = i.inferred, allele_by = i.by_gene)]
sites[, allele_use := fcoalesce(allele, allele_inferred)]
sites[, allele_status := fifelse(!is.na(allele), "recorded",
                        fifelse(!is.na(allele_inferred), "inferred", "unknown"))]
pairs[sites, on = "clone", `:=`(allele_use = i.allele_use, allele_status = i.allele_status)]
pairs[, lfc_enh := fifelse(!is.na(allele_use) & allele_use == "CAST", -ase_lfc, ase_lfc)]
pairs[, shr_enh := fifelse(!is.na(allele_use) & allele_use == "CAST", -ase_shr, ase_shr)]
## The baseline a re-integrated enhancer acts on is the promoter without it, on the allele the
## fold-change is measured on: for Nanog that is ~45 TPM on 129/Sv, not the ~840 TPM of both
## alleles, most of which is the CAST allele driven by its own -5SE.
pairs[, frac_enh_ref := fifelse(!is.na(allele_use) & allele_use == "CAST", 1 - frac129_ref, frac129_ref)]
pairs[, tpm_enh_ref := tpm_ref * frac_enh_ref]
pairs[gene == "GFP", tpm_enh_ref := tpm_ref]       # the reporter exists on 129/Sv only

## ---- outputs -------------------------------------------------------------
fwrite(pairs[, !c("tx_start", "tx_end")], results_path("rnaseq_site_pairs.tsv"), sep = "\t")
fwrite(sites[, .(clone, kind, chr, pos, allele, allele_use, allele_status, allele_inferred,
                 allele_by, local_shift, local_flag, n_ref,
                 ref = sapply(ref, paste, collapse = "+"))],
       results_path("rnaseq_sites.tsv"), sep = "\t")
