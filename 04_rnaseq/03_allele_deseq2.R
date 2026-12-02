## The models of Figure 6A,B: the near-WT clones against the Delta-5SE reference, and the annotation
## of the locus panel of Figure 6C. The per-clone panels (Figure 6C-E) come from each clone's own
## site model (04_site_models.R, 05_figure6_clones.R).
##
## Every test is a DESeq2 Wald test. The allele-specific model puts the two alleles of a clone side
## by side with a clone term, so library size, sequencing batch and anything acting on both alleles
## cancel, and only the 129/CAST ratio is compared with that ratio in the Delta-5SE clones. On total
## counts the sequencing run has to be a covariate, because the two runs differ more than two WT
## lines within a run do.
##
## Writes results/rnaseq_allele_WT_vs_del.tsv, rnaseq_total_WT_vs_del.tsv, rnaseq_fig6_plotdata.rds and
## rnaseq_fig6_values.tsv, and the size factors of the libraries (Table S2) into the core object.
##
## Run from the repository root:  Rscript 04_rnaseq/03_allele_deseq2.R

source("config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(rtracklayer)
  library(GenomicRanges)
})

core <- readRDS(results_path("rnaseq_core.rds"))
list2env(core[c("samples", "clones", "ctrl_clones", "wt_clones", "ann", "ann_uniq", "tot", "tpm",
                "A129", "ACAST", "C129", "CCAST", "cn_shift", "cn_flag", "locus_ann")], environment())
stopifnot(!is.null(core$cn_shift))      # 02_copy_number.R has to have run
ase_libs   <- colnames(A129)
ase_clones <- colnames(C129)

## ---- multiple-testing families -------------------------------------------
## Two families are reported for every per-gene test:
##   padj        every gene the model tested, BH, with DESeq2's independent filtering;
##   padj_local  the genes within PADJ_WINDOW of the native -5SE, the family Figure 6A,B uses.
## padj_fig is a copy of whichever PADJ_FAMILY_FIG6 names.
native_5se <- clones[clone == "WT", integration_pos][1]
chr_by_sym <- setNames(ann_uniq$chr, ann_uniq$gene)
tss_by_sym <- setNames(ann_uniq$tss, ann_uniq$gene)
chr_by_id  <- setNames(ann$chr, ann$gene_id)
tss_by_id  <- setNames(ann$tss, ann$gene_id)
## The reporter's annotation row carries no position, because it is not in the genome assembly.
## It does sit in the launch pad at the original -5SE site, and a window-based family has to place
## it there: left unplaced it would fall out of every window.
chr_by_sym["GFP"] <- chr_by_id["GFP"] <- "chr6"
tss_by_sym["GFP"] <- tss_by_id["GFP"] <- GFP_REPORTER[["tss"]]
bh_local <- function(pvalue, chr, tss, site) {
  q <- rep(NA_real_, length(pvalue))
  k <- !is.na(pvalue) & !is.na(tss) & chr == site$chr & abs(tss - site$pos) <= PADJ_WINDOW
  q[k] <- p.adjust(pvalue[k], "BH")
  q
}
pick_family <- function(d) if (PADJ_FAMILY_FIG6 == "genome") d$padj else d$padj_local

## ---- the allele-specific model --------------------------------------------
## Columns are clone x allele. `extra` names the coefficients to add: one per set of clones whose
## 129 allele carries it. A coefficient is therefore that set's 129/CAST ratio relative to the
## reference clones, with the dispersion estimated from the variation between them.
fit_ase <- function(cls, extra) {
  n   <- length(cls)
  cnt <- cbind(C129[, cls], CCAST[, cls])
  colnames(cnt) <- c(paste0(cls, "_129"), paste0(cls, "_CAST"))
  cd  <- data.frame(clone  = factor(rep(cls, 2), levels = cls),
                    allele = factor(rep(c("129", "CAST"), each = n), levels = c("CAST", "129")))
  mm  <- model.matrix(~ clone + allele, cd)
  for (nm in names(extra))
    mm <- cbind(mm, matrix(as.numeric(cd$allele == "129" & cd$clone %in% extra[[nm]]),
                           dimnames = list(NULL, nm)))
  dds <- DESeqDataSetFromMatrix(cnt, cd, ~ 1)
  dds <- dds[rowSums(counts(dds[, 1:n]) + counts(dds[, n + 1:n]) >= MIN_ALLELE_READS) >= ceiling(n / 2), ]
  ## One size factor per clone, from the summed counts of both its alleles, so that the 129 and
  ## CAST columns of a clone stay on one scale and the allele term is a ratio and not a depth.
  sf  <- estimateSizeFactorsForMatrix(C129[rownames(dds), cls] + CCAST[rownames(dds), cls])
  gch <- ann_uniq[match(rownames(dds), gene), chr]
  sh  <- matrix(0, nrow(dds), n)
  hit <- gch %in% colnames(cn_shift)
  sh[hit, ] <- t(cn_shift[cls, gch[hit], drop = FALSE])
  nf  <- cbind(t(sf * t(2^( sh / 2))), t(sf * t(2^(-sh / 2))))
  normalizationFactors(dds) <- nf / exp(rowMeans(log(nf)))
  DESeq(dds, full = mm, betaPrior = FALSE, quiet = TRUE)
}
res_tab <- function(dds, name) {
  r <- results(dds, name = name, alpha = ALPHA)
  data.table(gene = rownames(r), baseMean = r$baseMean, lfc = r$log2FoldChange,
             lfcSE = r$lfcSE, pvalue = r$pvalue, padj = r$padj)
}

## ---- M1, M2: Nanog per count type, WT against Delta-5SE (panel A) ---------
grp_libs <- samples[clone %in% c(wt_clones, ctrl_clones)]
fit_group <- function(m, libs, sf = NULL) {
  cd <- grp_libs[match(libs, library)][, group := factor(ifelse(group == "WT", "WT", "del"),
                                                         c("del", "WT"))]
  cd[, run := droplevels(run)]
  des <- if (nlevels(cd$run) > 1) ~ run + group else ~ group
  dds <- DESeqDataSetFromMatrix(m[, libs], as.data.frame(cd), des)
  if (!is.null(sf)) sizeFactors(dds) <- sf[libs]
  DESeq(dds, quiet = TRUE)
}
m1 <- fit_group(tot[rowSums(tot[, grp_libs$library] >= MIN_TOTAL_READS) >= MIN_TOTAL_LIBS, ],
                grp_libs$library)
libs_ase <- intersect(grp_libs$library, ase_libs)
sf_ase   <- estimateSizeFactorsForMatrix(A129[, libs_ase] + ACAST[, libs_ase])
m2_129   <- fit_group(A129,  libs_ase, sf_ase)
m2_cast  <- fit_group(ACAST, libs_ase, sf_ase)

nanog_id <- ann_uniq[gene == "Nanog", gene_id]
nanog_B <- function(dds, id, by_symbol) {
  r  <- results(dds, name = "group_WT_vs_del")
  ch <- if (by_symbol) chr_by_sym[rownames(r)] else chr_by_id[rownames(r)]
  ts <- if (by_symbol) tss_by_sym[rownames(r)] else tss_by_id[rownames(r)]
  d  <- as.data.frame(r[id, ])
  d$padj_local <- bh_local(r$pvalue, ch, ts,
                           list(chr = "chr6", pos = native_5se))[match(id, rownames(r))]
  d
}
stats_B <- rbind(data.table(type = "Total",    nanog_B(m1,      nanog_id, FALSE)),
                 data.table(type = "129/Sv",   nanog_B(m2_129,  "Nanog",  TRUE)),
                 data.table(type = "CAST/EiJ", nanog_B(m2_cast, "Nanog",  TRUE)))
stats_B[, padj_fig := if (PADJ_FAMILY_FIG6 == "genome") padj else padj_local]

## ---- M3: allele-specific, WT against Delta-5SE (panels A right, B) --------
m3 <- fit_ase(intersect(c(ctrl_clones, wt_clones), ase_clones), list(a129_WT = wt_clones))
res_m3 <- res_tab(m3, "a129_WT")[, lfc_del_vs_WT := -lfc]
res_m3[, padj_local := bh_local(pvalue, chr_by_sym[gene], tss_by_sym[gene],
                                list(chr = "chr6", pos = native_5se))]
res_m3[, padj_fig := pick_family(res_m3)]
## Shrunken estimates are for display only; the p-values above come from the unshrunken fit. The
## apeglm prior scale is the one of every allele-specific shrunken estimate (config.R,
## APEGLM_PRIOR_SCALE_LOG2, estimated in 04_site_models.R). Estimated on this model alone it sits at
## apeglm's lower bound, where every gene except Nanog is set to 0.
m3_own <- lfcShrink(m3, coef = "a129_WT", type = "apeglm", quiet = TRUE, returnList = TRUE)
m3_shrunk <- lfcShrink(m3, coef = "a129_WT", type = "apeglm", quiet = TRUE, returnList = TRUE,
                       multiplier = APEGLM_PRIOR_SCALE_LOG2 * log(2) / sqrt(m3_own$fit$prior.control$prior.var))
stopifnot(abs(m3_shrunk$fit$prior.control$prior.scale - APEGLM_PRIOR_SCALE_LOG2 * log(2)) < 1e-9)
res_m3[, lfc_shrunk := m3_shrunk$res[gene, "log2FoldChange"]]

## ---- C3ar1: switched on in a single clone ---------------------------------
## With no reads in any reference clone it has no fold-change, so panel C shows it in TPM.
c3_id <- ann_uniq[gene == "C3ar1", gene_id]
c3_clone <- samples[, .(reads = sum(tot[c3_id, library]), tpm = mean(tpm[c3_id, library])),
                    by = clone][clones, on = "clone",
                                `:=`(x = i.integration_pos, group = i.group, control = i.control)]
c3_ase <- data.table(clone = ase_clones, reads_129 = C129["C3ar1", ase_clones],
                     reads_CAST = CCAST["C3ar1", ase_clones])[reads_129 + reads_CAST > 0]
c3_note <- sprintf("Δ-5SE controls: %d of %d with reads",
                   c3_clone[control == TRUE & reads > 0, .N], length(ctrl_clones))

## ---- the tables the panels are drawn from --------------------------------
## A left: Nanog TPM per clone, allele-resolved by the fraction of SNP-informative reads.
frac  <- A129["Nanog", ] / (A129["Nanog", ] + ACAST["Nanog", ])
tpm_B <- samples[clone %in% c(wt_clones, ctrl_clones), .(library, clone, group)][
  , `:=`(Total = tpm[nanog_id, library], frac = frac[library])][
  , `:=`(`129/Sv` = Total * frac, `CAST/EiJ` = Total * (1 - frac))][
  , lapply(.SD, mean, na.rm = TRUE), by = .(clone, group),
    .SDcols = c("Total", "129/Sv", "CAST/EiJ")] |>
  melt(id.vars = c("clone", "group"), variable.name = "type", value.name = "TPM")
tpm_B[, grp := factor(ifelse(group == "WT", "WT", "Δ-5SE"), c("WT", "Δ-5SE"))]
lab_B <- tpm_B[!is.na(TPM), .(y = max(TPM) * 1.08), by = type][
  stats_B[, .(type, padj = padj_fig)], on = "type"][, type := factor(type, levels(tpm_B$type))]

## A right, B: the displayed allelic ratio per clone, copy-number corrected and centered on the
## WT clones. The pseudocount keeps a clone with zero reads on one allele on the plot and is used
## nowhere in a test.
box_genes <- c("Nanog", FIG6_GENES_C)
x <- log2((C129[box_genes, ] + 0.5) / (CCAST[box_genes, ] + 0.5))
x <- x - t(cn_shift[colnames(x), ann_uniq[match(box_genes, gene), chr], drop = FALSE])
ase_pts <- melt(data.table(gene = box_genes, x), id.vars = "gene", variable.name = "clone",
                value.name = "lr")[clone %in% c(wt_clones, ctrl_clones)][
  , grp := factor(ifelse(clone %in% wt_clones, "WT", "Δ-5SE"), c("WT", "Δ-5SE"))][
  , y := lr - mean(lr[grp == "WT"]), by = gene][]
ase_lab <- res_m3[gene %in% box_genes, .(gene, lfc = lfc_del_vs_WT, padj, padj_local, padj_fig)]

## C: the gene boxes, and C3ar1 in TPM in the clones with a site in the window.
gene_box <- rbind(locus_ann[gene %in% FIG6_GENES_D, .(gene, start = tx_start, end = tx_end, tss, strand)],
                  data.table(gene = "GFP", start = GFP_REPORTER[["start"]], end = GFP_REPORTER[["end"]],
                             tss = GFP_REPORTER[["tss"]], strand = "-"))
d_clones <- clones[group %in% c("WT", "locus") & integration_chr == "chr6" &
                     integration_pos >= FIG6_WINDOW[1] & integration_pos <= FIG6_WINDOW[2], clone]
c3     <- c3_clone[clone %in% d_clones, .(clone, x, reads, tpm)]
c3_box <- locus_ann[gene == "C3ar1", .(gene, start = tx_start, end = tx_end, tss, strand)]

## C annotation: the principal transcripts, the CTCF motifs and the ChIP tracks of the window.
margin <- FIG6_WINDOW + c(-1e5, 1e5)
ex <- import(data_path(GENCODE_GTF), feature.type = "exon")
gm <- as.data.table(ex[ex$transcript_id %in% locus_ann$tx_id])[, .(gene = gene_name, start, end)]
gl <- locus_ann[order(tx_start), .(gene, start = tx_start, end = tx_end, strand)][
  , row := rep_len(c(1, 0.45), .N)]
gm[gl, row := i.row, on = "gene"]
motifs <- fread(CTCF_MOTIF_BED, header = FALSE)[V1 == "chr6" & V3 > margin[1] & V2 < margin[2],
                                                .(x = (V2 + V3) / 2, dir = ifelse(V6 == "+", 1, -1))]
read_bw <- function(f) {                 # rtracklayer on Windows needs a path without a drive letter
  old <- setwd(dirname(f)); on.exit(setwd(old))
  as.data.table(import(BigWigFile(basename(f)),
                       which = GRanges("chr6", IRanges(margin[1], margin[2]))))[, .(start, end, score)]
}
chip <- lapply(Filter(file.exists, setNames(data_path(CHIP_TRACKS), names(CHIP_TRACKS))), read_bw)
for (nm in setdiff(names(CHIP_TRACKS), names(chip))) message("track not found, skipped: ", nm)

## ---- outputs -------------------------------------------------------------
sym <- setNames(ann$gene, ann$gene_id)
fwrite(res_m3[order(padj)], results_path("rnaseq_allele_WT_vs_del.tsv"), sep = "\t")
res_m1 <- as.data.table(as.data.frame(results(m1, name = "group_WT_vs_del")),
                        keep.rownames = "gene_id")[, gene := sym[gene_id]]
fwrite(res_m1[order(padj)], results_path("rnaseq_total_WT_vs_del.tsv"), sep = "\t")

saveRDS(list(window = FIG6_WINDOW, genes_C = FIG6_GENES_C, genes_D = FIG6_GENES_D,
             tpm_B = tpm_B, lab_B = lab_B, stats_B = stats_B,
             ase_pts = ase_pts[, .(gene, clone, grp, y)], ase_lab = ase_lab,
             gene_box = gene_box, c3 = c3, c3_box = c3_box, c3_note = c3_note, c3_ase = c3_ase,
             gm = gm, gl = gl, motifs = motifs, chip = chip),
        results_path("rnaseq_fig6_plotdata.rds"))

## The numbers Figure 6A prints.
bars <- tpm_B[!is.na(TPM), .(n_clones = .N, mean = mean(TPM), sd = sd(TPM)), by = .(type, grp)]
fig_values <- rbind(
  bars[, .(panel = "A", quantity = paste0("TPM ", type, ", ", grp), n = n_clones, value = mean, spread = sd)],
  stats_B[, .(panel = "A", quantity = paste0("log2FC ", type, ", WT vs del"), n = NA_integer_,
              value = log2FoldChange, spread = lfcSE)])
fwrite(fig_values, results_path("rnaseq_fig6_values.tsv"), sep = "\t")

## The size factors of the libraries, as Table S2 reports them: DESeq2's median-of-ratios factors over the genes
## with reads in any library.
core$size_factors <- estimateSizeFactorsForMatrix(tot[rowSums(tot >= MIN_TOTAL_READS) >= 1, ])
saveRDS(core, results_path("rnaseq_core.rds"))
