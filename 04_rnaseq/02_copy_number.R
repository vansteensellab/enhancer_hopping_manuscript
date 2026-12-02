## Allelic copy number per clone and chromosome, from the allele-assigned counts themselves.
## Adds cn_raw, cn_flag and cn_shift to results/rnaseq_core.rds and writes the table of
## results/rnaseq_copy_number.tsv.
##
## This runs before the models, not after them, because every allele-specific model divides these
## shifts out through its normalization factors: a clone that carries two CAST copies of a
## chromosome has a 129/CAST ratio of -1 on it, which would otherwise read as an enhancer effect.
##
## Run from the repository root:  Rscript 04_rnaseq/02_copy_number.R

source("config.R")
suppressPackageStartupMessages(library(data.table))

core <- readRDS(results_path("rnaseq_core.rds"))
C129 <- core$C129; CCAST <- core$CCAST; ann_uniq <- core$ann_uniq

## The gene's span start, not its TSS, is what the exclusion window below was judged on.
g_chr <- ann_uniq[match(rownames(C129), gene), chr]
g_pos <- ann_uniq[match(rownames(C129), gene), start]

## Nanog and its neighborhood are left out so that the effect being measured cannot be read as
## copy number. A gene enters the median only with enough allelic reads for its ratio to mean
## anything; the pseudocount keeps a gene with zero reads on one allele from giving an infinite
## ratio, and is used here, for a median, and in no test.
in_locus <- g_chr == "chr6" & abs(g_pos - CN_LOCUS_CENTER) < CN_EXCLUDE_WIN
lr <- log2((C129 + 0.5) / (CCAST + 0.5))
lr[(C129 + CCAST) < CN_MIN_READS] <- NA

chr_med <- sapply(AUTOSOMES, function(ch)
  apply(lr[g_chr == ch & !in_locus, , drop = FALSE], 2, median, na.rm = TRUE))

## The reference is the Delta-5SE clones of the same chromosome, so a ratio that is off in every
## line (mapping bias, an unbalanced region shared by all of them) does not count as a change.
cn_raw   <- sweep(chr_med, 2, apply(chr_med[intersect(core$ctrl_clones, rownames(chr_med)), , drop = FALSE],
                                    2, median))
cn_flag  <- abs(cn_raw) > CN_THRESHOLD
cn_shift <- cn_raw * cn_flag          # only a flagged chromosome is corrected; the rest keep their measured ratio

core$cn_raw <- cn_raw; core$cn_flag <- cn_flag; core$cn_shift <- cn_shift
saveRDS(core, results_path("rnaseq_core.rds"))

cn_long <- as.data.table(as.data.frame.table(cn_raw, responseName = "shift"))
setnames(cn_long, c("Var1", "Var2"), c("clone", "chromosome"))
cn_long[, `:=`(flagged = as.vector(cn_flag), corrected = as.vector(cn_shift))]
fwrite(cn_long, results_path("rnaseq_copy_number.tsv"), sep = "\t")
