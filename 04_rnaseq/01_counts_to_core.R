## Counts, annotation and the allele tables that every model in this folder is fitted on.
##
## Run from the repository root:  Rscript 04_rnaseq/01_counts_to_core.R
## Writes results/rnaseq_core.rds (read by 02-06; 02 and 03 add to it) and rnaseq_library_depth.tsv (Table S2)

source("config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
  library(GenomicRanges)
})

## ---- libraries and clones ------------------------------------------------
## One row per sequencing library, one clone per biological unit. A library with exclude = TRUE
## leaves every analysis, with the reason in its note; the column, not a clone name, decides,
## so dropping another line later needs no code change.
samples  <- fread(SAMPLE_SHEET, na.strings = c("", "NA"))
excluded <- samples[exclude %in% TRUE, .(library, clone, note)]
samples  <- samples[!exclude %in% TRUE][, exclude := NULL]

## The WASP tables name their columns X<run>_<index>, which is how an allele column finds its
## library; the run number itself is not an ordered factor, so it is mapped to run1/run2.
samples[, wasp_id := paste0("X", seq_run, "_", sub("_.*", "", count_col))]
samples[, run := factor(paste0("run", match(seq_run, sort(unique(seq_run)))))]

clones <- unique(samples[, .(clone, group, control, integration_chr,
                             integration_pos, integration_allele, has_gfp)])
stopifnot(!anyDuplicated(clones$clone))      # a clone's attributes must agree between its replicates
ctrl_clones <- clones[control == TRUE, clone]
wt_clones   <- clones[group == "WT", clone]

## ---- annotation ----------------------------------------------------------
## Gene spans, union-exon length for TPM, and the TSS of the principal transcript.
gtf_file <- data_path(GENCODE_GTF)
gtf <- import(gtf_file)
g   <- gtf[gtf$type == "gene"]
ann <- data.table(gene_id = sub("\\..*", "", g$gene_id), gene = g$gene_name,
                  chr = as.character(seqnames(g)), start = start(g), end = end(g),
                  strand = as.character(strand(g)), type = g$gene_type)
ex    <- gtf[gtf$type == "exon"]
ex_by <- reduce(split(ex, sub("\\..*", "", ex$gene_id)))
ann[, length := sum(width(ex_by))[gene_id]]

## rtracklayer keeps only the first `tag` of a transcript, so the APPRIS and CCDS tags that pick
## the principal transcript have to come from the raw attribute column.
tx <- fread(gtf_file, sep = "\t", header = FALSE, quote = "", skip = "chr",
            select = c(3, 4, 5, 7, 9))[V3 == "transcript"]
tx <- tx[, .(tx_start = V4, tx_end = V5, strand = V7,
             gene_id = sub('.*gene_id "([^".]+).*', "\\1", V9),
             tx_id   = sub('.*transcript_id "([^"]+)".*', "\\1", V9),
             appris  = as.integer(ifelse(grepl("appris_principal_", V9),
                                         sub('.*appris_principal_([0-9]).*', "\\1", V9), NA)),
             ccds    = grepl('tag "CCDS"', V9))]
tx[, rank := fifelse(is.na(appris), fifelse(ccds, 6L, 7L), appris)]
ptx <- tx[order(rank, -(tx_end - tx_start))][, .SD[1], by = gene_id]
ann[ptx, `:=`(tss = fifelse(i.strand == "+", i.tx_start, i.tx_end),
              tx_start = i.tx_start, tx_end = i.tx_end, tx_id = i.tx_id), on = "gene_id"]

## The allele tables are keyed on gene symbol, so a symbol that maps to more than one Ensembl ID
## cannot be resolved and is left out of the symbol-keyed lookups.
ann_uniq  <- ann[!gene %in% gene[duplicated(gene)]]
locus_ann <- ann[chr == "chr6" & tx_end > FIG6_WINDOW[1] & tx_start < FIG6_WINDOW[2] &
                   type == "protein_coding"]

## ---- total counts --------------------------------------------------------
## The two runs were counted separately and are joined on Ensembl ID, because gene symbols are
## not unique. The core facility leaves out genes with no reads in any library of a run, so a
## gene missing from one table is zero there and not absent: an intersection would lose the ~4,300
## genes that are silent in one run, among them C3ar1, which is expressed in a single run-1 clone.
read_total <- function(f) {
  x <- fread(f)
  m <- as.matrix(x[, grep("^[0-9]+_", names(x), value = TRUE), with = FALSE])
  rownames(m) <- x$ensembl_gene_id
  stopifnot(!any(rowSums(m) == 0))           # absent has to mean zero in every library of the run
  m
}
tot_runs <- lapply(names(RNASEQ_COUNTS), function(r) read_total(rnaseq_path(r, RNASEQ_COUNTS[[r]])))
names(tot_runs) <- names(RNASEQ_COUNTS)
ids <- Reduce(union, lapply(tot_runs, rownames))
tot <- do.call(cbind, lapply(seq_len(nrow(samples)), function(i) {
  m <- tot_runs[[as.character(samples$seq_run[i])]]
  v <- m[match(ids, rownames(m)), samples$count_col[i]]
  v[is.na(v)] <- 0L
  v
}))
dimnames(tot) <- list(ids, samples$library)

## GFP came from a separate mapping that also counted Sox2. Rescaling by the ratio of the two Sox2
## counts puts GFP on the scale of the core facility's counts, which is what lets it share a model
## and size factors with them.
gfp_tab <- fread(data_path(RNASEQ_GFP_SOX2))
gfp_raw <- unlist(gfp_tab[genes == "GFP",   samples$library, with = FALSE])
sox2_v  <- unlist(gfp_tab[genes == "Sox2V", samples$library, with = FALSE])
sox2_id <- ann_uniq[gene == "Sox2", gene_id]
tot <- rbind(tot, GFP = round(gfp_raw * tot[sox2_id, ] / sox2_v))
ann <- rbind(ann, data.table(gene_id = "GFP", gene = "GFP", chr = "construct", start = NA,
                             end = NA, strand = "*", type = "reporter", length = GFP_LENGTH,
                             tss = NA), fill = TRUE)
ann_uniq <- rbind(ann_uniq, ann[gene_id == "GFP"], fill = TRUE)

## ---- TPM -----------------------------------------------------------------
len_kb <- ann[match(rownames(tot), gene_id), length] / 1e3
rpk    <- tot[!is.na(len_kb), ] / len_kb[!is.na(len_kb)]
tpm    <- t(t(rpk) / colSums(rpk)) * 1e6

## ---- allele-assigned counts ----------------------------------------------
## Columns are matched to libraries by their X<run>_<index> prefix rather than by position, which
## would rely on the allele caller writing samples in the same order as the count table.
read_wasp <- function(f) {
  x   <- fread(f)
  cn  <- names(x)[-1]
  id  <- sub("^(X[0-9]+_[0-9]+)_.*$", "\\1", cn)
  al  <- ifelse(grepl("_(129S1|129)$", cn), "129", ifelse(grepl("_(CAS|CAST)$", cn), "CAST", NA))
  lib <- samples$library[match(id, samples$wasp_id)]
  keep <- !is.na(lib) & !is.na(al)
  one <- function(a) {
    m <- as.matrix(x[, cn[keep & al == a], with = FALSE])
    dimnames(m) <- list(x[[1]], lib[keep & al == a])
    m
  }
  list(a129 = one("129"), cast = one("CAST"))
}
wasp  <- lapply(names(RNASEQ_WASP), function(r) read_wasp(rnaseq_path(r, RNASEQ_WASP[[r]])))
g_ase <- Reduce(intersect, lapply(wasp, function(w) rownames(w$a129)))
A129  <- do.call(cbind, lapply(wasp, function(w) w$a129[g_ase, ]))
ACAST <- do.call(cbind, lapply(wasp, function(w) w$cast[g_ase, colnames(w$a129)]))

auto  <- ann_uniq[match(rownames(A129), gene), chr] %in% AUTOSOMES
A129  <- A129[auto, ]
ACAST <- ACAST[auto, ]

## Technical replicates of one clone are summed here: the allele-specific models compare the two
## alleles of a clone with each other, so a second library of the same clone adds depth to that
## comparison and not a degree of freedom. The total-count models keep them apart instead.
by_clone <- function(m) {
  cl <- samples$clone[match(colnames(m), samples$library)]
  t(rowsum(t(m), cl))
}
C129  <- by_clone(A129)
CCAST <- by_clone(ACAST)

dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(samples = samples, excluded = excluded, clones = clones,
             ctrl_clones = ctrl_clones, wt_clones = wt_clones,
             ann = ann, ann_uniq = ann_uniq, tot = tot, tpm = tpm,
             A129 = A129, ACAST = ACAST, C129 = C129, CCAST = CCAST,
             window = FIG6_WINDOW, locus_ann = locus_ann),
        results_path("rnaseq_core.rds"))

## Read depth per library, as Supplementary Table S2 reports it.
fwrite(data.table(library = samples$library, clone = samples$clone, run = as.character(samples$run),
                  gene_reads = colSums(tot)[samples$library],
                  allele_reads = (colSums(A129) + colSums(ACAST))[samples$library]),
       results_path("rnaseq_library_depth.tsv"), sep = "\t")
