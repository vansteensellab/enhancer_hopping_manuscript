## The fluorescence floor of the minCMV-GFP sort-seq screen (Supplementary Figure S1), calibrated on the RNA-seq clones.
##
## The control without a reporter gives 365 a.u. of autofluorescence, but the integrations outside the Nanog TAD sit only
## ~280 a.u. above it, so the low end of the screen depends heavily on that one value. The RNA-seq clones measure the same
## reporter independently. For each clone with a site in the TAD: x is its GFP log2 fold-change on total counts (its own
## site model, 04_site_models.R), and m is the median MFI of the GFP-screen integrations within PROTEIN_WINDOW of its site.
## For a floor f the sort-seq log2 fold-change is log2((m - f) / (M - f)), M the median MFI outside the TAD, and the
## floor is the value from 0 to M - 1 a.u. that minimizes the root-mean-square difference from x. A ratio at or below 0
## is floored at 1/64 (-6 log2), which keeps the difference defined and makes such a floor expensive. The interval
## resamples the clones (SEED_GFP_FLOOR, 1,000 times).
##
## The integrations are the drawn rows of the GFP screen (02_locus_tables.R), with their raw MFI. An integration at or
## below the measured autofluorescence has no score at that value and is not used.
##
## GFP_FLOOR in config.R is what 02_sortseq scores the GFP screen with; this script stops if the estimate is not that value.
## Run from the repository root, after 02_sortseq and 04_site_models.R:  Rscript 04_rnaseq/06_gfp_floor.R
## Writes results/sortseq_gfp_floor.tsv (the fit), _curve (S1A), _clones and _lines (S1B), _integrations (S1C),
## sortseq_gfp_range.tsv (S1D)

source("config.R")
suppressPackageStartupMessages(library(data.table))

core   <- readRDS(results_path("rnaseq_core.rds"))
pairs  <- fread(results_path("rnaseq_site_pairs.tsv"))
gfp_ss <- fread(results_path("sortseq_locus_HP2396_pool3_GFP.tsv"))[set_aside == ""]
M  <- unique(gfp_ss$median_MFI_s); stopifnot(length(M) == 1)
af <- AUTOFLUORESCENCE_GFP
ints <- gfp_ss[chr == "chr6" & mean_MFI > af, .(start, mfi = mean_MFI)]

clones <- core$clones[group %in% c("WT", "locus") & integration_chr == "chr6" & has_gfp == TRUE, .(clone, group, pos = integration_pos)]
x_of <- pairs[gene == "GFP" & is.finite(tot_lfc), .(clone, x = tot_lfc, se = tot_se)]
rows <- merge(clones, x_of, by = "clone")[, {
  v <- ints[abs(start - pos) <= PROTEIN_WINDOW, mfi]
  if (length(v)) list(n_int = length(v), mfi = median(v)) else NULL
}, by = .(clone, group, pos, x, se)]

FLOOR_RATIO <- 1 / 64
sse <- function(m, x, f) { v <- (m - f) / (M - f); sum((log2(pmax(v, FLOOR_RATIO)) - x)^2) }
candidates <- 0:(floor(M) - 1)
fit_floor <- function(m, x) { s <- vapply(candidates, function(f) sse(m, x, f), 0); i <- which.min(s)
                              c(floor = candidates[i], rmsd = sqrt(s[i] / length(x))) }

## The resampling uses the random generator the published intervals were drawn with in the figure tool (mulberry32),
## so that they are reproduced exactly rather than to Monte-Carlo noise. Unsigned 32-bit arithmetic on doubles.
u32  <- function(v) v %% 4294967296
s32  <- function(v) { v <- u32(v); as.integer(ifelse(v >= 2147483648, v - 4294967296, v)) }
xor  <- function(a, b) u32(bitwXor(s32(a), s32(b)))
or   <- function(a, b) u32(bitwOr(s32(a), s32(b)))
imul <- function(a, b) { ah <- a %/% 65536; al <- a %% 65536; bh <- b %/% 65536; bl <- b %% 65536
                         u32(((ah * bl + al * bh) %% 65536) * 65536 + al * bl) }
mulberry32 <- function(seed) {
  state <- u32(seed)
  function() {
    state <<- u32(state + 1831565813)                        # 0x6D2B79F5
    t <- imul(xor(state, state %/% 32768), or(state, 1))
    t <- xor(t, u32(t + imul(xor(t, t %/% 128), or(t, 61))))
    xor(t, t %/% 16384) / 4294967296
  }
}
quantile7 <- function(v, p) unname(quantile(v, p, type = 7))

best <- fit_floor(rows$mfi, rows$x)
draw <- mulberry32(SEED_GFP_FLOOR)
boot <- vapply(seq_len(N_BOOT_GFP_FLOOR), function(b) {
  idx <- vapply(seq_len(nrow(rows)), function(i) floor(draw() * nrow(rows)), 0) + 1
  fit_floor(rows$mfi[idx], rows$x[idx])[["floor"]]
}, 0)
rmsd_at <- function(f) sqrt(sse(rows$mfi, rows$x, f) / nrow(rows))
out <- data.table(n_clones = nrow(rows), median_outside = M, floor = best[["floor"]], rmsd = best[["rmsd"]],
                  floor_lo = quantile7(boot, 0.025), floor_hi = quantile7(boot, 0.975),
                  measured_autofluorescence = af, rmsd_at_measured = rmsd_at(af))
curve <- data.table(floor = candidates, rmsd = vapply(candidates, rmsd_at, 0))
rows[, `:=`(y_measured = log2(pmax((mfi - af) / (M - af), FLOOR_RATIO)),
            y_floor = log2(pmax((mfi - best[["floor"]]) / (M - best[["floor"]]), FLOOR_RATIO)))]

## Panel B: the clones at both values, each with its least-squares line.
line_of <- function(y, label) { fit <- lm(y ~ rows$x); ci <- confint(fit)
  data.table(floor = label, slope = coef(fit)[[2]], slope_lo = ci[2, 1], slope_hi = ci[2, 2], intercept = coef(fit)[[1]],
             rmsd_to_identity = sqrt(mean((y - rows$x)^2))) }
lines_b <- rbind(line_of(rows$y_measured, af), line_of(rows$y_floor, best[["floor"]]))

## Panel C: the integrations of the GFP screen at the measured value and at the floor (no value at or below it).
at <- function(mfi, f) { y <- rep(NA_real_, length(mfi)); ok <- !is.na(mfi) & mfi > f; y[ok] <- log2((mfi[ok] - f) / (M - f)); y }
panel_c <- gfp_ss[chr == "chr6", .(start, strand, set_aside, mfi = mean_MFI, y_measured = at(mean_MFI, af),
                                   y_floor = at(mean_MFI, best[["floor"]]))]

## Panel D: how far the reporter moves from its baseline to its maximum. RNA-seq: the Delta-5SE clones (GFP TPM over
## their median) against the near-WT clones that carry the reporter (their GFP log2 fold-change). Sort-seq, at each
## value: the integrations outside the Nanog TAD against those next to the reporter (GFP_NEAR). The span is the
## difference of the medians; its interval resamples both groups (SEED_GFP_RANGE, 1,000 times).
gfp_id <- core$ann[gene == "GFP", gene_id][1]
tpm_clone <- core$samples[, .(tpm = mean(core$tpm[gfp_id, library])), by = clone]
del <- tpm_clone[clone %in% core$ctrl_clones & tpm > 0]
near_wt <- core$clones[group == "WT" & has_gfp == TRUE, clone]
rna_max <- pairs[gene == "GFP" & clone %in% near_wt & is.finite(tot_lfc), tot_lfc]
outside <- gfp_ss[nanog_region == "Outside Nanog locus", mean_MFI]
near    <- gfp_ss[chr == "chr6" & start >= GFP_NEAR[1] & start <= GFP_NEAR[2], mean_MFI]
draw_d  <- mulberry32(SEED_GFP_RANGE)
span_of <- function(column, base, top, n_below = 0L) {
  base <- base[is.finite(base)]; top <- top[is.finite(top)]
  boot <- sort(vapply(seq_len(1000), function(b) {
    rb <- base[floor(vapply(base, function(z) draw_d(), 0) * length(base)) + 1]
    rt <- top[floor(vapply(top, function(z) draw_d(), 0) * length(top)) + 1]
    median(rt) - median(rb) }, 0))
  data.table(column = column, n_baseline = length(base), n_maximum = length(top), below_floor = n_below,
             median_baseline = median(base), median_maximum = median(top), span = median(top) - median(base),
             span_lo = boot[25], span_hi = boot[975])
}
panel_d <- rbind(span_of("RNA-seq", log2(del$tpm / median(del$tpm)), rna_max),
                 rbindlist(lapply(c(af, best[["floor"]]), function(f)
                   span_of(paste("sort-seq, floor", f), at(outside, f), at(near, f),
                           sum(outside <= f) + sum(near <= f)))))
panel_d[, fold := 2^span]

fwrite(out, results_path("sortseq_gfp_floor.tsv"), sep = "\t")
fwrite(curve, results_path("sortseq_gfp_floor_curve.tsv"), sep = "\t")
fwrite(rows, results_path("sortseq_gfp_floor_clones.tsv"), sep = "\t")
fwrite(lines_b, results_path("sortseq_gfp_floor_lines.tsv"), sep = "\t")
fwrite(panel_c, results_path("sortseq_gfp_floor_integrations.tsv"), sep = "\t")
fwrite(panel_d, results_path("sortseq_gfp_range.tsv"), sep = "\t")
if (best[["floor"]] != GFP_FLOOR)
  stop("GFP_FLOOR in config.R is ", GFP_FLOOR, " but the calibration gives ", best[["floor"]],
       ": set it and run 02_sortseq again")
