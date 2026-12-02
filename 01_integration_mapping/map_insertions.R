# The last step of the integration-mapping workflow: collapses the Tn5 ends of one sample into integration sites and
# writes the table that 02_sortseq reads. Called by rule map_insertions_mvmod of the Snakefile.

# Initialise script -------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
  library(argparse)
  library(GenomicRanges)
})

# Parse command line arguments --------------------------------------------
parser <- argparse::ArgumentParser(description = 'Collapse Tn5 ends into integration sites.')
parser$add_argument('--input', help = 'Putative integration sites reported by the pipeline script "find_insertions.sh".')
parser$add_argument('--strand_mode', choices = c('ignore', 'respect'), default = 'ignore', 
                    help = paste("How to treat strand when clustering insertion sites at the same position.",
                                 "'ignore' (default, matches the original tagmapAnalyseR behaviour) merges",
                                 "reads on both strands into one site - correct when a single insertion is",
                                 "expected to yield reads on both strands from the two arm-specific reactions.",
                                 "'respect' clusters + and - reads separately, so co-located",
                                 "opposite-orientation events are reported as distinct sites - use this if",
                                 "independent insertions at the exact same position in opposite orientation",
                                 "cannot be ruled out. Note this will also split any single insertion that",
                                 "was validated by both arm reactions into two rows."))
parser$add_argument('--bam', help = 'Sorted BAM files with both forward and reverse TagMap reads.')
parser$add_argument('--overhang', help = 'Expected overhang of the integration site (e.g. TTAA, TA).')
parser$add_argument('--depth', help = 'Minimum read depth of integration sites.')
parser$add_argument('--samtools', help = 'Path to samtools executable.')
parser$add_argument('--out', help = 'File for result output.')
argv <- parser$parse_args()
# Tied candidate positions are picked at random (sample.int below); the fixed seed makes a rerun give the same picks.
set.seed(1)

# Split BAM path into separate items for forward and/or reverse BAM files
argv$bam <- unlist(strsplit(argv$bam, split = ' '))



# Check filtered reads file is not empty ----------------------------------
if (file.size(argv$input) != 0) {
  
  # 1. Read and name input ---------------------------------------------------
  dt <- fread(argv$input)
  
  setnames(dt, c("read_name", "chr", "read_start", "read_end", "strand",
                 "mapq", "TIS_seq", "TIS_start", "TIS_end", "region_start",
                 "region_end", "tn5_end", "reaction"))
  
  dt[, `:=`(
    TIS_start    = as.integer(TIS_start),
    TIS_end      = as.integer(TIS_end),
    region_start = as.integer(region_start),
    region_end   = as.integer(region_end),
    mapq         = as.integer(mapq)
  )]
  
  overhangLength <- nchar(argv$overhang)
  padding        <- (overhangLength * 2) + 2
  min_depth      <- as.integer(argv$depth)
  
  # One sample per input file: to cluster several samples independently, add `sample` to the `by=` groupings below.
  
  # 1a. Normalise strand to transposon orientation ----------------------------
  # Fw and Rv are separate tagmentation-arm reactions reading outward from
  # opposite (inverted) ends of the transposon. For a single real insertion,
  # the Fw-arm read and the Rv-arm read therefore align to *opposite* raw
  # genomic strands by design (see upstream script). Raw `strand` is only
  # meaningful once you know which arm produced it, so it cannot be pooled
  # or clustered across Fw/Rv as-is. `orientation` re-expresses both arms in
  # a single, consistent frame (using Fw's raw strand as the reference):
  # Fw reads keep their raw strand; Rv reads are flipped. A true single
  # insertion should then show *matching* orientation between its
  # supporting Fw and Rv reads.
  dt[, orientation := fifelse(
    reaction == "Fw",
    strand,
    fifelse(strand == "+", "-", fifelse(strand == "-", "+", strand))
  )]
  
  # 2. Flag reads with an ambiguous (locally shifted) position ---------------
  # A read counts as ambiguous if its immediate neighbour (by sorted TIS_start, on the same chromosome) sits within
  # `padding` bp.
  # shift() is qualified below: GenomicRanges attaches IRanges, whose shift() masks data.table's and takes no `type=`.
  setorder(dt, chr, TIS_start)
  dt[, `:=`(
    .next_start = data.table::shift(TIS_start, type = "lead"),
    .prev_start = data.table::shift(TIS_start, type = "lag"),
    .next_chr   = data.table::shift(chr, type = "lead"),
    .prev_chr   = data.table::shift(chr, type = "lag")
  )]
  dt[, is_ambiguous := (
    (!is.na(.next_start) & .next_chr == chr &
       (.next_start - TIS_start) >= 1 & (.next_start - TIS_start) <= padding) |
      (!is.na(.prev_start) & .prev_chr == chr &
         (TIS_start - .prev_start) >= 1 & (TIS_start - .prev_start) <= padding)
  )]
  dt[, c(".next_start", ".prev_start", ".next_chr", ".prev_chr") := NULL]
  
  # Reference table: read support per exact (chr, TIS_start, TIS_end)
  readsPerTIS <- dt[, .N, by = .(chr, TIS_start, TIS_end)]
  
  # 3. Cluster reads into insertion sites -------------------------------------
  # Real interval merge: reads whose [TIS_start, TIS_end] footprints overlap
  # or are immediately adjacent (0bp gap) are merged into one site.
  # `ignore_strand = TRUE` (strand_mode = "ignore", the default) merges reads
  # on both strands at the same position - correct when a single insertion is
  # expected to yield reads on both strands via the two arm-specific
  # reactions. `ignore_strand = FALSE` (strand_mode = "respect") clusters +
  # and - reads separately, so co-located opposite-orientation events come
  # out as distinct sites, at the cost of also splitting any single insertion
  # that was validated by both arm reactions into two rows.
  # Clustering (and the final reported strand, below) is done on
  # `orientation`, not raw `strand`: a real single insertion validated by
  # both Fw and Rv arms has *matching* orientation but *opposite* raw
  # strand, so clustering on raw strand under strand_mode = "respect" would
  # incorrectly split it into two rows.
  ignore_strand <- !identical(argv$strand_mode, "respect")
  
  gr <- GenomicRanges::GRanges(
    seqnames = dt$chr,
    ranges   = IRanges::IRanges(start = dt$TIS_start, end = dt$TIS_end),
    strand   = dt$orientation
  )
  
  reduced <- GenomicRanges::reduce(gr, min.gapwidth = 1, ignore.strand = ignore_strand,
                                   with.revmap = TRUE)
  revmapList <- as.list(GenomicRanges::mcols(reduced)$revmap)
  
  # 4. Aggregate each cluster --------------------------------------------------
  mapped <- rbindlist(lapply(seq_along(revmapList), function(i) {
    
    idx  <- revmapList[[i]]
    rows <- dt[idx]
    this_chr <- rows$chr[1]
    
    site_start <- GenomicRanges::start(reduced)[i]
    site_end   <- GenomicRanges::end(reduced)[i]
    width      <- site_end - site_start + 1
    
    if (width > overhangLength) {
      # Ambiguous / shifted site: resolve to one representative position.
      candidates <- unique(rows[is_ambiguous == TRUE, .(TIS_start, TIS_end, TIS_seq)])
      
      if (nrow(candidates) == 0) {
        # Fallback for the rare case where none of this cluster's reads were
        # individually flagged ambiguous: consider all unique positions
        # actually present in the cluster instead.
        candidates <- unique(rows[, .(TIS_start, TIS_end, TIS_seq)])
      }
      
      candidates[, chr := this_chr]
      candidates <- merge(candidates, readsPerTIS,
                          by = c("chr", "TIS_start", "TIS_end"), all.x = TRUE)
      candidates[is.na(N), N := 0L]
      
      if (length(unique(candidates$N)) == 1) {
        # A tied candidate with an unresolved TIS_seq can't match the
        # expected overhang by definition, so treat it as non-matching
        # (FALSE) rather than letting NA propagate into the comparison.
        matches_overhang <- !is.na(candidates$TIS_seq) &
          candidates$TIS_seq == argv$overhang
        
        if (anyNA(candidates$TIS_seq)) {
          cat(sprintf(paste0("NOTE: tied candidates at %s:%d-%d include ",
                             "%d/%d with unresolved TIS_seq; treated as ",
                             "non-matching the overhang.\n"),
                      this_chr, candidates$TIS_start[1], candidates$TIS_end[1],
                      sum(is.na(candidates$TIS_seq)), nrow(candidates)))
        }
        
        if (all(matches_overhang)) {
          pick <- candidates[sample.int(.N, 1)]
        } else if (sum(matches_overhang) == 1) {
          pick <- candidates[matches_overhang]
        } else if (sum(matches_overhang) == 0) {
          pick <- candidates[sample.int(.N, 1)]
        } else {
          matching <- candidates[matches_overhang]
          pick <- matching[sample.int(.N, 1)]
        }
      } else {
        pick <- candidates[which.max(N)]
      }
      
      final_start <- pick$TIS_start
      final_end   <- pick$TIS_end
      final_seq   <- pick$TIS_seq
      
    } else {
      # Unambiguous: a single consistent position across the whole cluster
      final_start <- site_start
      final_end   <- site_end
      seqs <- rows$TIS_seq
      if (length(unique(seqs)) == 1) {
        final_seq <- seqs[1]
      } else {
        tab <- table(seqs)
        if (length(unique(tab)) == 1) {
          final_seq <- sample(names(tab), 1)
        } else {
          final_seq <- names(which.max(tab))
        }
      }
    }
    
    # (this_chr, captured above via rows$chr[1], is used here rather than
    # GenomicRanges::seqnames(reduced)[i] - both give the same value)
    data.table(
      chr               = this_chr,
      start             = final_start,
      end               = final_end,
      seq               = final_seq,
      # The reported strand is the transposon orientation (normalised across Fw/Rv, step 1a), not the raw read strand.
      strand            = names(sort(table(rows$orientation), decreasing = TRUE))[1],
      region_start      = min(rows$region_start),
      region_end        = max(rows$region_end),
      read_count        = nrow(rows),
      read_count_fw_plus  = sum(rows$reaction == "Fw" & rows$orientation == "+"),
      read_count_fw_minus = sum(rows$reaction == "Fw" & rows$orientation == "-"),
      read_count_rv_plus  = sum(rows$reaction == "Rv" & rows$orientation == "+"),
      read_count_rv_minus = sum(rows$reaction == "Rv" & rows$orientation == "-"),
      mapq              = as.numeric(median(rows$mapq, na.rm = TRUE)),
      tn5_ends          = paste(rows$tn5_end, collapse = ",")
    )
  }))
  
  # 5. Apply the depth filter --------------------------------------------------
  mapped <- mapped[read_count >= min_depth]
  
  # 6. Write output -------------------------------------------------------------
  if (nrow(mapped) > 0) {
    fwrite(mapped, file = argv$out, sep = "\t", na = ".", quote = FALSE)
  } else {
    # Catch cases where all rows were filtered out by depth
    file.create(argv$out)
  }
  
} else {
  # Create empty file
  file.create(argv$out)
}