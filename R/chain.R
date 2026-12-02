## Positions between two assemblies from a UCSC chain file, without a Bioconductor liftOver: the contact maps are mm39 and
## everything else in the study is mm10.

## The ungapped blocks of the chain: [t_start, t_end) of the source maps to q_start.. of the target (0-based, as the chain
## writes them). Between two blocks of a chain the sequence has a gap on one side or both, and a position inside a gap has no
## counterpart, which is why a lift returns NA there instead of a guess.
chain_blocks <- function(chain_path) {
  lines <- readLines(if (grepl("\\.gz$", chain_path)) gzfile(chain_path) else chain_path, warn = FALSE)
  blocks <- vector("list", length(lines)); n <- 0L
  t_name <- q_name <- q_strand <- NA_character_; t_pos <- q_pos <- q_size <- NA_real_
  for (line in lines) {
    if (!nzchar(line)) next
    v <- strsplit(line, "[ \t]+")[[1]]
    if (v[1] == "chain") {
      t_name <- v[3]; t_pos <- as.numeric(v[6]); q_name <- v[8]; q_size <- as.numeric(v[9]); q_strand <- v[10]; q_pos <- as.numeric(v[11])
      next
    }
    size <- as.numeric(v[1])
    n <- n + 1L
    blocks[[n]] <- list(chrom = t_name, t_start = t_pos, t_end = t_pos + size, q_chrom = q_name, q_start = q_pos, q_strand = q_strand, q_size = q_size)
    if (length(v) == 3) { t_pos <- t_pos + size + as.numeric(v[2]); q_pos <- q_pos + size + as.numeric(v[3]) }
  }
  out <- do.call(rbind.data.frame, c(blocks[seq_len(n)], list(stringsAsFactors = FALSE)))
  out[order(out$chrom, out$t_start), ]
}

## The position in the target assembly, or NA for a position in no block. A position on a reverse-strand block is mirrored.
chain_lift <- function(blocks, chrom, pos) {
  lifted <- data.frame(q_chrom = rep(NA_character_, length(pos)), q_pos = rep(NA_real_, length(pos)), stringsAsFactors = FALSE)
  for (i in seq_along(pos)) {
    b <- blocks[blocks$chrom == chrom[i] & blocks$t_start <= pos[i] & pos[i] < blocks$t_end, ]
    if (!nrow(b)) next
    b <- b[1, ]
    q <- b$q_start + (pos[i] - b$t_start)
    lifted$q_chrom[i] <- b$q_chrom
    lifted$q_pos[i] <- if (b$q_strand == "+") q else b$q_size - q - 1
  }
  lifted
}
