## Minimal reader of FCS 3.0/3.1 list-mode files with float data, as the BD FACSAria Fusion writes them (so that the gating needs no
## Bioconductor flow package). read_fcs(path) returns list(kw = the keywords, data = numeric matrix of events x parameters).
read_fcs <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  hdr <- rawToChar(readBin(con, "raw", 58))
  off <- as.numeric(trimws(substring(hdr, c(11, 19, 27, 35), c(18, 26, 34, 42))))
  seek(con, off[1]); txt <- readBin(con, "raw", off[2] - off[1] + 1)
  txt <- rawToChar(txt[txt != as.raw(0)])
  delim <- substr(txt, 1, 1)
  body <- substr(txt, 2, nchar(txt))
  ## split on single delimiters; doubled delimiters are escaped literal delimiters
  esc <- "\001ESC\001"
  body <- gsub(paste0(delim, delim), esc, body, fixed = TRUE)
  parts <- strsplit(body, delim, fixed = TRUE)[[1]]
  parts <- gsub(esc, delim, parts, fixed = TRUE)
  if (length(parts) %% 2 == 1) parts <- parts[-length(parts)]
  kw <- setNames(parts[c(FALSE, TRUE)], toupper(parts[c(TRUE, FALSE)]))
  dstart <- off[3]; dend <- off[4]
  if (dstart == 0) { dstart <- as.numeric(kw[["$BEGINDATA"]]); dend <- as.numeric(kw[["$ENDDATA"]]) }
  npar <- as.integer(kw[["$PAR"]]); ntot <- as.integer(kw[["$TOT"]])
  stopifnot(kw[["$DATATYPE"]] == "F")
  endian <- if (kw[["$BYTEORD"]] %in% c("1,2,3,4", "1,2")) "little" else "big"
  seek(con, dstart)
  v <- readBin(con, "numeric", n = npar * ntot, size = 4, endian = endian)
  m <- matrix(v, ncol = npar, byrow = TRUE)
  colnames(m) <- vapply(seq_len(npar), function(i) kw[[paste0("$P", i, "N")]], "")
  list(kw = kw, data = m)
}
