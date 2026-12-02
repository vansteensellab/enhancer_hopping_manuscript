## Reading balanced contact maps out of .mcool files with hdf5r. Sourced by 05_contact.
##
## Resolutions are looked up by the bin size stored in each group, in either layout (resolutions/<bin size>, or numbered
## groups with the bin size only in an attribute). A row of pixels is read whole and filtered: the rows of the fine
## resolutions are not always sorted by bin2, so cutting a row at the first partner past the window would lose data.

suppressMessages(library(hdf5r))

## ---- opening a map ----------------------------------------------------------------------------------------------
## Every group of the file that holds a map, with its bin size.
cooler_groups <- function(path) {
  h <- H5File$new(path, mode = "r")
  ## closes its own handle only: close_all() would also close the objects of a map that the caller has open on the same file
  on.exit(h$close())
  top <- names(h)
  candidates <- if ("resolutions" %in% top) paste0("resolutions/", names(h[["resolutions"]]))
                else if (all(c("bins", "pixels") %in% top)) "/" else top
  out <- lapply(candidates, function(g) {
    node <- if (g == "/") h else h[[g]]
    if (!inherits(node, "H5Group") || !all(c("bins", "pixels") %in% names(node))) return(NULL)
    bin_size <- if ("bin-size" %in% h5attr_names(node)) as.integer(h5attr(node, "bin-size")) else NA_integer_
    ## a file written without the attribute still names its resolution in the group name
    if (is.na(bin_size) && grepl("^[0-9]+$", basename(g))) bin_size <- as.integer(basename(g))
    assembly <- if ("genome-assembly" %in% h5attr_names(node)) as.character(h5attr(node, "genome-assembly")) else ""
    data.frame(group = g, bin_size = bin_size, assembly = assembly,
               nnz = if ("nnz" %in% h5attr_names(node)) as.numeric(h5attr(node, "nnz")) else NA_real_,
               storage = if ("storage-mode" %in% h5attr_names(node)) as.character(h5attr(node, "storage-mode")) else "symmetric-upper",
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  out[order(out$bin_size), , drop = FALSE]
}

## A handle on one resolution. The index vectors are read once: bin1_offset has one entry per bin, which is small even
## for the finest map of a deep experiment, and it is what makes a row of pixels a single contiguous read.
cooler_open <- function(path, bin_size) {
  groups <- cooler_groups(path)
  g <- groups[groups$bin_size == bin_size & !is.na(groups$bin_size), , drop = FALSE]
  if (!nrow(g)) stop(sprintf("no %d-bp resolution in %s (found %s)", bin_size, basename(path), paste(groups$bin_size, collapse = ", ")))
  h <- H5File$new(path, mode = "r")
  node <- if (g$group[1] == "/") h else h[[g$group[1]]]
  chroms <- data.frame(name = node[["chroms/name"]][], length = as.numeric(node[["chroms/length"]][]), stringsAsFactors = FALSE)
  chroms$offset <- node[["indexes/chrom_offset"]][][seq_len(nrow(chroms))]   # first bin of each chromosome, 0-based
  structure(list(h5 = h, node = node, path = path, bin_size = bin_size, chroms = chroms,
                 bin1_offset = node[["indexes/bin1_offset"]][], weight = node[["bins/weight"]]),
            class = "cooler_map")
}
cooler_close <- function(cool) cool$h5$close_all()

## ---- coordinates ------------------------------------------------------------------------------------------------
## 0-based id of the bin of a chromosome that contains `pos` (a 0-based coordinate, as the chain and the bins use).
cooler_bin_of <- function(cool, chrom, pos) {
  cool$chroms$offset[match(chrom, cool$chroms$name)] + as.integer(pos %/% cool$bin_size)
}

## ---- reading a window -------------------------------------------------------------------------------------------
## The balanced and the raw contacts of a square window of consecutive bins [first, last] (0-based global ids), as
## dense symmetric matrices. Balanced = count * w_i * w_j, NaN where either bin has no weight (the balancing removed
## it); a pair of bins that both have a weight but no stored pixel is a true zero, not a missing value (treating it as
## missing raises the profile by up to a factor of two in sparse bins).
##
## Row by row, so that nothing larger than one row of pixels is ever in memory (a Micro-C row of 15.6 billion
## interactions has tens of thousands). Each row's bin2 are filtered to the window; both triangles are filled from
## whichever triangle the file stores, so a file in "square" storage mode gives the same matrix.
cooler_window <- function(cool, first, last) {
  n <- last - first + 1L
  ids <- first:last
  w <- cool$weight[first + 1L:n]
  counts <- matrix(0, n, n)
  p2 <- cool$node[["pixels/bin2_id"]]
  pc <- cool$node[["pixels/count"]]
  for (k in seq_len(n)) {
    a <- cool$bin1_offset[ids[k] + 1L] + 1
    z <- cool$bin1_offset[ids[k] + 2L]
    if (z < a) next
    b2 <- p2[a:z]
    keep <- b2 >= first & b2 <= last
    if (!any(keep)) next
    j <- b2[keep] - first + 1L
    cnt <- pc[a:z][keep]
    counts[cbind(rep(k, length(j)), j)] <- cnt
    counts[cbind(j, rep(k, length(j)))] <- cnt
  }
  balanced <- counts * outer(w, w)
  list(first = first, n = n, weight = w, counts = counts, balanced = balanced)
}
