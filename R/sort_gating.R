## The digitized gates of the cell sorts (data/sort_gating/), and how an event is placed in them.
##
## FACSDiva writes no gate definitions into its FCS files, so the gates were read off the printouts of the sorter: each plot of a
## printout page has its axes read from the printed tick marks and its gates traced as polygons (rectangles, the hand-drawn cell gate,
## the slanted bands of the sort gates P1-P8) or as intervals (the GFP histogram gates P9-P14), in the pixel coordinates of the page.
## An event is placed on a plot by mapping its two channel values to those pixel coordinates with the plot's axes, which is the
## display the gates were drawn in (linear scatter, biexponential fluorescence, logarithmic GFP histogram), and it is inside a gate
## when it is inside the gate's outline there and inside the gate's parent. The sort gates were then moved by a fraction of a pixel
## (at most 2.5) so that their counts reproduce the sorter's; the tables hold those final outlines.
##
## Axes: a linear or logarithmic axis is pixel = (value - a0) / a1 (log10 of the value for a log axis). A biexponential axis is the
## monotone (Fritsch-Carlson) spline through its printed ticks in asinh(value / 50) space, extended linearly beyond the outermost
## ticks and mirrored about the zero tick for negative values, as FACSDiva displays it; biex_knots.tsv holds the ticks.

read_sort_gating <- function(dir = SORT_GATING_DIR) {
  rd <- function(f) utils::read.delim(file.path(dir, f), stringsAsFactors = FALSE, na.strings = c("", "NA"))
  list(samples = rd("samples.tsv"), plots = rd("plots.tsv"), axes = rd("axes.tsv"), knots = rd("biex_knots.tsv"),
       gates = rd("gates.tsv"), counts = rd("sorter_counts.tsv"))
}

## value -> pixel for one axis
axis_map <- function(ax, knots, c0 = 50) {
  if (ax$type == "lin") return(function(v) (v - ax$a0) / ax$a1)
  if (ax$type == "log") return(function(v) (log10(pmax(v, 1e-3)) - ax$a0) / ax$a1)
  u <- knots$u; p <- knots$p; p0 <- ax$p0
  sf <- stats::splinefun(u, p, method = "monoH.FC")
  ug <- seq(asinh(-5000 / c0), asinh(3e5 / c0), length.out = 40001)
  pg <- sf(pmin(pmax(ug, min(u)), max(u)))
  lo <- ug < min(u); hi <- ug > max(u); n <- length(u)
  s_lo <- (p[2] - p[1]) / (u[2] - u[1]); s_hi <- (p[n] - p[n - 1]) / (u[n] - u[n - 1])
  pg[lo] <- p[1] + s_lo * (ug[lo] - u[1]); pg[hi] <- p[n] + s_hi * (ug[hi] - u[n])
  vg <- c0 * sinh(ug)
  neg <- vg < 0; pg[neg] <- 2 * p0 - stats::approx(vg, pg, xout = -vg[neg], rule = 2)$y
  function(v) stats::approx(vg, pg, xout = v, rule = 2)$y
}

## point in polygon by ray casting; a point exactly on an edge is decided as the digitizer decided it
in_polygon <- function(x, y, px, py) {
  n <- length(px); inside <- logical(length(x)); j <- n
  for (i in seq_len(n)) {
    cr <- ((py[i] > y) != (py[j] > y)) & (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + 1e-12) + px[i])
    inside <- xor(inside, cr); j <- i
  }
  inside
}

## the pixel position of every event on every plot of one sample
place_events <- function(ev, sample, sg) {
  pl <- sg$plots[sg$plots$sample == sample, ]
  out <- list()
  for (i in seq_len(nrow(pl))) {
    p <- pl[i, ]; pos <- list()
    for (d in c("x", "y")) {
      ch <- p[[paste0(d, "_channel")]]; if (is.na(ch)) next
      ax <- sg$axes[sg$axes$sample == sample & sg$axes$plot == p$plot & sg$axes$axis == d, ]
      kn <- sg$knots[sg$knots$sample == sample & sg$knots$plot == p$plot & sg$knots$axis == d, ]
      pos[[d]] <- axis_map(ax, kn[order(kn$knot), ])(ev[, ch])
    }
    out[[p$plot]] <- pos
  }
  out
}

## membership of every gate, parents first (the order of gates.tsv)
gate_events <- function(ev, sample, sg) {
  pos <- place_events(ev, sample, sg)
  g <- sg$gates[sg$gates$sample == sample, ]
  m <- list(all = rep(TRUE, nrow(ev)))
  for (k in unique(g$gate)) {
    gk <- g[g$gate == k, ]; gk <- gk[order(gk$vertex), ]; p <- pos[[gk$plot[1]]]
    inside <- if (gk$shape[1] == "interval") p$x >= gk$x[1] & p$x <= gk$x[2] else in_polygon(p$x, p$y, gk$x, gk$y)
    m[[k]] <- m[[gk$parent[1]]] & inside
  }
  list(member = m, position = pos)
}
