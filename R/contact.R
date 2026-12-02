## The virtual 4C of a contact map and the statistics of Figure 4, as functions. Used by 05_contact/01_virtual_4c.R and
## 02_response_vs_contact.R.
##
## The recipe is the one of the RCMC Virtual 4C Viewer v2 that drew the published Figure 4. Its source is not available,
## so every step below was recovered from its output and then tested against it (05_contact/README.md, "What was
## recovered, and how well"). A step whose reason is a guess says so.

## ---- one viewpoint profile ----------------------------------------------------------------------------------------
## `balanced` is the balanced matrix of consecutive bins (cooler_window()$balanced) and `vp` the index (1-based) of the
## middle bin of the viewpoint. Returns one row per bin:
##   contact    the mean of the balanced contacts of the viewpoint bins with the bin, NA in the viewpoint itself and where the
##              bin has no weight; a bin that has a weight but no reads is a true zero
##   smoothed   the mean of `contact` over the bins of the window of `smooth` bins around the bin that have a value, and only
##              for bins that have a value themselves. A bin without one stays empty rather than borrowing from its neighbors,
##              so that the gaps of the balanced map stay visible and are filled in one place (gap_fill_oe)
##   expected   the mean balanced contact on the diagonal of the bin's distance from the viewpoint, over the pairs of bins
##              that both have a weight, in the same window, smoothed like `smoothed`; in the bins that have no contact
##              of their own (the viewpoint, the gaps) it is interpolated between the bins on either side (gap_fill)
##   oe         smoothed / expected, where the bin has a contact of its own
## The expected value is smoothed with the same window over the same bins as the contact, so that the two see the same part
## of the map and their ratio is not moved by where the gaps are.
virtual_4c_profile <- function(balanced, vp, n_vp = 3L, smooth = 7L) {
  n <- nrow(balanced)
  vp_bins <- vp + seq(-(n_vp %/% 2), n_vp %/% 2)
  contact <- colMeans(balanced[vp_bins, , drop = FALSE])
  contact[vp_bins] <- NA            # contacts within a few hundred bp of the viewpoint are the ligation artifacts of its own fragment
  half <- smooth %/% 2
  rolling <- function(v, needs_self) {
    vapply(seq_len(n), function(i) {
      if (needs_self && !is.finite(contact[i])) return(NA_real_)
      window <- max(1, i - half):min(n, i + half)
      use <- is.finite(contact[window])
      if (any(use)) mean(v[window][use]) else NA_real_
    }, numeric(1))
  }
  smoothed <- rolling(contact, TRUE)

  ## expected contact at a distance, from the diagonals of the whole window. Diagonals 0 and 1 are kept although the
  ## balancing ignored them: the viewer kept them, and they only enter the expected value of the bins next to the viewpoint.
  per_diagonal <- vapply(0:(n - 1), function(d) {
    v <- balanced[cbind(1:(n - d), (1 + d):n)]
    if (any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_
  }, numeric(1))
  at_viewpoint_bins <- vapply(seq_len(n), function(j) mean(per_diagonal[abs(j - vp_bins) + 1L]), numeric(1))
  ## the expected value is first smoothed only where the bin has a contact of its own, then filled across the rest. Inside the
  ## viewpoint this makes it flat (the value two bins out on both sides, which are equal by symmetry), as the viewer's was, and
  ## nothing is invented for the distance of one bin or less, where the balancing ignored the diagonals.
  expected <- gap_fill(rolling(at_viewpoint_bins, TRUE), seq_len(n))

  data.frame(index = seq_len(n), contact = contact, smoothed = smoothed, expected = expected, oe = smoothed / expected)
}

## ---- the gap fill ------------------------------------------------------------------------------------------------
## A quantity of a bin that has none (no weight, or the viewpoint) from the nearest bins on either side that have one, by
## linear interpolation of its logarithm along the position: for an O/E or a decay it is the fold change that is
## interpolated, so that a bin halfway between a 2-fold and a 0.5-fold neighbor is 1. A bin outside the outermost bins that
## have a value stays empty. The same rule fills the expected value of the profile and the O/E of an integration that
## sits in an empty bin (02_response_vs_contact.R).
gap_fill <- function(x, position) {
  have <- which(is.finite(x) & x > 0)
  if (length(have) < 2) return(rep(NA_real_, length(x)))
  filled <- exp(suppressWarnings(approx(position[have], log(x[have]), xout = position, rule = 1)$y))
  ifelse(is.finite(x) & x > 0, x, filled)
}

## ---- derived quantities ------------------------------------------------------------------------------------------
## The differential 4C of two maps: the expected contact of map A (the reference) times the ratio of the two O/E values,
## so that it reads in contact units and carries the distance decay of the reference map. Both O/E values are measured
## against the map's own expected contact: the two maps differ in depth, and a fold change against a common expectation
## would mostly measure how many reads each has.
differential_4c <- function(decay_a, oe_a, oe_b) decay_a * oe_a / oe_b

## Contact probability: a contact divided by the reference map's expected contact at `reference_bp` from the viewpoint, so
## that value is 1 at that distance and everything else is relative to it. It is a relative measure, not an absolute
## probability. Values above 1 are set to 1 where `cap` is true (the scatter plots, not the tracks).
contact_probability <- function(x, decay_at_reference, cap = TRUE) {
  p <- x / decay_at_reference
  if (cap) pmin(1, p) else p
}

## ---- statistics --------------------------------------------------------------------------------------------------
## Spearman's rho, and the rank-based partial correlation of x and y given z: the Pearson correlation of the ranks, with the
## correlation of each with the ranks of z taken out. Ties get their mean rank. This is the formula of the tool that drew
## the figure, which is a partial Spearman correlation and not a correlation of residuals.
spearman_rho <- function(x, y) cor(rank(x), rank(y))
rank_partial <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z)
  rxy <- cor(rx, ry); rxz <- cor(rx, rz); ryz <- cor(ry, rz)
  (rxy - rxz * ryz) / sqrt((1 - rxz^2) * (1 - ryz^2))
}

## One panel of Figure 4: a contact quantity x against the response (or a mark) y over the integrations of d, keeping those with a
## finite x > 0 and a finite y, as the figure tool filters them (x is on a log axis). rho_given_distance takes the distance to the
## viewpoint (d$distance, in bp) out of both. Integrations are not independent (neighbors share a bin, and 37 positions occur in two
## pools), so no p-value is given: with 217 bins for 416 integrations it would be overstated.
panel_stats <- function(d, panel, x, y, variant = "as drawn") {
  ok <- is.finite(x) & x > 0 & is.finite(y)
  data.frame(panel = panel, variant = variant, n = sum(ok), rho = spearman_rho(x[ok], y[ok]),
             rho_given_distance = rank_partial(x[ok], y[ok], d$distance[ok]), stringsAsFactors = FALSE)
}
