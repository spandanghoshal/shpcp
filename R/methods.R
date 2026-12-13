# shpcp: Change-Point Detection with the Shortest Hamiltonian Path
# Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
# All rights reserved. Use is subject to the academic use licence in the file LICENSE;
# copying, redistribution or modification requires the authors' written permission.

# print, summary and plot methods ------------------------------------------------------------

.fmt_p <- function(p, floor = NULL) {
  if (is.na(p)) return("NA")
  if (!is.null(floor) && p <= floor * (1 + 1e-8)) return(paste0("<= ", format(signif(floor, 2))))
  format(signif(p, 3), scientific = p < 1e-4)
}

# 3 4 5 9 10 -> "3-5, 9-10"
.ranges <- function(v) {
  if (!length(v)) return("empty")
  v <- sort(unique(v)); br <- c(0L, which(diff(v) != 1L), length(v))
  paste(vapply(seq_len(length(br) - 1L), function(i) {
    a <- v[br[i] + 1L]; b <- v[br[i + 1L]]
    if (a == b) as.character(a) else paste0(a, "-", b)
  }, ""), collapse = ", ")
}

.method_label <- function(x) {
  switch(x$method,
         single = if (x$gap > 1L) sprintf("single change-point, interlaced scan with gap %d", x$gap)
                  else "single change-point scan",
         wbs = sprintf("wild binary segmentation (%d windows, shortest %d; each at level %g/%d)",
                       x$details$wbs$M, x$min_window, x$alpha, x$details$wbs$M),
         binseg = sprintf("binary segmentation (shortest segment %d)", x$min_window))
}

#' @export
print.shpcp <- function(x, ...) {
  cat("SHP change-point analysis\n")
  dat <- if (x$input == "distance") sprintf("%d observations (distance matrix supplied)", x$n)
         else sprintf("%d observations, %d variable%s", x$n, x$d, if (x$d == 1L) "" else "s")
  cat("  Data:      ", dat, "\n", sep = "")
  if (x$input == "data")
    cat("  Distance:  ", paste(x$distance, collapse = ", "),
        if (length(x$distance) > 1L) " (Bonferroni combination)" else "", "\n", sep = "")
  lab <- .method_label(x)
  if (x$method_requested == "auto") lab <- paste0(lab, "  [method = \"auto\"]")
  cat("  Method:    ", lab, "\n\n", sep = "")

  K <- length(x$change_points)
  if (K == 0L) {
    cat(sprintf("  No change-point detected (p-value %s, level %g).\n", .fmt_p(x$p_value, x$p_floor), x$alpha))
  } else if (x$method == "single") {
    cat(sprintf("  Change-point:  %d   (observations 1-%d before, %d-%d after)\n",
                x$change_points, x$change_points, x$change_points + 1L, x$n))
    cat(sprintf("  p-value:       %s   (statistic T = %.3f)\n", .fmt_p(x$p_value, x$p_floor), x$statistic))
    if (x$gap == 1L) {
      pur <- x$scan$purity[x$scan$t == x$change_points]
      if (length(pur)) cat(sprintf("  Purity:        %.2f\n", pur))
    } else cat(sprintf("  Estimate:      median of the %d subsequence estimates (maximum: %d)\n", x$gap, x$details$tau_max))
    if (!is.null(x$conf_set))
      cat(sprintf("  %g%% confidence set: %s  (%d split%s; exact coverage under a single change)\n",
                  100 * (1 - x$alpha), .ranges(x$conf_set), length(x$conf_set), if (length(x$conf_set) == 1L) "" else "s"))
  } else {
    cat(sprintf("  %d change-point%s: %s\n", K, if (K == 1L) "" else "s", paste(x$change_points, collapse = ", ")))
    if (x$method == "wbs") {
      det <- x$details$wbs$detections
      cat("\n"); print(data.frame(change_point = det$change_point, window = paste0(det$start, "-", det$end),
                                  adj_p_value = vapply(det$adj_p_value, .fmt_p, "", floor = x$details$wbs$M / (x$details$wbs$B_window + 1))),
            row.names = FALSE)
      cat(sprintf("\n  With probability at least %g%%, every window listed contains at least one change-point.\n",
                  100 * (1 - x$alpha)))
    } else {
      cat("  (p-values after the first split are approximate: see ?shpcp)\n")
    }
    if (!is.na(x$single_p_value)) cat(sprintf("  Exact test of no change on the whole sample: p-value %s\n", .fmt_p(x$single_p_value, length(x$distance) / (x$B + 1))))
  }
  if (!is.null(x$dependence) && x$dependence$p_value < 0.005)
    cat(sprintf("\n  Warning: signs of serial dependence (p = %s); the p-values may not be exact. Try gap = %d.\n",
                .fmt_p(x$dependence$p_value), if (x$gap == 1L) 2L else 2L * x$gap))
  invisible(x)
}

#' Summary of an SHP change-point analysis
#'
#' Prints the result with the full tables behind it: the result for each distance, the
#' windows of wild binary segmentation, the tests of binary segmentation, the subsequences
#' of the interlaced scan, and the serial-dependence check.
#' @param object An object returned by [shpcp()].
#' @param ... Not used.
#' @return `object`, invisibly.
#' @export
summary.shpcp <- function(object, ...) {
  x <- object
  print(x)
  pd <- x$details$per_distance
  if (!is.null(pd) && nrow(pd) > 1L) {
    cat("\nSingle change-point test for each distance (raw p-values):\n")
    pd$p_value <- vapply(pd$p_value, .fmt_p, ""); print(pd, row.names = FALSE, digits = 4)
  }
  if (!is.null(x$details$interlaced)) {
    cat("\nInterlaced scan, one row per subsequence (minimum rule: smallest p-value vs alpha / gap):\n")
    il <- x$details$interlaced; il$p_value <- vapply(il$p_value, .fmt_p, ""); print(il, row.names = FALSE)
  }
  if (!is.null(x$details$wbs)) {
    w <- x$details$wbs
    cat(sprintf("\nWild binary segmentation: %d windows (whole sample included), shortest %d, %d significant at %g/%d.\n",
                w$M, w$min_window, sum(w$windows$adj_p_value <= x$alpha), x$alpha, w$M))
    if (x$method != "wbs") cat("(Run as the second step of method = \"auto\"; it found fewer than two change-points.)\n")
  }
  if (!is.null(x$details$binseg)) {
    cat("\nBinary segmentation tests (start, end = segment tested):\n")
    bs <- x$details$binseg; bs$p_value <- vapply(bs$p_value, .fmt_p, ""); print(bs, row.names = FALSE, digits = 4)
  }
  if (!is.null(x$dependence))
    cat(sprintf("\nSerial-dependence check: the path joins %d time-adjacent pairs (%.1f expected for independent data), p = %s.\n",
                x$dependence$adjacent, x$dependence$expected, .fmt_p(x$dependence$p_value)))
  cat(sprintf("Null distribution tabulated from %d random permutations of 1..n; trimming delta = %g.\n", x$B, x$delta))
  invisible(object)
}

#' Plot an SHP change-point analysis
#'
#' `type = "scan"` plots the standardised run count \eqn{Z_n(t)} against the split \eqn{t},
#' with the level-`alpha` cut-off (dashed), the estimated change-point(s) and the confidence
#' set (shaded). `type = "data"` plots the series (for d > 1 its first principal component,
#' for a distance matrix its first multidimensional-scaling coordinate) with the estimated
#' change-points.
#' @param x An object returned by [shpcp()].
#' @param type `"auto"` (scan for a single change-point, data for several), `"scan"` or
#'   `"data"`.
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.shpcp <- function(x, type = c("auto", "scan", "data"), ...) {
  type <- match.arg(type)
  if (type == "auto") type <- if (length(x$change_points) > 1L && !is.null(x$data_summary)) "data" else "scan"
  if (type == "data" && is.null(x$data_summary)) type <- "scan"
  cps <- x$change_points
  if (type == "scan") {
    s <- x$scan
    yl <- range(c(s$Z, if (is.finite(x$cutoff)) x$cutoff))
    graphics::plot(s$t, s$Z, type = "l", xlab = "split t", ylab = expression(Z[n](t)), ylim = yl,
                   main = "SHP scan", ...)
    if (length(x$conf_set)) {
      for (r in split(x$conf_set, cumsum(c(1L, diff(x$conf_set) != 1L))))
        graphics::rect(min(r) - 0.5, yl[1] - 1, max(r) + 0.5, yl[2] + 1, col = grDevices::adjustcolor("steelblue", 0.25), border = NA)
      graphics::lines(s$t, s$Z)
    }
    if (is.finite(x$cutoff) && x$gap == 1L) graphics::abline(h = x$cutoff, lty = 2, col = "firebrick")
    if (length(cps)) graphics::abline(v = cps, col = "steelblue", lwd = 2)
  } else {
    y <- x$data_summary
    ylab <- if (x$input == "distance") "first MDS coordinate" else if (x$d == 1L) "x" else "first principal component"
    graphics::plot(seq_along(y), y, type = "l", xlab = "time", ylab = ylab, main = "Data and estimated change-points", ...)
    if (length(cps)) graphics::abline(v = cps + 0.5, col = "steelblue", lwd = 2)
  }
  invisible(x)
}
