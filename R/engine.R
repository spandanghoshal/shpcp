# shpcp: Change-Point Detection with the Shortest Hamiltonian Path
# Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
# All rights reserved. Use is subject to the academic use licence in the file LICENSE;
# copying, redistribution or modification requires the authors' written permission.

# The SHP scan and its procedures ------------------------------------------------------------
#
# Notation follows the paper. For a split t, C(t) = number of path edges crossing t,
# e(t) = 2 t (n - t) / n, Z(t) = (C(t) - e(t)) / sqrt(e(t)(e(t) - 1)/(n - 1)), the test
# statistic is T = min_t Z(t) over the trimmed splits and the estimate is the smallest
# minimiser. Small T is evidence of a change.

.cache <- new.env(parent = emptyenv())
.sd <- function(seed, k) if (is.null(seed)) NULL else seed + k

# Trimmed set of splits T_delta = {t : n delta < t < n - n delta} of the paper (and t in
# 2..n-2). The code behind the paper's simulation tables (SHP_ORGANIZED) used
# floor(n delta) <= t <= n - floor(n delta), which adds the two end splits when n delta is a
# whole number; options(shpcp.splits = "legacy") reproduces that rule exactly.
.splits <- function(n, delta) {
  if (identical(getOption("shpcp.splits"), "legacy")) {
    t1 <- max(floor(n * delta), 2L); t2 <- min(n - floor(n * delta), n - 2L)
  } else {
    t1 <- max(floor(n * delta + 1e-9) + 1L, 2L); t2 <- min(ceiling(n - n * delta - 1e-9) - 1L, n - 2L)
  }
  if (t1 > t2) stop(sprintf("Too few observations (%d) for the trimming delta = %g.", n, delta), call. = FALSE)
  as.integer(t1:t2)
}

# Kruskal-type path, built after a random relabelling of the observations so that the rule
# is equivariant even when distances are tied. Returns the time indices in path order.
.shp_path <- function(D, seed) {
  n <- nrow(D)
  perm <- .with_seed(seed, sample.int(n))
  Dp <- D[perm, perm]
  lt <- lower.tri(Dp)
  o  <- order(Dp[lt])
  V1 <- col(Dp)[lt][o]
  V2 <- row(Dp)[lt][o]
  L  <- KASHP1(V1, V2, n)
  ind <- L[[1]]; p1 <- L[[2]]; p2 <- L[[3]]
  E1 <- V1[ind]; E2 <- V2[ind]
  H1 <- c(E1, p1, E2, p2); H2 <- c(E2, p2, E1, p1)
  G  <- H2[order(H1)]
  SHP <- integer(n); SHP[1] <- p1; SHP[n] <- p2
  perm[as.integer(KASHP2(as.integer(G), as.integer(SHP), n))]
}

.zscan <- function(path, tv) {
  n <- length(path); C <- shp_crossings_cpp(as.integer(path))[tv]
  e <- 2 * tv * (n - tv) / n
  list(Z = (C - e) / sqrt(e * (e - 1) / (n - 1)), purity = 1 - C / e, C = C)
}

# Exact null law of T for sample size n (B draws from random permutations), cached.
# A fixed internal seed makes every p-value reproducible from one session to the next.
.null_table <- function(n, tv, B) {
  key <- paste(n, tv[1], tv[length(tv)], B, sep = "|")
  if (!is.null(.cache[[key]])) return(.cache[[key]])
  nul <- sort(.with_seed(7919L * n + 17L, shp_null_cpp(as.integer(n), tv, as.integer(B))))
  assign(key, nul, envir = .cache)
  nul
}
.pval <- function(Tobs, nul) (1 + findInterval(Tobs + 1e-9, nul)) / (length(nul) + 1)
.cutoff <- function(nul, alpha) {
  cnt <- findInterval(nul + 1e-9, nul)
  ok <- (1 + cnt) / (length(nul) + 1) <= alpha
  if (any(ok)) max(nul[ok]) else -Inf
}

# One scan on one distance matrix.
.scan_D <- function(D, delta, B, alpha, seed) {
  n <- nrow(D); tv <- .splits(n, delta)
  path <- .shp_path(D, seed)
  z <- .zscan(path, tv)
  k <- which.min(z$Z)
  nul <- .null_table(n, tv, B)
  list(tau = tv[k], statistic = z$Z[k], p_value = .pval(z$Z[k], nul), purity = z$purity[k],
       cutoff = .cutoff(nul, alpha), path = path, tv = tv, Z = z$Z, purity_scan = z$purity, n = n)
}

# Interlaced scan (gap L): every L-th observation, own path, minimum rule; estimate = median
# (rounded down) of the subsequence estimates, also the maximum.
.interlaced_D <- function(D, L, delta, B, alpha, seed) {
  n <- nrow(D)
  sub <- lapply(seq_len(L), function(o) {
    idx <- seq.int(o, n, by = L)
    if (length(idx) < 10L) stop(sprintf("gap = %d leaves fewer than 10 observations in a subsequence.", L), call. = FALSE)
    r <- .scan_D(D[idx, idx, drop = FALSE], delta, B, alpha / L, seed)
    r$time <- idx[r$tau]; r$idx <- idx; r
  })
  p <- vapply(sub, `[[`, 0, "p_value"); tt <- vapply(sub, `[[`, 0L, "time")
  best <- sub[[which.min(p)]]
  list(tau = as.integer(floor(stats::median(tt))), tau_max = max(tt), statistic = best$statistic,
       p_value = min(1, L * min(p)), sub = data.frame(offset = seq_len(L), length = vapply(sub, `[[`, 0L, "n"),
       change_point = tt, p_value = p), path = NULL, n = n)
}

# Confidence set of the paper: shuffle within the two sides of t with the path fixed.
.conf_set <- function(path, tv, level_alpha, B, seed) {
  p <- .with_seed(.sd(seed, 1L), shp_confset_cpp(as.integer(path), tv, as.integer(B)))
  tv[p > level_alpha]
}

# Single change-point, any number of distances (Bonferroni over distances).
.single <- function(inp, alpha, delta, gap, conf_set, B, B_conf, seed) {
  k <- length(inp$D)
  res <- lapply(inp$D, function(D)
    if (gap == 1L) .scan_D(D, delta, B, alpha / k, seed) else .interlaced_D(D, gap, delta, B, alpha / k, seed))
  pj <- vapply(res, `[[`, 0, "p_value")
  j <- which.min(pj); best <- res[[j]]
  p <- min(1, k * pj[j])
  reject <- p <= alpha
  cs <- NULL
  if (reject && conf_set && gap == 1L) cs <- .conf_set(best$path, best$tv, alpha / k, B_conf, seed)
  per_dist <- data.frame(distance = names(inp$D), change_point = vapply(res, `[[`, 0L, "tau"),
                         statistic = vapply(res, `[[`, 0, "statistic"), p_value = pj, row.names = NULL)
  list(reject = reject, change_points = if (reject) best$tau else integer(0), p_value = p,
       statistic = best$statistic, tau_hat = best$tau, best = best, best_distance = names(inp$D)[j],
       conf_set = cs, per_distance = per_dist)
}

# Scan of one window/segment (s, e] over all distances; Bonferroni over distances.
.scan_window <- function(inp, s, e, delta, B, seed) {
  idx <- (s + 1L):e; k <- length(inp$D)
  r <- lapply(inp$D, function(D) .scan_D(D[idx, idx, drop = FALSE], delta, B, 0.05, seed))
  pj <- vapply(r, `[[`, 0, "p_value"); j <- which.min(pj)
  list(cp = s + r[[j]]$tau, p_value = min(1, k * pj[j]), statistic = r[[j]]$statistic,
       distance = names(inp$D)[j])
}

# Wild binary segmentation as in the paper: M windows drawn independently of the data,
# each tested with its exact p-value at level alpha / M; Detect(u, v) keeps the shortest
# significant window inside (u, v] and recurses on (u, s] and (e, v].
.wbs <- function(inp, alpha, delta, n_windows, min_window, B, seed) {
  n <- inp$n; k <- length(inp$D)
  if (n < min_window) stop(sprintf("n = %d is smaller than min_window = %d.", n, min_window), call. = FALSE)
  W <- .with_seed(.sd(seed, 2L), {
    w <- list(c(0L, n)); tries <- 0L
    while (length(w) < n_windows && tries < 1000L * n_windows) {
      tries <- tries + 1L
      se <- sort(sample.int(n + 1L, 2L) - 1L)
      if (se[2] - se[1] >= min_window) w[[length(w) + 1L]] <- as.integer(se)
    }
    unique(w)
  })
  M <- length(W)
  B_w <- max(B, ceiling(10 * k * M / alpha) - 1L)
  res <- do.call(rbind, lapply(W, function(w) {
    r <- .scan_window(inp, w[1], w[2], delta, B_w, seed)
    data.frame(start = w[1] + 1L, end = w[2], change_point = r$cp, statistic = r$statistic,
               p_value = r$p_value, distance = r$distance)
  }))
  res$adj_p_value <- pmin(1, M * res$p_value)
  sig <- res[res$adj_p_value <= alpha, , drop = FALSE]
  found <- list()
  detect <- function(u, v) {
    cand <- sig[sig$start - 1L >= u & sig$end <= v, , drop = FALSE]
    if (!nrow(cand)) return(invisible())
    cand <- cand[order(cand$end - cand$start, cand$p_value, cand$start), , drop = FALSE][1, ]
    found[[length(found) + 1L]] <<- cand
    detect(u, cand$start - 1L); detect(cand$end, v)
  }
  detect(0L, n)
  det <- if (length(found)) do.call(rbind, found) else res[0, ]
  det <- det[order(det$change_point), , drop = FALSE]; rownames(det) <- NULL
  list(change_points = as.integer(det$change_point), detections = det, windows = res, M = M,
       p_value = min(res$adj_p_value), min_window = min_window, B_window = B_w)
}

# Binary segmentation: exact test on the whole sample; the tests on later segments are
# conditional on earlier, data-driven splits and are not exact. A segment is tested if it has
# at least min_window points, and a split is kept only if both sides have at least
# min_window / 2 points (as in SHP_ORGANIZED's binary_segmentation()).
.binseg <- function(inp, alpha, delta, min_window, B, seed) {
  n <- inp$n; out <- list()
  rec <- function(s, e) {
    if (e - s < min_window) return(invisible())
    r <- .scan_window(inp, s, e, delta, B, seed)
    keep <- r$p_value <= alpha && min(r$cp - s, e - r$cp) >= min_window %/% 2L
    out[[length(out) + 1L]] <<- data.frame(start = s + 1L, end = e, change_point = r$cp, statistic = r$statistic,
                                           p_value = r$p_value, distance = r$distance, accepted = keep)
    if (keep) { rec(s, r$cp); rec(r$cp, e) }
  }
  rec(0L, n)
  tests <- do.call(rbind, out)
  cps <- sort(as.integer(tests$change_point[tests$accepted]))
  list(change_points = cps, tests = tests, p_value = tests$p_value[1], min_window = min_window)
}

# Serial-dependence check: number of path edges joining observations adjacent in time,
# against its law when the time indices are shuffled within the estimated segments.
.dependence_check <- function(path, cps, B, seed) {
  n <- length(path)
  obs <- sum(abs(diff(path)) == 1L)
  ends <- as.integer(sort(unique(c(cps[cps > 0 & cps < n], n))))
  nul <- .with_seed(.sd(seed, 3L), shp_adjacent_null_cpp(as.integer(path), ends, as.integer(B)))
  list(adjacent = obs, expected = mean(nul), p_value = (1 + sum(nul >= obs)) / (B + 1))
}
