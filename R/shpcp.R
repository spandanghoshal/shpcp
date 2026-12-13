# shpcp: Change-Point Detection with the Shortest Hamiltonian Path
# Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
# All rights reserved. Use is subject to the academic use licence in the file LICENSE;
# copying, redistribution or modification requires the authors' written permission.

#' Change-point detection with the shortest Hamiltonian path
#'
#' Detects and locates changes in the distribution of a sequence of observations, in any
#' dimension, with the shortest-Hamiltonian-path (SHP) scan of Ghoshal, Dawn, Roy and Ghosh.
#' The observations are joined by a Kruskal-type shortest Hamiltonian path built from their
#' pairwise distances alone, and a change shows up as a split of the sequence that the path
#' rarely crosses. The null distribution of the test statistic depends only on the sample
#' size, so p-values are exact for independent and identically distributed data and need no
#' permutation of your data.
#'
#' @param x The data. One of: a numeric matrix or data frame with one row per time point;
#'   a numeric vector (a univariate series); a `dist` object; or an n x n distance matrix.
#'   A square, symmetric, non-negative matrix with zero diagonal is taken to be a distance
#'   matrix (see `x_type`).
#' @param method What to look for.
#'   * `"auto"` (default): test for a change with the exact single change-point test. If it
#'     rejects, run wild binary segmentation as well, and report its change-points if it
#'     finds two or more; otherwise report the single change-point with its confidence set.
#'   * `"single"`: one change-point, exact p-value and exact confidence set.
#'   * `"wbs"`: several change-points by wild binary segmentation.
#'   * `"binseg"`: several change-points by binary segmentation.
#' @param distance How to measure the distance between two observations. The usage line
#'   lists the built-in names; if you give none, `"euclidean"` is used. Each element can be
#'   * `"euclidean"` (default), `"manhattan"`, `"maximum"`, `"cosine"`;
#'   * `"exp"`: the bounded dissimilarity \eqn{d^{-1}\sum_q \{1-\exp(-|x_q-y_q|)\}} of the
#'     paper, good for changes in the marginal distributions and for heavy tails;
#'   * `"madd"`, `"madd_exp"`: the mean absolute difference of distances (MADD) built on the
#'     Euclidean or the `"exp"` distance;
#'   * `list(psi = , omega = )`: the generalized dissimilarity
#'     \eqn{\omega(d^{-1}\sum_q \psi(|x_q-y_q|))} of the paper. `psi` is `"exp"`, `"abs"`,
#'     `"square"` (computed in C++) or a vectorised function; `omega` is an increasing function
#'     (default the identity). Example: `list(psi = "square", omega = sqrt)` is the scaled
#'     Euclidean distance;
#'   * your own function that takes the n x d data matrix and returns an n x n distance
#'     matrix or a `dist` object.
#'   Give several, e.g. `c("euclidean", "manhattan", "exp")` or a list mixing the forms above,
#'   to use all of them: the p-values are then combined by the Bonferroni rule, which keeps
#'   the test exact. Ignored when `x` is already a distance matrix: then any dissimilarity you
#'   computed yourself is used as it is, and the theory holds whatever it is, as long as it
#'   was computed from the observations alone (not from their time order).
#' @param alpha Significance level (default 0.05). The confidence set has level `1 - alpha`.
#' @param delta Trimming: only the splits \eqn{t} with \eqn{n\delta < t < n - n\delta} are
#'   searched (default 0.1, as recommended in the paper).
#' @param gap For serially dependent data: the gap \eqn{L} of the interlaced scan. With
#'   `gap = L > 1` every \eqn{L}-th observation is scanned separately and the smallest of the
#'   \eqn{L} p-values is compared with `alpha / L`. Default 1 (independent data). Only for a
#'   single change-point.
#' @param conf_set Compute the confidence set for a single change-point? (default `TRUE`)
#' @param n_windows Number of windows for wild binary segmentation, including the whole
#'   sample (default 100).
#' @param min_window Shortest window (for `"wbs"`) or segment (for `"binseg"`) that is
#'   tested. Default `max(20, ceiling(2 * sqrt(n)))`.
#' @param B Number of random permutations used to tabulate the exact null distribution
#'   (default 9999). These permute the integers 1, ..., n, not your data, and the table is
#'   computed once per sample size and reused.
#' @param x_type `"auto"` (default), `"data"` or `"distance"`: how to read a square `x`.
#' @param seed Seed for the random parts that do not touch the data (the random relabelling
#'   before the path is built, the windows of wild binary segmentation, the shuffles of the
#'   confidence set). Results are reproducible with the default; your own random-number
#'   stream is left unchanged. `NULL` uses the current random-number state.
#'
#' @details
#' **What is exact.**
#' * The single change-point test (`method = "single"`, and the first step of `"auto"` and
#'   `"binseg"`): exact level for every n and d when the observations are independent and
#'   identically distributed under the null hypothesis. With several distances the Bonferroni
#'   combination is exact but conservative.
#' * The confidence set: contains the true change-point with probability at least
#'   `1 - alpha` when there is exactly one change-point, the observations are independent and
#'   the change-point is inside the trimmed range. It is not reported for several
#'   change-points.
#' * Wild binary segmentation: the windows are drawn independently of the data and each is
#'   tested at level `alpha / M` with its exact p-value. So, with probability at least
#'   `1 - alpha`, no change-point is reported when there is none and every reported window
#'   contains at least one change-point (the paper's section on several change-points). The estimated positions are
#'   consistent, but their individual p-values are not.
#' * Binary segmentation: only the first test is exact; the later tests are run on segments
#'   chosen from the data, so their p-values are approximate.
#' * Under `"auto"`, nothing is reported unless the exact single test rejects, so the chance
#'   of a false detection when there is no change is at most `alpha`.
#'
#' **Serial dependence.** The exact null law needs exchangeable observations. Under serial
#' dependence the path tends to join observations that are close in time and the test
#' becomes liberal. `shpcp()` counts the path edges that join neighbours in time and warns
#' when there are too many; then use `gap = 2`, `4` or `8` (the interlaced scan, which has
#' level at most `alpha` plus a total-variation term, exactly `alpha` for m-dependent data
#' with `gap > m`).
#'
#' **Which distances can I use?** Any dissimilarity: it must be symmetric, non-negative and
#' zero on the diagonal, but it need not be a metric (no triangle inequality is needed), it
#' may have ties (the observations are relabelled at random before the path is built), and
#' the observations may be of any kind (vectors, curves, texts, networks, ...) as long as you
#' can give their n x n distance matrix. The exact null law and the exact confidence set hold
#' for every such choice; the distance only affects the power. The one requirement is that the
#' distances are computed from the observations alone, not from their positions in time.
#'
#' **The path is built from the unordered observations only.** The time order is used only
#' when the path is read off, never to build it. This is what makes the null law free of the
#' data.
#'
#' **Convention.** A change-point \eqn{\tau} is the last observation before the change: the
#' segments are \eqn{1,\ldots,\tau} and \eqn{\tau+1,\ldots,n}.
#'
#' @return An object of class `"shpcp"`, a list with
#'   \item{change_points}{the estimated change-points (integer, possibly empty)}
#'   \item{p_value}{p-value for "no change at all"}
#'   \item{statistic}{the test statistic \eqn{T = \min_t Z_n(t)} of the single test}
#'   \item{conf_set}{the confidence set for a single change-point, or `NULL`}
#'   \item{scan}{data frame with the split `t`, the standardised run count `Z` and the
#'     purity for the whole sample}
#'   \item{method}{the procedure that produced `change_points`}
#'   \item{details}{tables: per distance, the windows of wild binary segmentation, the
#'     tests of binary segmentation, the subsequences of the interlaced scan}
#'   \item{dependence}{the serial-dependence check}
#'   and the settings used. Use `print()`, `summary()` and `plot()` on it.
#'
#' @references Ghoshal, S., Dawn, T., Roy, A. and Ghosh, A. K. (2026). Change-point
#'   detection with the shortest Hamiltonian path: exact inference and optimal localisation
#'   in any dimension. arXiv preprint.
#'
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(40 * 100), 40), matrix(rnorm(40 * 100, sd = 1.5), 40))
#' fit <- shpcp(x)
#' fit
#' plot(fit)
#'
#' # several distances, combined exactly
#' shpcp(x, distance = c("euclidean", "manhattan", "exp"))
#'
#' # several change-points
#' y <- rbind(matrix(rnorm(60 * 20), 60), matrix(rnorm(60 * 20, 1), 60),
#'            matrix(rnorm(60 * 20), 60))
#' shpcp(y, method = "wbs")
#'
#' # a generalized distance, or a distance matrix you computed yourself
#' shpcp(x, distance = list(psi = "abs", omega = sqrt))
#' shpcp(dist(x, "canberra"))
#' @export
shpcp <- function(x, method = c("auto", "single", "wbs", "binseg"),
                  distance = c("euclidean", "manhattan", "maximum", "exp", "cosine", "madd", "madd_exp"),
                  alpha = 0.05, delta = 0.1, gap = 1L, conf_set = TRUE, n_windows = 100L,
                  min_window = NULL, B = 9999L, x_type = c("auto", "data", "distance"), seed = 1L) {
  cl <- match.call()
  method <- match.arg(method); x_type <- match.arg(x_type)
  .stopif <- function(cond, msg) if (cond) stop(msg, call. = FALSE)
  .stopif(!is.numeric(alpha) || length(alpha) != 1L || !(alpha > 0 && alpha < 1), "`alpha` must be a number between 0 and 1.")
  .stopif(!is.numeric(delta) || length(delta) != 1L || !(delta > 0 && delta < 0.5), "`delta` must be a number between 0 and 0.5.")
  .stopif(!is.numeric(gap) || length(gap) != 1L || gap < 1 || gap != round(gap), "`gap` must be a positive whole number.")
  .stopif(!is.numeric(B) || length(B) != 1L || B < 99, "`B` must be at least 99.")
  .stopif(!is.numeric(n_windows) || length(n_windows) != 1L || n_windows < 1, "`n_windows` must be a positive number.")
  .stopif(!is.logical(conf_set) || length(conf_set) != 1L || is.na(conf_set), "`conf_set` must be TRUE or FALSE.")
  .stopif(!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L), "`seed` must be a single number or NULL.")
  gap <- as.integer(gap); B <- as.integer(B); n_windows <- as.integer(n_windows)
  if (!is.null(seed)) seed <- as.integer(seed)
  if (gap > 1L) {
    .stopif(method %in% c("wbs", "binseg"), "The interlaced scan (gap > 1) is available for a single change-point only.")
    method_req <- method; method <- "single"
  } else method_req <- method

  distance_given <- !missing(distance)
  if (!distance_given) distance <- "euclidean"          # as match.arg: the first choice is the default
  inp <- .prepare_input(x, distance, x_type, distance_given = distance_given)
  n <- inp$n
  if (is.null(min_window)) min_window <- max(20L, as.integer(ceiling(2 * sqrt(n))))
  .stopif(!is.numeric(min_window) || length(min_window) != 1L || min_window < 10, "`min_window` must be at least 10.")
  min_window <- as.integer(min_window)

  # The single exact test on the whole sample (all methods report it as the global test,
  # except wbs, whose global p-value is the Bonferroni one over its windows).
  sg <- if (method != "wbs") .single(inp, alpha, delta, gap, conf_set, B, 999L, seed) else NULL
  used <- method; mult <- NULL; cps <- integer(0); pv <- NA_real_; cs <- NULL

  if (method == "single") {
    cps <- sg$change_points; pv <- sg$p_value; cs <- sg$conf_set
  } else if (method == "binseg") {
    mult <- .binseg(inp, alpha, delta, min_window, B, seed)
    cps <- mult$change_points; pv <- mult$p_value
  } else if (method == "wbs") {
    mult <- .wbs(inp, alpha, delta, n_windows, min_window, B, seed)
    cps <- mult$change_points; pv <- mult$p_value
  } else {                                              # auto
    pv <- sg$p_value; used <- "single"
    if (sg$reject) {
      cps <- sg$change_points; cs <- sg$conf_set
      if (n >= 2L * min_window) {
        mult <- .wbs(inp, alpha, delta, n_windows, min_window, B, seed)
        if (length(mult$change_points) >= 2L) { cps <- mult$change_points; cs <- NULL; used <- "wbs" }
      }
    }
  }

  # whole-sample scan, for printing and plotting (distance with the smallest p-value)
  full <- if (!is.null(sg) && gap == 1L) sg$best else {
    j <- if (!is.null(sg)) sg$best_distance else names(inp$D)[1]
    .scan_D(inp$D[[j]], delta, B, alpha, seed)
  }
  if (is.null(sg)) sg <- list(statistic = full$statistic, tau_hat = full$tau, best_distance = names(inp$D)[1],
                              per_distance = NULL)

  # serial-dependence check on the path(s) actually scanned
  dep <- NULL
  if (gap == 1L) {
    dep <- .dependence_check(full$path, cps, 1999L, seed)
  } else {
    D1 <- inp$D[[sg$best_distance]]
    sub <- lapply(seq_len(gap), function(o) {
      idx <- seq.int(o, n, by = gap)
      r <- .scan_D(D1[idx, idx, drop = FALSE], delta, B, alpha, seed)
      .dependence_check(r$path, if (length(cps)) r$tau else integer(0), 1999L, seed)
    })
    pd <- vapply(sub, `[[`, 0, "p_value")
    dep <- list(adjacent = sum(vapply(sub, `[[`, 0, "adjacent")), expected = sum(vapply(sub, `[[`, 0, "expected")),
                p_value = min(1, gap * min(pd)))
  }
  if (dep$p_value < 0.005)
    warning(sprintf(paste0("The path joins %d pairs of observations that are next to each other in time ",
                           "(about %.1f expected for independent data; p = %.3g). This suggests serial dependence, ",
                           "under which the p-values are not exact. Try gap = %d (the interlaced scan)."),
                    dep$adjacent, dep$expected, dep$p_value, if (gap == 1L) 2L else 2L * gap), call. = FALSE)

  data_summary <- NULL
  data_summary <- tryCatch({
    if (!is.null(inp$X)) {
      if (ncol(inp$X) == 1L) as.numeric(inp$X) else as.numeric(stats::prcomp(inp$X)$x[, 1])
    } else if (n <= 1500L) as.numeric(stats::cmdscale(inp$D[[1]], k = 1)) else NULL
  }, error = function(e) NULL)

  structure(list(
    change_points = as.integer(cps), p_value = pv, statistic = sg$statistic, conf_set = cs,
    tau_hat = sg$tau_hat,
    scan = data.frame(t = full$tv, Z = full$Z, purity = full$purity_scan),
    cutoff = full$cutoff,
    p_floor = if (used == "wbs") NA_real_ else length(inp$D) * max(1L, gap) / (B + 1),
    method = used, method_requested = method_req, single_p_value = if (method != "wbs") sg$p_value else NA_real_,
    details = list(per_distance = sg$per_distance, wbs = if (!is.null(mult) && !is.null(mult$windows)) mult else NULL,
                   binseg = if (!is.null(mult) && !is.null(mult$tests)) mult$tests else NULL,
                   interlaced = if (gap > 1L) sg$best$sub else NULL,
                   tau_max = if (gap > 1L) sg$best$tau_max else NULL),
    dependence = dep, distance = names(inp$D), best_distance = sg$best_distance,
    n = n, d = inp$d, input = inp$type, alpha = alpha, delta = delta, gap = gap, B = B,
    min_window = min_window, n_windows = n_windows, data_summary = data_summary, call = cl),
    class = "shpcp")
}

#' The shortest Hamiltonian path of a data set
#'
#' Returns the order in which the Kruskal-type shortest Hamiltonian path visits the
#' observations. This is the path `shpcp()` scans.
#'
#' @inheritParams shpcp
#' @param distance One distance, as in [shpcp()] (default `"euclidean"`).
#' @return An integer vector of length n: the observation (time) indices in path order.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(20 * 3), 20)
#' shp_path(x)
#' @export
shp_path <- function(x, distance = c("euclidean", "manhattan", "maximum", "exp", "cosine", "madd", "madd_exp"), x_type = c("auto", "data", "distance"), seed = 1L) {
  x_type <- match.arg(x_type)
  given <- !missing(distance)
  if (!given) distance <- "euclidean"
  if (!is.function(distance) && !(is.list(distance) && !is.null(distance$psi)) && length(distance) != 1L)
    stop("Give one distance.", call. = FALSE)
  inp <- .prepare_input(x, distance, x_type, distance_given = given)
  .shp_path(inp$D[[1]], seed)
}
