# shpcp: Change-Point Detection with the Shortest Hamiltonian Path
# Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
# All rights reserved. Use is subject to the academic use licence in the file LICENSE;
# copying, redistribution or modification requires the authors' written permission.

# Input handling and distances ---------------------------------------------------------------

.DIST_NAMES <- c("euclidean", "manhattan", "maximum", "exp", "cosine", "madd", "madd_exp")
.DIST_ALIAS <- c(l2 = "euclidean", l1 = "manhattan", linf = "maximum", sup = "maximum")

# Run `expr` with set.seed(seed) and put the user's random-number state back afterwards.
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) assign(".Random.seed", old, envir = genv)
    else if (exists(".Random.seed", envir = genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
  })
  set.seed(seed)
  expr
}

.looks_like_dist <- function(x) {
  is.matrix(x) && nrow(x) == ncol(x) && nrow(x) > 2L && all(is.finite(x)) &&
    all(diag(x) == 0) && all(x >= 0) && isSymmetric(unname(x), tol = 1e-10)
}

.check_D <- function(D, what = "The distance matrix") {
  if (!is.matrix(D) || nrow(D) != ncol(D)) stop(what, " must be a square matrix.", call. = FALSE)
  if (anyNA(D) || !all(is.finite(D))) stop(what, " contains missing or infinite values.", call. = FALSE)
  if (any(D < 0)) stop(what, " has negative entries.", call. = FALSE)
  if (!isSymmetric(unname(D), tol = 1e-8)) stop(what, " is not symmetric.", call. = FALSE)
  storage.mode(D) <- "double"
  diag(D) <- 0
  unname(D)
}

# D(x, y) = (1/d) sum_q {1 - exp(-|x_q - y_q|)}, the bounded dissimilarity of the paper
# (omega(x) = x, psi(x) = 1 - exp(-x)).
.dist_exp <- function(X) dist_psi_cpp(X, 1L)

# Generalized dissimilarity omega((1/d) sum_q psi(|x_q - y_q|)) of the paper.
# psi: "exp" (1 - exp(-u)), "abs" (u), "square" (u^2) run in C++; or any vectorised function.
.dist_general <- function(X, spec) {
  psi <- spec$psi; omega <- if (is.null(spec$omega)) identity else spec$omega
  if (is.character(psi)) {
    type <- match(psi, c("exp", "abs", "square"))
    if (is.na(type)) stop("psi must be \"exp\", \"abs\", \"square\" or a function.", call. = FALSE)
    D <- dist_psi_cpp(X, type)
  } else if (is.function(psi)) {
    n <- nrow(X); D <- matrix(0, n, n)
    for (i in seq_len(n - 1L)) {
      j <- (i + 1L):n
      adiff <- abs(X[j, , drop = FALSE] - matrix(X[i, ], nrow = length(j), ncol = ncol(X), byrow = TRUE))
      v <- rowMeans(matrix(psi(adiff), nrow = length(j)))
      D[i, j] <- v; D[j, i] <- v
    }
  } else stop("psi must be \"exp\", \"abs\", \"square\" or a function.", call. = FALSE)
  if (!is.function(omega)) stop("omega must be a function.", call. = FALSE)
  D[] <- omega(D); diag(D) <- 0
  .check_D(D, "The generalized distance")
}

.dist_cosine <- function(X) {
  nr <- sqrt(rowSums(X^2))
  if (any(nr == 0)) stop("distance = \"cosine\" needs every observation to be a non-zero vector.", call. = FALSE)
  Xn <- X / nr
  D <- 1 - tcrossprod(Xn)
  D[D < 0] <- 0
  diag(D) <- 0
  D
}

.dist_name <- function(d) {
  key <- tolower(d)
  if (key %in% names(.DIST_ALIAS)) key <- .DIST_ALIAS[[key]]
  hit <- pmatch(key, .DIST_NAMES)
  if (is.na(hit))
    stop(sprintf("Unknown distance \"%s\". Use one of: %s, or a function of the data matrix.",
                 d, paste(.DIST_NAMES, collapse = ", ")), call. = FALSE)
  .DIST_NAMES[hit]
}

.compute_dist <- function(X, d) {
  if (is.list(d)) return(.dist_general(X, d))
  if (is.function(d)) {
    D <- d(X)
    D <- if (inherits(D, "dist")) as.matrix(D) else as.matrix(D)
    if (nrow(D) != nrow(X)) stop("A distance function must return an n x n matrix or a `dist` object.", call. = FALSE)
    return(.check_D(D, "The matrix returned by the distance function"))
  }
  switch(d,
         euclidean = unname(as.matrix(stats::dist(X))),
         manhattan = unname(as.matrix(stats::dist(X, method = "manhattan"))),
         maximum   = unname(as.matrix(stats::dist(X, method = "maximum"))),
         exp       = .dist_exp(X),
         cosine    = .dist_cosine(X),
         madd      = madd_cpp(unname(as.matrix(stats::dist(X)))),
         madd_exp  = madd_cpp(.dist_exp(X)))
}

# Turn x into a list of distance matrices, one per requested distance.
.prepare_input <- function(x, distance, x_type, distance_given) {
  X <- NULL
  if (inherits(x, "dist")) {
    type <- "distance"; D <- as.matrix(x)
  } else {
    if (is.data.frame(x)) {
      if (!all(vapply(x, is.numeric, TRUE))) stop("All columns of the data frame `x` must be numeric.", call. = FALSE)
      x <- as.matrix(x)
    }
    if (is.null(dim(x))) {
      if (!is.numeric(x)) stop("`x` must be numeric.", call. = FALSE)
      x <- matrix(as.numeric(x), ncol = 1L)
    }
    if (!is.matrix(x) || !is.numeric(x))
      stop("`x` must be a numeric matrix or data frame (rows = time points), a numeric vector, ",
           "a distance matrix or a `dist` object.", call. = FALSE)
    if (x_type == "distance") {
      type <- "distance"; D <- x
    } else if (x_type == "auto" && .looks_like_dist(x)) {
      type <- "distance"; D <- x
      message("`x` is a square symmetric matrix with zero diagonal, so it is used as a distance matrix. ",
              "Use x_type = \"data\" to treat its rows as observations.")
    } else type <- "data"
  }

  if (type == "distance") {
    if (distance_given) message("`distance` is ignored because `x` is already a distance matrix.")
    D <- .check_D(D)
    Dl <- list(supplied = D); n <- nrow(D); d <- NA_integer_
  } else {
    if (anyNA(x)) stop("`x` contains missing values. Remove or impute them first.", call. = FALSE)
    if (!all(is.finite(x))) stop("`x` contains infinite values.", call. = FALSE)
    storage.mode(x) <- "double"
    X <- unname(x); n <- nrow(X); d <- ncol(X)
    is_spec <- function(z) is.list(z) && !is.null(z$psi)
    dl <- if (is.function(distance) || is_spec(distance)) list(distance) else as.list(distance)
    if (!length(dl)) stop("`distance` is empty.", call. = FALSE)
    nm <- names(dl); if (is.null(nm)) nm <- rep("", length(dl))
    for (j in seq_along(dl)) {
      if (is.character(dl[[j]])) {
        if (length(dl[[j]]) != 1L) stop("Give each distance as a single name.", call. = FALSE)
        dl[[j]] <- .dist_name(dl[[j]])
        if (!nzchar(nm[j])) nm[j] <- dl[[j]]
      } else if (is.function(dl[[j]])) {
        if (!nzchar(nm[j])) nm[j] <- if (length(dl) == 1L) "custom" else paste0("custom", j)
      } else if (is_spec(dl[[j]])) {
        if (!nzchar(nm[j])) nm[j] <- if (length(dl) == 1L) "generalized" else paste0("generalized", j)
      } else stop("`distance` must be a name, a vector of names, a function, list(psi = , omega = ), ",
                  "or a list of these.", call. = FALSE)
    }
    if (anyDuplicated(nm)) stop("The same distance is given twice.", call. = FALSE)
    Dl <- stats::setNames(lapply(dl, function(dd) .compute_dist(X, dd)), nm)
  }
  if (n < 10L) stop(sprintf("The SHP scan needs at least 10 observations; `x` has %d.", n), call. = FALSE)
  list(D = Dl, n = n, d = d, X = X, type = type)
}
