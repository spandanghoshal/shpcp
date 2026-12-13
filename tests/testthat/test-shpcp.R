two_sample <- function(n1 = 30, n2 = 30, d = 50, sd2 = 1.6, seed = 1) {
  set.seed(seed)
  rbind(matrix(rnorm(n1 * d), n1), matrix(rnorm(n2 * d, sd = sd2), n2))
}

test_that("a clear change is found, with a confidence set that contains it", {
  x <- two_sample()
  f <- shpcp(x, method = "single", B = 999)
  expect_s3_class(f, "shpcp")
  expect_equal(f$change_points, 30L)
  expect_lt(f$p_value, 0.01)
  expect_true(30L %in% f$conf_set)
  expect_output(print(f), "Change-point")
  expect_output(summary(f), "Serial-dependence check")
})

test_that("statistic equals the closed form of the paper", {
  x <- two_sample(seed = 2)
  f <- shpcp(x, method = "single", conf_set = FALSE, B = 999)
  p <- shp_path(x); n <- nrow(x); tv <- f$scan$t
  C <- vapply(tv, function(t) sum((pmin(p[-n], p[-1]) <= t) & (pmax(p[-n], p[-1]) > t)), 0)
  R <- C + 1; e <- 2 * tv * (n - tv) / n
  Z <- (R - (1 + e)) / sqrt(e * (e - 1) / (n - 1))
  expect_equal(f$scan$Z, Z, tolerance = 1e-12)
  expect_equal(f$statistic, min(Z))
  expect_equal(f$tau_hat, tv[which.min(Z)])
  expect_equal(tv, 7:53)                       # n delta < t < n - n delta, n = 60
})

test_that("p-values do not depend on the data distribution and are reproducible", {
  set.seed(3)
  a <- shpcp(matrix(rnorm(50 * 5), 50), method = "single", B = 999)
  b <- shpcp(matrix(rnorm(50 * 5), 50), method = "single", B = 999)
  expect_true(a$p_value > 0 && a$p_value <= 1)
  set.seed(3); x <- matrix(rnorm(50 * 5), 50)
  expect_identical(shpcp(x, method = "single", B = 999)$p_value, a$p_value)
})

test_that("the user's random-number stream is not changed", {
  x <- two_sample()
  set.seed(10); u1 <- runif(1)
  set.seed(10); invisible(shpcp(x, B = 999)); u2 <- runif(1)
  expect_identical(u1, u2)
})

test_that("data, dist objects and distance matrices give the same answer", {
  x <- two_sample(seed = 4)
  f1 <- shpcp(x, method = "single", B = 999)
  f2 <- shpcp(dist(x), method = "single", B = 999)
  f3 <- suppressMessages(shpcp(as.matrix(dist(x)), method = "single", B = 999))
  expect_equal(f1$change_points, f2$change_points)
  expect_equal(f1$statistic, f2$statistic)
  expect_equal(f2$statistic, f3$statistic)
  expect_message(shpcp(as.matrix(dist(x)), method = "single", B = 999), "distance matrix")
})

test_that("several distances and custom distances work", {
  x <- two_sample(seed = 5)
  f <- shpcp(x, distance = c("euclidean", "L1", "exp"), method = "single", B = 999)
  expect_equal(nrow(f$details$per_distance), 3L)
  expect_equal(f$p_value, min(1, 3 * min(f$details$per_distance$p_value)))
  g <- shpcp(x, distance = function(X) dist(X, "canberra"), method = "single", B = 999)
  expect_equal(g$distance, "custom")
  h <- shpcp(x, distance = "cosine", method = "single", B = 999)
  expect_s3_class(h, "shpcp")
  expect_error(shpcp(x, distance = "nope"), "Unknown distance")
  # generalized distances and MADD
  X <- x[1:12, 1:4]
  ref <- outer(1:12, 1:12, Vectorize(function(i, j) mean(1 - exp(-abs(X[i, ] - X[j, ])))))
  expect_equal(shpcp:::.dist_exp(X), ref, tolerance = 1e-12)
  g2 <- shpcp:::.dist_general(X, list(psi = "square", omega = sqrt))
  expect_equal(g2, as.matrix(dist(X)) / sqrt(4), tolerance = 1e-12, ignore_attr = TRUE)
  g3 <- shpcp:::.dist_general(X, list(psi = function(u) pmin(u, 1)))
  expect_equal(g3[2, 5], mean(pmin(abs(X[2, ] - X[5, ]), 1)))
  D <- as.matrix(dist(X)); M <- shpcp:::madd_cpp(D)
  expect_equal(M[3, 7], mean(abs(D[3, -c(3, 7)] - D[7, -c(3, 7)])))
  m <- shpcp(x, distance = list("madd", gen = list(psi = "exp", omega = log1p)), method = "single", B = 999)
  expect_equal(m$distance, c("madd", "gen"))
})

test_that("a univariate series works", {
  set.seed(6)
  y <- c(rnorm(40), rnorm(40, 3))
  f <- shpcp(y, method = "single", B = 999)
  expect_equal(f$change_points, 40L)
})

test_that("wild binary segmentation finds several change-points", {
  set.seed(7)
  y <- rbind(matrix(rnorm(50 * 20), 50), matrix(rnorm(50 * 20, 1.2), 50), matrix(rnorm(50 * 20), 50))
  f <- shpcp(y, method = "wbs", B = 999, n_windows = 60)
  expect_equal(length(f$change_points), 2L)
  expect_true(all(abs(f$change_points - c(50, 100)) <= 3))
  a <- shpcp(y, B = 999, n_windows = 60)
  expect_equal(a$method, "wbs")
  z <- rbind(matrix(rnorm(50 * 20), 50), matrix(rnorm(50 * 20, 1.2), 50), matrix(rnorm(50 * 20, 2.4), 50))
  b <- shpcp(z, method = "binseg", B = 999)
  expect_equal(length(b$change_points), 2L)
  expect_true(all(abs(b$change_points - c(50, 100)) <= 3))
})

test_that("no change gives no change-point", {
  set.seed(8)
  f <- shpcp(matrix(rnorm(60 * 10), 60), B = 999)
  expect_length(f$change_points, 0L)
  expect_output(print(f), "No change-point detected")
})

test_that("serial dependence is flagged and the interlaced scan runs", {
  set.seed(9)
  n <- 150; d <- 40; e <- matrix(rnorm(n * d), n); x <- e
  for (t in 2:n) x[t, ] <- 0.8 * x[t - 1, ] + 0.6 * e[t, ]
  expect_warning(shpcp(x, method = "single", B = 999), "serial dependence")
  f <- suppressWarnings(shpcp(x, gap = 8, B = 999))
  expect_equal(nrow(f$details$interlaced), 8L)
  expect_error(shpcp(x, gap = 2, method = "wbs"), "single change-point only")
})

test_that("bad input gives clear errors", {
  expect_error(shpcp(matrix(rnorm(8), 8)), "at least 10")
  expect_error(shpcp(matrix(c(1, NA, rnorm(38)), 20)), "missing")
  expect_error(shpcp(matrix(rnorm(40), 20), alpha = 2), "alpha")
  expect_error(shpcp(letters), "numeric")
})

test_that("plots run", {
  x <- two_sample()
  f <- shpcp(x, B = 999)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(f))
  expect_silent(plot(f, type = "data"))
})
