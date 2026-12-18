## Each surrogate bin's density integrates to one over p, with and without folds, and sffdr(folds = ) says that it
## does not use the monotone options

test_that("the grid weights integrate a curve over p", {
  s_p <- seq(qnorm(1e-8), qnorm(1 - 1e-4), length.out = 600L)
  w <- sffdr:::.grid_mass(s_p)
  expect_equal(sum(w), 1)
  expect_true(all(w > 0))
  expect_equal(sum(w * 2 * (1 - pnorm(s_p))), 1, tolerance = 1e-3)     # the density 2 (1 - p)
})

test_that("the bins' curves are divided by their area before the running minimum", {
  set.seed(11)
  n <- 24000L; p <- runif(n); p[1:600] <- rbeta(600, .2, 4); z <- runif(n); z[1:600] <- rbeta(600, .5, 5)
  f <- sffdr:::.fit_surface(p, rep(.95, n), z)
  cur <- sffdr:::.bin_curves(f, p_min = min(p))
  w <- sffdr:::.grid_mass(cur$s_p)
  expect_true(all(is.finite(cur$area)) && all(cur$area > 0))
  expect_true(all(drop(crossprod(w, cur$fx)) <= 1 + 1e-8))             # the running minimum can only lower a unit-area curve
  nd <- data.frame(V1 = rep(qnorm(as.numeric(tapply(f$z, f$groups, mean))), each = length(cur$s_p)), V2 = rep(cur$s_p, times = length(cur$ids)))
  raw <- matrix(predict(f$lfit, newdata = nd, log = FALSE) / (dnorm(nd$V1) * dnorm(nd$V2)), nrow = length(cur$s_p))
  expect_equal(drop(crossprod(w, sweep(raw, 2, cur$area, "/"))), rep(1, length(cur$ids)))
  expect_equal(cur$fx, apply(sweep(raw, 2, cur$area, "/"), 2, cummin))
  expect_equal(sffdr:::.bin_areas(f$lfit, f$z, f$groups, p_min = min(p))[cur$ids], cur$area)
})

test_that("sffdr() without folds divides each SNP's density by its bin's area", {
  set.seed(12)
  n <- 12000L; p <- runif(n); p[1:300] <- rbeta(300, .2, 4); f0 <- runif(n, .8, 1); f0[1:300] <- runif(300, .3, .8)
  s <- sffdr(p, f0, monotone = FALSE, keep_fit = TRUE, verbose = FALSE)
  fit <- s$fit; a <- qnorm(pmin(fit$z, 1 - 1e-4)); b <- qnorm(pmin(p, 1 - 1e-4))
  raw <- predict(fit$lfit, newdata = data.frame(V1 = a, V2 = b), log = FALSE) / (dnorm(a) * dnorm(b))
  area <- sffdr:::.bin_areas(fit$lfit, fit$z, fit$groups, p_min = min(p))
  expect_equal(s$fx, raw / area[fit$groups], tolerance = 1e-6)
  expect_equal(s$flfdr, pmin(f0 / s$fx, 1))
})

test_that("with folds the monotone options are not used, and sffdr() says so", {
  set.seed(13)
  n <- 12000L; p <- runif(n); p[1:300] <- rbeta(300, .2, 4); f0 <- runif(n, .8, 1); f0[1:300] <- runif(300, .3, .8)
  chr <- rep(1:4, length.out = n)
  a <- sffdr(p, f0, folds = chr, verbose = FALSE)
  expect_warning(b <- sffdr(p, f0, folds = chr, monotone_method = "pava", verbose = FALSE), "running minimum")
  expect_warning(d <- sffdr(p, f0, folds = chr, monotone = FALSE, verbose = FALSE), "running minimum")
  expect_identical(b$fpvalues, a$fpvalues)
  expect_identical(d$fpvalues, a$fpvalues)
  m <- sffdr(p, f0, verbose = FALSE)                                   # without folds the options act
  v <- sffdr(p, f0, monotone_method = "pava", verbose = FALSE)
  u <- sffdr(p, f0, monotone = FALSE, verbose = FALSE)
  expect_false(isTRUE(all.equal(m$flfdr, v$flfdr)))
  expect_false(isTRUE(all.equal(m$flfdr, u$flfdr)))
})
