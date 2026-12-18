test_that("training rank bins and prediction agree, including at GWAS scale", {
  for (n in c(10001L, 180000L, 900000L, 1000000L, 1000001L)) {
    z <- seq_len(n) / n
    B <- as.integer(max(10, min(1000, floor(n / 1000))))
    br <- sffdr:::.surrogate_breaks(z, B)
    train <- cut(z, breaks = B, labels = FALSE)
    assigned <- findInterval(z, br, left.open = TRUE)
    expect_identical(assigned, train)
  }
})

test_that("placement agrees with training on either side and exactly on a cut", {
  n <- 10001L
  B <- 10L
  z <- seq_len(n)/n
  fit <- list(z = z, n_bins = B)
  cur <- list(breaks = sffdr:::.surrogate_breaks(z, B), ids = seq_len(B),
              s_p = c(-4,4), fx = matrix(1,2,B))
  inner <- cur$breaks[2:B]
  new <- c(z, inner, inner - 1e-9, inner + 1e-9)
  out <- sffdr:::.place_on_fit(fit, cur, rep(.5,length(new)), rep(1,length(new)), z_new = new)
  expect_identical(out$grp, cut(new, breaks = B, labels = FALSE))
  expect_identical(out$grp[n + seq_along(inner)], seq_along(inner))
})

test_that("the fitted bin curves pass the training cuts to prediction", {
  set.seed(404)
  n <- 24000L
  f <- sffdr:::.fit_surface(runif(n), rep(1,n), runif(n))
  cur <- sffdr:::.bin_curves(f, p_min = min(f$p), grid_size = 50L)
  out <- sffdr:::.place_on_fit(f, cur, f$p, f$fpi0, z_new = f$z)
  expect_identical(out$grp, f$groups)
})
