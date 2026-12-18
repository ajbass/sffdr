## A formula given as written (the formula from pi0_model() itself is fitted as the default model)
as_written <- function(f) formula(deparse1(f))
## the design matrix of the SNPs of a fitted penalized model, and pi0 of rows under coefficients b
H_of <- function(mpi0, model, n) sffdr:::.mono_H(sffdr:::.mono_strong(mpi0$zt, model$dir), model$pts, n)
pi0_at <- function(b, H) pmax(pmin(plogis(b[1] - drop(H %*% b[-1])), 1), 0.01)
## gradient of the penalized negative log likelihood of the SNPs (y = 1 if p >= lambda, m = 1 - lambda, s the precisions)
score_of <- function(b, y, H, m, s, w = 1) { q <- plogis(b[1] - drop(H %*% b[-1])); g <- w * (y - m * q) * (1 - q) / (1 - m * q)
  c(-sum(g) + 1e-6 * b[1], drop(crossprod(H, g)) + s * b[-1]) }

test_that("fpi0est returns valid pi0 estimates", {
  data(bmi)
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])

  mpi0 <- pi0_model(
    z,
    min_discoveries = 100,
    min_snps_per_knot = 50,
    verbose = FALSE
  )
  result <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), verbose = FALSE)

  # Check return structure matches actual output
  expect_named(result, c("fpi0", "tableLambda", "MISE", "lambda", "model"))
  expect_named(result$tableLambda, c("lambda", "MISE", "mean_fpi0", "converged", "chosen"))
  expect_s3_class(result$model, "fastglm2")                               # a formula model
  expect_s3_class(fpi0est(p, mpi0, verbose = FALSE)$model, "fpi0_additive")   # the pi0_model() object: the additive model
  expect_true(all(result$fpi0 >= 0 & result$fpi0 <= 1))
  expect_true(result$lambda > 0 & result$lambda < 1)
})

test_that("fpi0est works with custom lambda values", {
  data(bmi)
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])

  mpi0 <- pi0_model(
    z,
    min_discoveries = 100,
    min_snps_per_knot = 50,
    verbose = FALSE
  )
  custom_lambda <- seq(0.1, 0.9, 0.1)
  result <- fpi0est(
    p,
    z = mpi0$zt,
    pi0_model = as_written(mpi0$fmod),
    lambda = custom_lambda,
    verbose = FALSE
  )

  expect_true(result$lambda %in% custom_lambda)
})

test_that("fpi0est uses constrained binomial correctly", {
  data(bmi)
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])

  mpi0 <- pi0_model(
    z,
    min_discoveries = 100,
    min_snps_per_knot = 50,
    verbose = FALSE
  )
  result <- fpi0est(
    p,
    z = mpi0$zt,
    pi0_model = as_written(mpi0$fmod),
    constrained.p = TRUE,
    verbose = FALSE
  )

  # All fpi0 estimates should be strictly between 0 and 1
  expect_true(all(result$fpi0 > 0 & result$fpi0 < 1))
})

test_that("fpi0est handles indep_snps correctly", {
  data(bmi)
  # Independent SNPs
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(
    z,
    min_discoveries = 100,
    min_snps_per_knot = 50,
    verbose = FALSE
  )
  result1 <- fpi0est(
    p,
    z = mpi0$zt,
    pi0_model = as_written(mpi0$fmod),
    constrained.p = TRUE,
    verbose = FALSE
  )

  # Add dependent SNPs
  p <- c(sumstats$bmi, runif(100))
  z <- rbind(as.matrix(sumstats[, -1]), as.matrix(sumstats[1:100, -1]))
  indep_snps <- c(rep(TRUE, 10000), rep(FALSE, 100))
  mpi0 <- pi0_model(
    z,
    min_discoveries = 100,
    min_snps_per_knot = 50,
    indep_snps = indep_snps,
    verbose = FALSE
  )
  result <- fpi0est(
    p,
    z = mpi0$zt,
    pi0_model = as_written(mpi0$fmod),
    indep_snps = indep_snps,
    verbose = FALSE
  )

  # All fpi0 estimates should be strictly between 0 and 1
  expect_equal(result$fpi0[1:10000], result1$fpi0[1:10000], tolerance = 1e-3)
})

test_that("fpi0est handles small datasets", {
  set.seed(123)
  n <- 1000
  p <- runif(n)
  z <- data.frame(
    var1 = runif(n),
    var2 = runif(n)
  )

  # Simple formula without splines for small test
  result <- fpi0est(p, z = z, pi0_model = ~ var1 + var2, verbose = FALSE)

  expect_true(all(result$fpi0 >= 0 & result$fpi0 <= 1))
})
# test_that("fpi0est handles small datasets", {
#   set.seed(42)

#   n_indep <- 10000
#   is_signal <- runif(n_indep) < 0.10
#   p_indep <- numeric(n_indep)
#   p_indep[!is_signal] <- runif(sum(!is_signal), 0, 1) # Proper uniform nulls
#   p_indep[is_signal] <- runif(sum(is_signal), 1e-10, 1e-3)
#   w_indep <- rep(1.0, n_indep)

#   n_ld <- 40000
#   p_ld <- runif(n_ld, 0, 1)
#   w_ld <- rep(1 / n_ld, n_ld)

#   p_all <- c(p_indep, p_ld)
#   w_all <- c(w_indep, w_ld)

#   res_unweighted <- pi0est_weighted(
#     p_all,
#     weights = NULL,
#     pi0.method = "bootstrap"
#   )
#   res_weighted <- pi0est_weighted(
#     p_all,
#     weights = w_all,
#     pi0.method = "bootstrap"
#   )

#   message(
#     "Unweighted pi0 Estimate: ",
#     round(res_unweighted$pi0, 4),
#     " (Inflated by the 40k LD Nulls)"
#   )
#   message(
#     "Weighted pi0 Estimate:   ",
#     round(res_weighted$pi0, 4),
#     " (Recovers the 0.90 background!)"
#   )

#   if (abs(res_weighted$pi0 - 0.90) < 0.05 && res_unweighted$pi0 > 0.97) {
#     message(
#       "PASS: The inverse-LD weights successfully neutralized the LD block!"
#     )
#   } else {
#     message("FAIL")
#   }
# })

# test_that("fpi0est handles small datasets", {
#   message("Generating synthetic GWAS data with a covariate-linked LD block...")
#   set.seed(123)

#   # --- 1. Simulate the Independent Biological Background ---
#   n_indep <- 10000
#   z_indep <- runif(n_indep, 0, 1) # Covariate from 0 to 1

#   # True biology: Higher Z means more signal (pi0 drops from 0.9 to 0.4)
#   true_pi0_indep <- 0.90 - (0.50 * z_indep)
#   is_null_indep <- runif(n_indep) < true_pi0_indep

#   p_indep <- numeric(n_indep)
#   p_indep[is_null_indep] <- runif(sum(is_null_indep), 0, 1) # Nulls
#   p_indep[!is_null_indep] <- rbeta(sum(!is_null_indep), 1, 20) # Strong Signals
#   w_indep <- rep(1.0, n_indep)

#   # --- 2. Simulate the Massive "LD Bomb" ---
#   n_ld <- 40000
#   z_ld <- rnorm(n_ld, mean = 0.2, sd = 0.01)
#   p_ld <- runif(n_ld, 0, 1) # 100% Null
#   w_ld <- rep(1 / n_ld, n_ld) # Inverse LD weights sum to 1

#   # --- 3. Combine and Format ---
#   p_all <- c(p_indep, p_ld)
#   z_raw <- c(z_indep, z_ld)
#   w_all <- c(w_indep, w_ld)

#   z_ranked <- rank(z_raw, ties.method = "random") / length(z_raw)

#   z_df <- data.frame(Z = z_ranked)

#   fm <- formula("~ splines::ns(Z, df=3)")

#   # --- 4. Run UNWEIGHTED fpi0est ---
#   message("Running UNWEIGHTED fpi0est...")
#   res_unw <- fpi0est(
#     p = p_all,
#     z = z_df,
#     pi0_model = fm,
#     weights = NULL,
#     verbose = FALSE
#   )

#   # --- 5. Run WEIGHTED fpi0est ---
#   message("Running WEIGHTED fpi0est...")
#   res_w <- fpi0est(
#     p = p_all,
#     z = z_df,
#     pi0_model = fm,
#     weights = w_all,
#     verbose = FALSE
#   )

#   # --- 6. Evaluate Accuracy ---
#   fpi0_est_unw <- res_unw$fpi0[1:10000]
#   fpi0_est_w <- res_w$fpi0[1:10000]

#   mae_unw <- mean(abs(fpi0_est_unw - true_pi0_indep))
#   mae_w <- mean(abs(fpi0_est_w - true_pi0_indep))

#   message("\n--- Test Results ---")
#   message(sprintf(
#     "Unweighted Mean Abs Error: %.4f (Spline warped by LD block)",
#     mae_unw
#   ))
#   message(sprintf(
#     "Weighted Mean Abs Error:   %.4f (Spline recovered true biology)",
#     mae_w
#   ))

#   if (mae_w < 0.05 && mae_unw > 0.075) {
#     message(
#       "\nPASS: fastglm correctly used the weights in the likelihood to ignore the LD bomb!"
#     )
#   } else {
#     message("\nFAIL: The weights did not protect the spline.")
#   }
# })

test_that("fpi0est takes indep_snps as logical, indices or SNP ids, and checks inputs", {
  data(bmi)
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])
  rownames(z) <- paste0("rs", seq_len(nrow(z)))
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  set.seed(4)
  keep <- runif(length(p)) < 0.6
  r_log <- fpi0est(p, mpi0, indep_snps = keep, verbose = FALSE)
  r_idx <- fpi0est(p, mpi0, indep_snps = which(keep), verbose = FALSE)
  r_id <- fpi0est(p, mpi0, indep_snps = rownames(z)[keep], verbose = FALSE)
  expect_equal(r_log$fpi0, r_idx$fpi0)
  expect_equal(r_log$fpi0, r_id$fpi0)
  expect_error(fpi0est(p[-1], mpi0, verbose = FALSE), "one entry per row")
  expect_error(fpi0est(p, mpi0, indep_snps = keep[-1], verbose = FALSE), "one entry per SNP")
  expect_error(fpi0est(p, mpi0, weights = runif(10), verbose = FALSE), "one entry per p-value")
  expect_error(fpi0est(p, mpi0, lambda = c(0.5, 1), verbose = FALSE), "\\(0, 1\\)")
  expect_error(fpi0est(p, mpi0, lambda = 0, verbose = FALSE), "\\(0, 1\\)")
  expect_warning(fpi0est(p, mpi0, weights = runif(length(p), 1, 50), verbose = FALSE), "clamped")
})

test_that("fpi0est gives fpi0 = 1 to tests with missing values and keeps the model", {
  data(bmi)
  p <- sumstats$bmi
  z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  p[1:5] <- NA
  res <- fpi0est(p, mpi0, verbose = FALSE)
  expect_equal(res$fpi0[1:5], rep(1, 5))
  expect_true(all(res$fpi0 >= 0.01))
  pred <- predict(res$model, newdata = mpi0$zt[6:10, , drop = FALSE], type = "response") / (1 - res$lambda)
  expect_equal(unname(pmax(pmin(pred, 1), 0.01)), res$fpi0[6:10])
})

test_that("fpi0est is the same with ncores and its model keeps no frame", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  for (mo in c(TRUE, FALSE)) {
    a <- fpi0est(p, mpi0, monotone = mo, verbose = FALSE); b <- fpi0est(p, mpi0, monotone = mo, ncores = 2, verbose = FALSE)
    expect_identical(b$fpi0, a$fpi0); expect_identical(b$tableLambda, a$tableLambda)
    expect_identical(b$model$coefficients, a$model$coefficients)
    expect_null(a$model$fitted.values); expect_lt(length(unlist(a$model)), 100)   # no SNP-length vector kept
  }
  a <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), verbose = FALSE); b <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), ncores = 2, verbose = FALSE)
  expect_identical(b$fpi0, a$fpi0); expect_identical(b$model$coefficients, a$model$coefficients)
  expect_identical(environment(a$model$terms), asNamespace("sffdr"))      # the formula model keeps no frame
})

test_that("fpi0est(folds = ) chooses lambda once and predicts each fold from the model refitted on the others", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  folds <- rep(1:4, length.out = n)
  a <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), penalized = FALSE, verbose = FALSE)   # the formula model without the prior: refitted by fastglm
  b <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), penalized = FALSE, folds = folds, verbose = FALSE)
  expect_identical(b$lambda, a$lambda); expect_identical(b$tableLambda, a$tableLambda)
  expect_length(b$fpi0, n); expect_true(all(b$fpi0 >= .01 & b$fpi0 <= 1))
  tr <- folds != 2; d <- as.data.frame(mpi0$zt); d$phi <- as.numeric(p >= a$lambda)
  X <- model.matrix(formula(paste("phi", paste(mpi0$fmod, collapse = " "))), d)
  fit <- fastglm::fastglm(x = X[tr, , drop = FALSE], y = d$phi[tr], family = sffdr:::constrained.binomial(1 - a$lambda), method = 3L, tol = 1e-9, maxit = 200)
  pr <- pmax(pmin(drop(sffdr:::constrained.binomial(1 - a$lambda)$linkinv(X[!tr, , drop = FALSE] %*% fit$coefficients)) / (1 - a$lambda), 1), .01)
  expect_equal(b$fpi0[!tr], unname(pr), tolerance = 1e-8)
  expect_gt(cor(a$fpi0, b$fpi0), .9)
  expect_identical(fpi0est(p, mpi0, folds = rep(1:8, length.out = n), nfolds = 4, verbose = FALSE)$fpi0,
                   fpi0est(p, mpi0, folds = sffdr:::.group_folds(rep(1:8, length.out = n), 4), verbose = FALSE)$fpi0)
  expect_error(fpi0est(p, mpi0, folds = 1:3, verbose = FALSE), "one label per p-value")
  expect_error(fpi0est(p, mpi0, folds = rep(1, n), verbose = FALSE), "two distinct")
})

test_that("the constrained family's fits are the Bernoulli maximum likelihood fits", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  d <- as.data.frame(mpi0$zt); d$phi <- 0L
  X <- model.matrix(formula(paste("phi", paste(mpi0$fmod, collapse = " "))), d)
  m <- 0.8; y <- as.numeric(p >= 1 - m)                  # lambda = 0.2: up to 1.2.5 this fit ran to maxit
  fam <- sffdr:::constrained.binomial(m)
  expect_equal(fam$variance(c(.1, .5, .79)), c(.1, .5, .79) * (1 - c(.1, .5, .79)))
  g <- fastglm::fastglm(x = X, y = y, family = fam, method = 3L, tol = 1e-9, maxit = 60)
  expect_true(g$converged); expect_lt(g$iter, 20)
  nll <- function(b) { mu <- m * plogis(drop(X %*% b)); -sum(y * log(mu) + (1 - y) * log1p(-mu)) }
  score <- function(b) { s <- plogis(drop(X %*% b)); mu <- m * s; drop(crossprod(X, (y - mu) / (mu * (1 - mu)) * m * s * (1 - s))) }
  expect_lt(max(abs(score(g$coefficients))), 1e-2)
  o <- optim(g$coefficients, nll, function(b) -score(b), method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
  expect_lt(nll(g$coefficients) - o$value, 1e-6)          # no direct optimizer does better
})

test_that("fpi0est records convergence: every lambda's fit and each fold's refit", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  f <- fpi0est(p, mpi0, folds = rep(1:4, length.out = length(p)), verbose = FALSE)
  expect_type(f$tableLambda$converged, "logical"); expect_length(f$tableLambda$converged, 19)
  expect_true(f$tableLambda$converged[f$tableLambda$chosen])
  cv <- attr(f$fpi0, "pi0_folds")$converged
  expect_named(cv, as.character(1:4)); expect_true(all(cv))
})

test_that("a flat reference fit (pi0 = 1 at every training test) gives a finite MISE at every lambda", {
  set.seed(11); n <- 20000
  p <- runif(n, .02, 1); z <- data.frame(v = runif(n))   # P(p >= .05) = .97: the plain fit at .05 is capped at 1 everywhere
  expect_no_warning(f <- fpi0est(p, z = z, pi0_model = ~ v, constrained.p = FALSE, verbose = FALSE))
  expect_true(all(is.finite(f$MISE)))                     # up to 1.2.5: 0 / 0 at every lambda, and the largest lambda
  expect_equal(f$lambda, f$tableLambda$lambda[which.min(f$tableLambda$MISE)])
  expect_equal(f$lambda, 0.05)
})

test_that("the monotone model: 96-pi0-mono's fit, monotone in each covariate, flat at 1 on null data, and the fold refits", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  a <- fpi0est(p, mpi0, monotone = TRUE, verbose = FALSE)
  expect_s3_class(a$model, "fpi0_additive"); expect_true(all(a$tableLambda$converged))
  ## the bounded maximum likelihood on the SNPs: the Bernoulli score with the priors is 0 at each free drop and >= 0 at a drop on its bound
  H <- H_of(mpi0, a$model, n); b <- a$model$coefficients; m <- 1 - a$lambda
  gr <- score_of(b, as.numeric(p >= a$lambda), H, m, 1); gd <- gr[-1]
  expect_lt(abs(gr[1]), 1e-2)
  expect_true(all(abs(gd[b[-1] > 1e-8]) < 1e-2)); expect_true(all(gd[b[-1] <= 1e-8] > -1e-2))
  ## pi0 stays or falls as a covariate gets stronger
  g0 <- seq(1e-4, 1, length.out = 200)
  for (v in names(mpi0$zt)) {
    nd <- as.data.frame(lapply(mpi0$zt, function(x) rep(median(x), length(g0)))); nd[[v]] <- g0
    expect_true(all(diff(predict(a$model, newdata = nd, type = "response")) >= -1e-12))
  }
  ## a null trait: every drop at 0, pi0 flat near 1 (the spline fit dips)
  set.seed(5); pn <- runif(n)
  fm <- fpi0est(pn, mpi0, monotone = TRUE, verbose = FALSE)
  expect_gt(min(fm$fpi0), 0.99); expect_true(all(fm$model$coefficients[-1] < 1e-6))
  ## folds: each fold's pi0 is the monotone fit without it
  folds <- rep(1:4, length.out = n)
  f <- fpi0est(p, mpi0, folds = folds, monotone = TRUE, verbose = FALSE); pf <- attr(f$fpi0, "pi0_folds")
  expect_true(pf$mono); expect_named(pf$converged, as.character(1:4))
  tr <- folds != 2
  o <- sffdr:::.mono_fit(as.numeric(p >= f$lambda)[tr], H[tr, , drop = FALSE], 1 - f$lambda, rep(1, sum(tr)), par = f$model$coefficients)
  expect_lt(max(abs(f$fpi0[!tr] - pi0_at(o$par, H[!tr, , drop = FALSE]))), 5e-3)     # (two L-BFGS-B runs)
  ## binned = FALSE: the same fit to the SNPs from another start
  expect_lt(max(abs(a$fpi0 - fpi0est(p, mpi0, monotone = TRUE, binned = FALSE, verbose = FALSE)$fpi0)), 5e-3)
})

test_that("the default is unrestricted: monotone = FALSE is the same penalized fit without the sign bounds", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  a <- fpi0est(p, mpi0, monotone = TRUE, verbose = FALSE); b <- fpi0est(p, mpi0, verbose = FALSE)
  expect_identical(b$fpi0, fpi0est(p, mpi0, monotone = FALSE, verbose = FALSE)$fpi0)
  expect_s3_class(b$model, "fpi0_additive"); expect_false(b$model$monotone); expect_true(a$model$monotone)
  expect_identical(b$model$pts, a$model$pts); expect_true(all(b$tableLambda$converged))
  ## the unrestricted fit is the maximum of the penalized likelihood of the SNPs: its score with the prior is 0 at every coefficient
  H <- H_of(mpi0, b$model, n); s <- (1 / b$model$sd^2)[sffdr:::.mono_term(b$model$pts)]
  expect_lt(max(abs(score_of(b$model$coefficients, as.numeric(p >= b$lambda), H, 1 - b$lambda, s))), 1e-5)
  ## on a null trait the penalty keeps it near 1 too
  set.seed(5); pn <- runif(n)
  expect_gt(min(fpi0est(pn, mpi0, monotone = FALSE, verbose = FALSE)$fpi0), 0.95)
  ## the plain logit and the formula interface are fastglm's
  cc <- fpi0est(p, mpi0, constrained.p = FALSE, verbose = FALSE)
  expect_identical(cc$model$family$family, "binomial")
  expect_identical(cc$fpi0, fpi0est(p, mpi0, constrained.p = FALSE, monotone = TRUE, verbose = FALSE)$fpi0)
  fs <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), verbose = FALSE)
  expect_s3_class(fs$model, "fastglm2"); expect_match(fs$model$family$family, "constrained.binomial")
  ## the formula from pi0_model() given as 'pi0_model' is the default model, and a modified one is fitted as written
  expect_identical(fpi0est(p, z = mpi0$zt, pi0_model = mpi0$fmod, verbose = FALSE)$fpi0, b$fpi0)
  expect_s3_class(fpi0est(p, z = mpi0$zt, pi0_model = update(mpi0$fmod, ~ .), verbose = FALSE)$model, "fastglm2")
  expect_error(fpi0est(p, mpi0, monotone = NA, verbose = FALSE), "TRUE or FALSE")
})

test_that("the SD of the prior of each covariate is estimated by REML at the selected lambda, and the fold refits use them", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  b <- fpi0est(p, mpi0, verbose = FALSE); s <- 1 / b$model$sd^2; rng <- 10^c(-1.75, 2.75)
  expect_named(b$model$sd, colnames(mpi0$zt)); expect_true(all(s >= rng[1] * (1 - 1e-8) & s <= rng[2] * (1 + 1e-8)))
  expect_true(b$model$reml$converged)
  expect_equal(unname(fpi0est(p, mpi0, monotone = TRUE, verbose = FALSE)$model$sd), rep(1, ncol(mpi0$zt)))
  ## at the estimate, the REML score of each covariate (edf - s sum(d^2)) is zero, or its SD is at the end of the range
  H <- H_of(mpi0, b$model, n); term <- sffdr:::.mono_term(b$model$pts); expect_identical(length(term), ncol(H))
  m <- 1 - b$lambda; y <- as.numeric(p >= b$lambda); cf <- b$model$coefficients
  q <- plogis(cf[1] - drop(H %*% cf[-1])); V <- chol2inv(chol(sffdr:::.mono_info(H, m * q * (1 - q)^2 / (1 - m * q), s[term])))
  edf <- tabulate(term) - s * drop(rowsum(diag(V)[-1], term)); ss <- drop(rowsum(cf[-1]^2, term)); score <- edf - s * ss
  expect_true(all(abs(score) <= 1e-3 * (edf + s * ss + 1) | (s > rng[2] * (1 - 1e-8) & score > 0) | (s < rng[1] * (1 + 1e-8) & score < 0)))
  ## the fit at these SDs is the one of another optimizer on the SNPs (L-BFGS-B from no enrichment)
  expect_lt(max(abs(score_of(cf, y, H, m, s[term]))), 1e-5)
  expect_lt(max(abs(pi0_at(cf, H) - pi0_at(sffdr:::.mono_fit(y, H, m, rep(1, n), s = s[term], signs = FALSE)$par, H))), 2e-3)
  ## a null trait: pi0 flat near 1, and every SD stays at the smallest value
  set.seed(5); fn <- fpi0est(runif(n), mpi0, verbose = FALSE)
  expect_gt(min(fn$fpi0), 0.95); expect_lt(diff(range(fn$fpi0)), 1e-3); expect_true(all(fn$model$sd < 0.05))
  ## folds: each fold's pi0 is the fit to the SNPs without it, at the same lambda and SDs
  folds <- rep(1:4, length.out = n)
  f <- fpi0est(p, mpi0, folds = folds, verbose = FALSE); tr <- folds != 2; y <- as.numeric(p >= f$lambda)
  expect_identical(f$model$sd, b$model$sd); expect_true(all(attr(f$fpi0, "pi0_folds")$converged))
  cf2 <- attr(f$fpi0, "pi0_folds")$coef[, 2]
  expect_lt(max(abs(score_of(cf2, y, H, 1 - f$lambda, s[term], w = as.numeric(tr)))), 1e-5)      # (the fold's SNPs have weight 0)
  expect_identical(f$fpi0[!tr], pi0_at(cf2, H)[!tr])
  e <- sffdr:::.mono_fit(y[tr], H[tr, , drop = FALSE], 1 - f$lambda, rep(1, sum(tr)), s = s[term], signs = FALSE)
  expect_lt(max(abs(f$fpi0[!tr] - pi0_at(e$par, H[!tr, , drop = FALSE]))), 5e-3)
})

test_that("the penalized model is fitted to the counts in cells first and then to the SNPs, and so its estimates are those of the SNPs", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  b <- fpi0est(p, mpi0, verbose = FALSE); zs <- sffdr:::.mono_strong(mpi0$zt, b$model$dir); pts <- b$model$pts
  ce <- sffdr:::.mono_cells(zs, pts, n, rep(1, n)); nc <- length(ce$N)
  expect_lt(nc, n); expect_equal(sum(ce$N), n); expect_identical(sort(unique(ce$id)), seq_len(nc))
  expect_identical(dim(ce$H), c(nc, length(sffdr:::.mono_term(pts))))
  ## a SNP in the first knot interval of a covariate is its own cell
  solo <- Reduce(`|`, lapply(seq_along(pts), function(j) pmax(zs[[j]], 1 / n) < exp(pts[[j]][2])))
  expect_gt(sum(solo), 0); expect_true(all(tabulate(ce$id, nc)[ce$id[solo]] == 1L))
  ## a cell holds one bin of each covariate, and so its SNPs differ by less than the widest bin (an eighth of a knot interval)
  for (j in seq_along(pts)) expect_lt(max(tapply(zs[[j]], ce$id, function(u) diff(range(u)))), max(diff(exp(pts[[j]]))) / 8 + 1e-12)
  ## weights: the weighted number of SNPs of each cell
  w <- runif(n, 0.2, 1); cw <- sffdr:::.mono_cells(zs, pts, n, w)
  expect_identical(cw$id, ce$id); expect_equal(cw$N, as.numeric(rowsum(w, ce$id)))
  ## each SNP as a cell
  ci <- sffdr:::.mono_cells(zs, pts, n, rep(1, n), G = Inf); H <- sffdr:::.mono_H(zs, pts, n)
  expect_identical(ci$H, H); expect_identical(ci$id, seq_len(n))
  expect_identical(sffdr:::.mono_H(zs, pts, n, chunk_size = 999), H)                     # (the design matrix is built in chunks)
  ## binned = FALSE is Newton's method on the SNPs alone: the same lambda, SDs and pi0, also in folds
  u <- fpi0est(p, mpi0, binned = FALSE, verbose = FALSE)
  expect_identical(u$lambda, b$lambda); expect_equal(u$MISE, b$MISE, tolerance = 1e-6)
  expect_equal(u$model$sd, b$model$sd, tolerance = 1e-6); expect_lt(max(abs(u$fpi0 - b$fpi0)), 1e-6)
  folds <- rep(1:4, length.out = n)
  expect_lt(max(abs(fpi0est(p, mpi0, folds = folds, binned = FALSE, verbose = FALSE)$fpi0 - fpi0est(p, mpi0, folds = folds, verbose = FALSE)$fpi0)), 1e-6)
  ## the fit to the cells alone is close but not the fit to the SNPs
  s <- (1 / b$model$sd^2)[sffdr:::.mono_term(pts)]; m <- 1 - b$lambda; y <- as.numeric(p >= b$lambda)
  oc <- sffdr:::.mono_newton(as.numeric(rowsum(y, ce$id)) / ce$N, ce$H, m, ce$N, s)
  expect_identical(oc$convergence, 0L); d <- max(abs(b$fpi0 - pi0_at(oc$par, H))); expect_gt(d, 1e-6); expect_lt(d, 0.05)
  ## Newton's method from the fit to the cells and from no enrichment: the same fit to the SNPs
  o1 <- sffdr:::.mono_newton(y, H, m, rep(1, n), s, par = oc$par); o2 <- sffdr:::.mono_newton(y, H, m, rep(1, n), s)
  expect_identical(c(o1$convergence, o2$convergence), c(0L, 0L)); expect_lt(max(abs(pi0_at(o1$par, H) - pi0_at(o2$par, H))), 1e-7)
  expect_lt(max(abs(b$fpi0 - pi0_at(o1$par, H))), 1e-7)
  expect_error(fpi0est(p, mpi0, binned = NA, verbose = FALSE), "TRUE or FALSE")
})

test_that("a few strongly enriched SNPs are found when the update from the smallest SD stays there (the restricted likelihood decides)", {
  ## 50 associated SNPs among the 100 strongest ranks of 50,000: from the smallest SD the REML update does not move
  set.seed(1001); n <- 50000; xr <- sample(n); as_i <- sample(which(xr <= 100), 50)
  p <- runif(n); p[as_i] <- 2 * pnorm(-abs(rnorm(50, 2.5, 1)))
  mpi0 <- pi0_model(z = matrix(xr / n, dimnames = list(NULL, "x")), verbose = FALSE)
  f <- fpi0est(p, mpi0, verbose = FALSE)
  expect_gt(unname(f$model$sd), 1); expect_lt(mean(f$fpi0[as_i]), 0.8); expect_gt(median(f$fpi0), 0.99)
  expect_true(f$model$reml$converged)
  ## the two starting values at this lambda: the estimate has the higher restricted likelihood
  H <- H_of(mpi0, f$model, n); m <- 1 - f$lambda; y <- as.numeric(p >= f$lambda); K <- ncol(H)
  rl <- function(s) { o <- sffdr:::.mono_newton(y, H, m, rep(1, n), s); q <- plogis(o$par[1] - drop(H %*% o$par[-1]))
    -o$value + 0.5 * K * log(s) - sum(log(diag(chol(sffdr:::.mono_info(H, m * q * (1 - q)^2 / (1 - m * q), rep(s, K)))))) }
  expect_gt(rl(1 / unname(f$model$sd)^2), rl(10^2.75) + 5)
  ## a null trait stays at the smallest SD
  set.seed(1002); expect_lt(unname(fpi0est(runif(n), mpi0, verbose = FALSE)$model$sd), 0.05)
  ## a covariate with no enrichment next to it stays at the smallest SD, and the enriched SNPs are found as before
  set.seed(1004); z2 <- cbind(x = xr / n, null = sample(n) / n); m2 <- pi0_model(z = z2, verbose = FALSE)
  f2 <- fpi0est(p, m2, verbose = FALSE)
  expect_gt(f2$model$sd[["x"]], 1); expect_lt(f2$model$sd[["null"]], 0.05); expect_true(f2$model$reml$converged)
  expect_identical(f2$lambda, f$lambda); expect_lt(max(abs(f2$fpi0 - f$fpi0)), 0.01)
  expect_equal(fpi0est(p, m2, binned = FALSE, verbose = FALSE)$model$sd, f2$model$sd, tolerance = 1e-6)
})

test_that("a few enriched SNPs of a trait whose pi0 is 1 otherwise are found by the update from the largest SD", {
  ## about 90 associated SNPs among the strongest ranks of 50,000, and a proportion of p >= lambda above 1 - lambda: the fit with no
  ## enrichment is at pi0 = 1, where the REML update from the smallest SD has no information (for the default model also at SD = 1)
  set.seed(2022); n <- 50000; x <- sample(n) / n; as_i <- which(runif(n) < 0.447 * exp(-x / 0.004))
  p <- runif(n); p[as_i] <- 2 * pnorm(-abs(rnorm(length(as_i), 0, sqrt(17)))); expect_gt(mean(p >= 0.1), 0.9)
  mpi0 <- pi0_model(z = matrix(x, dimnames = list(NULL, "x")), verbose = FALSE)
  f <- fpi0est(p, mpi0, lambda = 0.1, verbose = FALSE)
  expect_gt(unname(f$model$sd), 1); expect_lt(mean(f$fpi0[as_i]), 0.9); expect_gt(median(f$fpi0), 0.99); expect_true(f$model$reml$converged)
  ## a formula: the same SNPs
  g <- fpi0est(p, z = data.frame(x = x), pi0_model = "~ splines::ns(x, knots = c(0.002, 0.005, 0.01, 0.03, 0.1), Boundary.knots = c(0, 1))", lambda = 0.1, verbose = FALSE)
  expect_gt(unname(g$model$sd), 0.1); expect_lt(mean(g$fpi0[as_i]), 0.9); expect_gt(median(g$fpi0), 0.99); expect_true(g$model$reml$converged)
  expect_lt(abs(mean(g$fpi0[as_i]) - mean(f$fpi0[as_i])), 0.02)
  ## the estimate has the higher restricted likelihood than pi0 = 1 (the fit at the smallest SD)
  H <- H_of(mpi0, f$model, n); y <- as.numeric(p >= 0.1); K <- ncol(H)
  rl <- function(s) { o <- sffdr:::.mono_newton(y, H, 0.9, rep(1, n), s); q <- plogis(o$par[1] - drop(H %*% o$par[-1]))
    -o$value + 0.5 * K * log(s) - sum(log(diag(chol(sffdr:::.mono_info(H, 0.9 * q * (1 - q)^2 / (1 - 0.9 * q), rep(s, K)))))) }
  expect_gt(rl(1 / unname(f$model$sd)^2), rl(10^2.75) + 5)
  ## a null trait with the same proportion above lambda stays at pi0 = 1
  set.seed(2023); p0 <- runif(n); expect_gt(mean(p0 >= 0.1), 0.9); f0 <- fpi0est(p0, mpi0, lambda = 0.1, verbose = FALSE)
  expect_identical(f0$fpi0[seq_len(n)], rep(1, n)); expect_lt(unname(f0$model$sd), 0.05)
})

test_that("the penalized fit and the REML estimate of the SDs agree with mgcv on the same design matrix and penalties", {
  skip_if_not_installed("mgcv"); skip_on_cran()
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); n <- length(p)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  b <- fpi0est(p, mpi0, verbose = FALSE); H <- H_of(mpi0, b$model, n); term <- sffdr:::.mono_term(b$model$pts); K <- ncol(H)
  m <- 1 - b$lambda; y <- as.numeric(p >= b$lambda)
  ## the model in mgcv: a binomial family with the link mu = m plogis(eta), an identity penalty on the columns of each covariate,
  ## and the small penalty on the intercept
  lk <- structure(list(name = "scaled logit", linkfun = function(mu) qlogis(mu / m), linkinv = function(eta) m * plogis(eta),
                       mu.eta = function(eta) m * dlogis(eta), valideta = function(eta) all(is.finite(eta))), class = "link-glm")
  fam <- binomial(link = lk); fam$validmu <- function(mu) all(is.finite(mu) & mu > 0 & mu < m)
  fam$initialize <- as.expression(c(binomial()$initialize, substitute(mustart <- A * mustart, list(A = m))))
  fam$d2link <- function(mu) 1 / (m - mu)^2 - 1 / mu^2; fam$d3link <- function(mu) 2 / (m - mu)^3 + 2 / mu^3
  fam$d4link <- function(mu) 6 / (m - mu)^4 - 6 / mu^4
  X <- -H; S <- lapply(sort(unique(term)), function(j) diag(as.numeric(term == j))); P0 <- diag(c(1e-6, rep(0, K)))
  ## at fixed SDs of 1 (the fits used to select lambda): the same fit
  o <- sffdr:::.mono_newton(y, H, m, rep(1, n), rep(1, K))
  g1 <- mgcv::gam(y ~ X, family = fam, method = "REML", paraPen = list(X = c(S, list(sp = rep(1, length(S))))), H = P0)
  expect_lt(max(abs(unname(coef(g1)) - o$par)), 1e-4); expect_lt(max(abs(fitted(g1) / m - plogis(o$par[1] - drop(H %*% o$par[-1])))), 1e-5)
  ## the REML estimate: the same pi0, and the same SD of an enriched covariate (a covariate with no enrichment is at the smallest SD of each)
  g <- mgcv::gam(y ~ X, family = fam, method = "REML", paraPen = list(X = S), H = P0); sd_g <- 1 / sqrt(g$sp); q <- as.numeric(fitted(g)) / m
  expect_lt(max(abs(q - b$fpi0)), 0.02); expect_gt(cor(q, b$fpi0), 0.999)
  big <- unname(b$model$sd) > 0.1; expect_true(any(big)); expect_true(any(!big)); expect_true(all(sd_g[!big] < 0.1))
  expect_lt(max(abs(log(sd_g[big] / unname(b$model$sd)[big]))), 0.1)
})

test_that("a fit with fewer than one non-null test in total is pi0 = 1 for every test, also in the folds", {
  data(bmi)
  z <- as.matrix(sumstats[, -1]); n <- nrow(z)
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  set.seed(3); p <- runif(n)^0.8                                       # larger than uniform p-values: no non-null tests
  f <- fpi0est(p, mpi0, verbose = FALSE)
  expect_identical(f$fpi0[seq_len(n)], rep(1, n)); expect_true(f$model$converged)
  b <- f$model$coefficients; H <- H_of(mpi0, f$model, n)
  expect_lt(n * mean(plogis(-(b[1] - drop(H %*% b[-1])))), 1)          # the fitted number of non-null tests
  folds <- rep(1:4, length.out = n)
  ff <- fpi0est(p, mpi0, folds = folds, verbose = FALSE); pf <- attr(ff$fpi0, "pi0_folds")
  expect_true(pf$flat_all); expect_true(all(pf$flat)); expect_identical(ff$fpi0[seq_len(n)], rep(1, n))
  ## and so sffdr() returns the p-values (no reordering)
  expect_identical(sffdr(p, ff$fpi0, folds = folds, verbose = FALSE)$fpvalues, p)
  expect_identical(sffdr(p, f$fpi0, verbose = FALSE)$fpvalues, p)
  ## a trait with signal is not at pi0 = 1
  expect_lt(min(fpi0est(sumstats$bmi, mpi0, verbose = FALSE)$fpi0), 0.9)
})

test_that("penalized = FALSE fits the models by maximum likelihood without the prior", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1]); mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  a <- fpi0est(p, mpi0, lambda = .25, verbose = FALSE); b <- fpi0est(p, mpi0, lambda = .25, penalized = FALSE, verbose = FALSE)
  expect_identical(fpi0est(p, mpi0, lambda = .25, penalized = TRUE, verbose = FALSE)$fpi0, a$fpi0)             # the default
  expect_true(all(is.infinite(b$model$sd))); expect_null(b$model$reml); expect_true(b$model$converged)
  ll <- function(f) { mu <- predict(f$model, mpi0$zt); sum(log(ifelse(p >= .25, mu, 1 - mu))) }                # the likelihood of P(p >= lambda | z)
  expect_gt(ll(b), ll(a))
  m1 <- fpi0est(p, mpi0, lambda = .25, monotone = TRUE, penalized = FALSE, verbose = FALSE)                    # with the constraint
  expect_gt(ll(m1), ll(fpi0est(p, mpi0, lambda = .25, monotone = TRUE, verbose = FALSE))); expect_true(all(is.infinite(m1$model$sd)))
  d <- as.data.frame(mpi0$zt); d$phi <- as.numeric(p >= .25)                                                   # a formula: the fit by fastglm
  X <- model.matrix(formula(paste("phi", paste(mpi0$fmod, collapse = " "))), d)
  g <- fastglm::fastglm(x = X, y = d$phi, family = sffdr:::constrained.binomial(.75), method = 3L, tol = 1e-9, maxit = 60)
  u <- fpi0est(p, z = mpi0$zt, pi0_model = as_written(mpi0$fmod), lambda = .25, penalized = FALSE, verbose = FALSE)
  expect_equal(unname(u$model$coefficients), unname(g$coefficients), tolerance = 1e-8); expect_null(u$model$sd)
  expect_error(fpi0est(p, mpi0, penalized = NA, verbose = FALSE), "penalized")
})

test_that("a model formula is fitted with a prior on the contribution of each term, and the SD of each term is estimated by REML", {
  set.seed(31); n <- 20000; u <- runif(n); v <- runif(n); w <- runif(n)                      # u: enriched at its strong end, v and w: no enrichment
  alt <- runif(n) < .3 * exp(-10 * u); p <- 2 * pnorm(-abs(ifelse(alt, rnorm(n, 0, 3), 0) + rnorm(n))); z <- data.frame(u = u, v = v, w = w)
  fm <- "~ splines::ns(u, knots = c(.05, .2)) + splines::ns(v, knots = c(.05, .2)) + w"
  a <- fpi0est(p, z = z, pi0_model = fm, lambda = .5, verbose = FALSE); b <- fpi0est(p, z = z, pi0_model = fm, lambda = .5, penalized = FALSE, verbose = FALSE)
  expect_s3_class(a$model, "fastglm2"); expect_length(a$model$sd, 3L); expect_match(names(a$model$sd), "u|v|w"); expect_true(a$model$reml$converged)
  expect_gt(a$model$sd[[1]], .2); expect_equal(unname(a$model$sd[2:3]), rep(10^(-2.75 / 2), 2))   # no enrichment: the smallest SD
  expect_lt(max(abs(a$model$coefficients[5:8])), .1); expect_gt(max(abs(b$model$coefficients[5:8])), .5)   # and coefficients near zero
  truth <- 1 - .3 * exp(-10 * u); expect_gt(cor(a$fpi0, truth), .9)
  expect_equal(unname(pmax(pmin(predict(a$model, newdata = z[1:50, ], type = "response") / .5, 1), .01)), a$fpi0[1:50])   # on the formula's scale
  z2 <- transform(z, w = 1000 * w)                                                           # the prior does not depend on the unit of a covariate
  expect_equal(fpi0est(p, z = z2, pi0_model = fm, lambda = .5, verbose = FALSE)$fpi0, a$fpi0, tolerance = 1e-8)
  ## nor on the basis of a term: the covariates reversed with reflected knots span the same splines
  f1 <- "~ splines::ns(u, knots = c(.05, .2), Boundary.knots = c(0, 1)) + splines::ns(v, knots = c(.05, .2), Boundary.knots = c(0, 1)) + w"
  f2 <- "~ splines::ns(1 - u, knots = c(.8, .95), Boundary.knots = c(0, 1)) + splines::ns(1 - v, knots = c(.8, .95), Boundary.knots = c(0, 1)) + w"
  a1 <- fpi0est(p, z = z, pi0_model = f1, lambda = .5, verbose = FALSE); a2 <- fpi0est(p, z = z, pi0_model = f2, lambda = .5, verbose = FALSE)
  expect_equal(a2$fpi0, a1$fpi0, tolerance = 1e-8); expect_equal(unname(a2$model$sd), unname(a1$model$sd), tolerance = 1e-6)
  set.seed(5); zg <- transform(z, g = factor(sample(c("a", "b", "c"), n, TRUE)))                 # nor on the reference level of a factor
  g1 <- fpi0est(p, z = zg, pi0_model = paste(fm, "+ g"), lambda = .5, verbose = FALSE)
  g2 <- fpi0est(p, z = transform(zg, g = relevel(g, "c")), pi0_model = paste(fm, "+ g"), lambda = .5, verbose = FALSE)
  expect_equal(g2$fpi0, g1$fpi0, tolerance = 1e-8); expect_length(g1$model$sd, 4L)
  h <- fpi0est(p, z = z, pi0_model = "~ u + I(0 * u)", lambda = .5, verbose = FALSE)                # a column with no variation is dropped
  expect_length(h$model$sd, 1L); expect_equal(unname(h$model$coefficients[3]), 0)
  fo <- rep(1:4, length.out = n)                                                             # folds: refitted without each fold, with the SDs of the one fit
  cc <- fpi0est(p, z = z, pi0_model = fm, lambda = .5, folds = fo, verbose = FALSE); pf <- attr(cc$fpi0, "pi0_folds")
  expect_true(all(pf$converged)); expect_false(any(pf$flat)); expect_gt(cor(cc$fpi0, a$fpi0), .95)
  expect_equal(sffdr:::.fpi0_of_fold(pf, NULL), c(a$fpi0))
  expect_no_error(sffdr(p, fpi0 = cc$fpi0, folds = fo, verbose = FALSE))
  set.seed(32)                                                                               # fewer than one non-null test: pi0 = 1
  f0 <- fpi0est(runif(n)^.8, z = z, pi0_model = fm, verbose = FALSE); expect_true(all(f0$fpi0 == 1))
  f1 <- fpi0est(runif(n), z = z, pi0_model = fm, verbose = FALSE)                             # uniform p-values: near constant
  expect_lt(diff(range(f1$fpi0)), 1e-3); expect_equal(unname(f1$model$sd), rep(10^(-2.75 / 2), 3))
})

test_that("a modified formula provided with the pi0_model() object is fitted as written", {
  data(bmi)
  p <- sumstats$bmi; z <- as.matrix(sumstats[, -1])
  mpi0 <- pi0_model(z, min_discoveries = 100, min_snps_per_knot = 50, verbose = FALSE)
  fit <- function(...) fpi0est(p, ..., verbose = FALSE)
  again <- function(x) unserialize(serialize(x, NULL))                                        # the object saved and read
  ## the unchanged formula is the default model through either interface
  b <- fit(mpi0); expect_s3_class(b$model, "fpi0_additive")
  expect_identical(fit(mpi0, pi0_model = mpi0$fmod)$fpi0, b$fpi0)
  expect_identical(fit(z = mpi0$zt, pi0_model = mpi0$fmod)$fpi0, b$fpi0)
  expect_identical(fit(again(mpi0))$fpi0, b$fpi0)
  ## custom knots in the object (a formula or a string) and with the object
  fm <- "~ splines::ns(bfp, knots = c(0.01, 0.05, 0.2))"; r <- fit(z = mpi0$zt, pi0_model = fm)
  expect_s3_class(r$model, "fastglm2"); expect_named(r$model$sd, "splines::ns(bfp, knots = c(0.01, 0.05, 0.2))")
  m <- mpi0; m$fmod <- stats::as.formula(fm); expect_equal(fit(m)$fpi0, r$fpi0)
  m$fmod <- fm; expect_equal(fit(m)$fpi0, r$fpi0)
  expect_equal(fit(mpi0, pi0_model = fm)$fpi0, r$fpi0)
  expect_gt(max(abs(r$fpi0 - fit(pi0_model(z[, "bfp", drop = FALSE], verbose = FALSE))$fpi0)), 0.01)   # not the default model of bfp
  ## a modified formula that keeps the class and attributes of the formula from pi0_model(), through either interface
  f2 <- mpi0$fmod; f2[[2]] <- quote(splines::ns(bfp, knots = c(0.01, 0.05, 0.2)))
  f3 <- stats::as.formula(fm); attributes(f3) <- attributes(mpi0$fmod)
  for (f in list(f2, f3)) {
    expect_identical(attributes(f), attributes(mpi0$fmod))
    m$fmod <- f; expect_equal(fit(m)$fpi0, r$fpi0); expect_equal(fit(again(m))$fpi0, r$fpi0)
    expect_equal(fit(z = mpi0$zt, pi0_model = f)$fpi0, r$fpi0)
  }
  ## a new formula given the class by hand, with no formula called fmod in its environment and with another one
  f4 <- structure(stats::as.formula(fm), class = class(mpi0$fmod))
  m$fmod <- f4; expect_equal(fit(m)$fpi0, r$fpi0); expect_equal(fit(z = mpi0$zt, pi0_model = f4)$fpi0, r$fpi0)
  local({
    fmod <- stats::as.formula("~ splines::ns(cholesterol, df = 3)")
    m$fmod <- structure(stats::as.formula(fm), class = class(mpi0$fmod)); expect_equal(fit(m)$fpi0, r$fpi0)
  })
  ## an added term, an interaction and a transformation
  m$fmod <- update(mpi0$fmod, ~ . + I(bfp^2)); expect_s3_class(fit(m)$model, "fastglm2")
  fi <- "~ splines::ns(bfp, df = 3) * splines::ns(cholesterol, df = 3)"; m$fmod <- stats::as.formula(fi); g <- fit(m)
  expect_named(g$model$sd, c("splines::ns(bfp, df = 3)", "splines::ns(cholesterol, df = 3)", "splines::ns(bfp, df = 3):splines::ns(cholesterol, df = 3)"))
  expect_equal(g$fpi0, fit(z = mpi0$zt, pi0_model = fi)$fpi0)
  ft <- "~ splines::ns(log(bfp), df = 3)"; m$fmod <- stats::as.formula(ft)
  expect_equal(fit(m)$fpi0, fit(z = mpi0$zt, pi0_model = ft)$fpi0)
  ## pi0_model_echisq()
  set.seed(1); n <- 20000; pi1 <- plogis(-4 + rnorm(n)); pe <- 2 * pnorm(-abs(rnorm(n) + ifelse(runif(n) < pi1, rnorm(n, 0, 3), 0)))
  echisq <- 1 + pi1 * 9 + rnorm(n, 0, 0.5); me <- pi0_model_echisq(echisq, verbose = FALSE); be <- fpi0est(pe, me, verbose = FALSE)
  expect_s3_class(be$model, "fpi0_additive"); expect_identical(fpi0est(pe, again(me), verbose = FALSE)$fpi0, be$fpi0)
  fe <- "~ splines::ns(echisq, df = 3)"; re <- fpi0est(pe, z = me$zt, pi0_model = fe, verbose = FALSE)
  m2 <- me; m2$fmod <- stats::as.formula(fe); expect_equal(fpi0est(pe, m2, verbose = FALSE)$fpi0, re$fpi0)
  m2$fmod <- me$fmod; m2$fmod[[2]] <- quote(splines::ns(echisq, df = 3)); expect_s3_class(m2$fmod, "pi0_model_echisq")
  expect_equal(fpi0est(pe, m2, verbose = FALSE)$fpi0, re$fpi0)
})
