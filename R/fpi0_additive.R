## ============================================================================
## fpi0_additive.R -- Penalized additive model for the functional pi0
##
## Default model in fpi0est(). The model is
##   P(p >= lambda | x) = (1 - lambda) * pi0(x),  pi0(x) = plogis(eta(x)),
## where eta = b0 - H(x) d is additive in the rank of each covariate. Each
## covariate is modeled by a cubic B-spline with knots on a log scale, and d
## are the differences of neighboring coefficients. A normal prior on d keeps
## a fit with no enrichment near pi0 = 1, and the SD of the prior is estimated
## for each covariate by REML.
## ============================================================================

## Covariates as ranks where small = strong
.mono_strong <- function(z, dir) {
  z <- as.data.frame(z)
  for (j in seq_along(z)) if (dir[[j]] == "high") z[[j]] <- 1 - z[[j]]
  z
}
## Knots of each covariate on a log scale (from the training SNPs)
.mono_knots <- function(zs, train, n, kmin = 1000L, top = 0.1) {
  lapply(zs, function(r) {
    rs <- sort(r[train & is.finite(r)])
    kn <- rs[min(kmin, length(rs))] * c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
    kn <- unique(c(kn[kn < top], top))
    c(log(1 / n), log(kn), 0)
  })
}
## Design matrix of the drops: for each covariate, one minus the tail sums of
## the cubic B-splines (1 at the strong end and 0 at the weak end)
.mono_H <- function(zs, pts, n, chunk_size = 500000) {
  zs <- as.data.frame(zs); N <- nrow(zs); term <- .mono_term(pts); H <- matrix(0, N, length(term))
  for (a in seq_len(ceiling(N / chunk_size))) {
    i <- ((a - 1) * chunk_size + 1):min(a * chunk_size, N)
    for (j in seq_along(pts)) {
      P <- exp(pts[[j]])
      u <- pmin(pmax(pmax(zs[[j]][i], 1 / n), P[1]), P[length(P)])
      B <- splines::bs(u, knots = P[-c(1L, length(P))], Boundary.knots = P[c(1L, length(P))], degree = 3L, intercept = TRUE)
      K <- ncol(B); C <- matrix(0, nrow(B), K); acc <- 0
      for (l in K:1) { acc <- acc + B[, l]; C[, l] <- acc }
      H[i, term == j] <- 1 - C[, -1L, drop = FALSE]
    }
  }
  H
}
## Fit the model by L-BFGS-B under the bounds b0 <= cap and d >= 0
## (monotone = TRUE). s: precision of the prior (1 / SD^2), si: ridge on b0,
## par: starting values
.mono_fit <- function(y, H, m, w, s = 1, si = 1e-6, cap = 25, signs = TRUE, par = NULL) {
  eta_of <- function(th) th[1] - drop(H %*% th[-1])
  fn <- function(th) { lq <- stats::plogis(eta_of(th), log.p = TRUE)
    -sum(w * (y * (log(m) + lq) + (1 - y) * log1p(-m * exp(lq)))) + 0.5 * si * th[1]^2 + 0.5 * sum(s * th[-1]^2) }
  gr <- function(th) { q <- stats::plogis(eta_of(th)); g <- w * (y - m * q) * (1 - q) / (1 - m * q)
    c(-sum(g) + si * th[1], drop(crossprod(H, g)) + s * th[-1]) }
  lower <- c(-Inf, rep(if (signs) 0 else -Inf, ncol(H))); upper <- c(cap, rep(Inf, ncol(H)))
  if (is.null(par)) par <- c(stats::qlogis(min(sum(w * y) / sum(w) / m, 0.999)), rep(0, ncol(H)))
  stats::optim(pmin(pmax(par, lower), upper), fn, gr, method = "L-BFGS-B", lower = lower, upper = upper,
               control = list(maxit = 5000, factr = 1e5))
}
## Information matrix of (b0, d), where W are the weights of eta
.mono_info <- function(H, W, s, si = 1e-6) {
  hw <- drop(crossprod(H, W))
  rbind(c(sum(W) + si, -hw), cbind(-hw, .wcrossprod(H, W) + diag(s, length(s))))
}
## Fit the model by Newton's method with step halving (b0 <= cap). The Fisher
## information is used if the observed information is not positive definite.
## To reduce computation time, the information matrix is reused while the
## steps converge quickly. par: starting values (NULL: no enrichment)
.mono_newton <- function(y, H, m, w, s, par = NULL, si = 1e-6, cap = 25, tol = 1e-8, maxit = 100L) {
  s <- rep_len(s, ncol(H)); conv <- FALSE; it <- 0L; R <- NULL; dq <- Inf
  th <- if (is.null(par)) c(stats::qlogis(min(sum(w * y) / sum(w) / m, 0.999)), rep(0, ncol(H))) else par
  eta <- th[1] - drop(H %*% th[-1]); q <- stats::plogis(eta)
  nll <- function(q, th) -sum(w * (y * (log(m) + log(q)) + (1 - y) * log1p(-m * q))) + 0.5 * si * th[1]^2 + 0.5 * sum(s * th[-1]^2)
  f0 <- nll(q, th)
  while (it < maxit) {
    it <- it + 1L
    r <- w * (1 - q) / (1 - m * q); g <- (y - m * q) * r
    gr <- c(-sum(g) + si * th[1], drop(crossprod(H, g)) + s * th[-1])
    if (new <- is.null(R)) {
      A <- .mono_info(H, w * q * (1 - q) * (y + (1 - y) * m * (1 - 2 * q + m * q^2) / (1 - m * q)^2), s, si)
      R <- tryCatch(chol(A), error = function(e) NULL)
      if (is.null(R)) R <- tryCatch(chol(A <- .mono_info(H, m * q * (1 - q) * r, s, si)), error = function(e) NULL)
      if (is.null(R)) break
    }
    de <- -backsolve(R, backsolve(R, gr, transpose = TRUE))
    if (th[1] >= cap && de[1] > 0) de <- c(0, -drop(chol2inv(chol(A[-1, -1, drop = FALSE])) %*% gr[-1]))   # b0 at its bound
    top <- if (de[1] > 0) (cap - th[1]) / de[1] else Inf; st <- min(1, top)
    d_eta <- de[1] - drop(H %*% de[-1]); ok <- FALSE
    for (h in 1:20) {
      th1 <- th + st * de; eta1 <- eta + st * d_eta; q1 <- stats::plogis(eta1); f1 <- nll(q1, th1)
      if (ok <- is.finite(f1) && f1 - f0 <= 1e-12 * (abs(f0) + 1)) break
      st <- st / 2
    }
    if (!ok) { if (new) break; R <- NULL; next }                       # Retry with a new information matrix
    dq1 <- max(abs(q1 - q)); conv <- dq1 < tol && st < top             # Not converged at the bound of b0
    if (st < 1 || dq1 > dq / 10) R <- NULL
    th <- th1; eta <- eta1; q <- q1; f0 <- f1; dq <- dq1
    if (conv) break
  }
  list(par = th, value = f0, counts = c(`function` = it, gradient = it), convergence = as.integer(!conv),
       message = if (conv) "converged" else "Newton's method did not converge")
}
## Covariate of each column of the design matrix
.mono_term <- function(pts) rep(seq_along(pts), lengths(pts) + 1L)
## Group the training SNPs into cells of the covariates to reduce computation
## time. Each knot interval is divided into G bins, and the SNPs in the first
## knot interval are not binned (G = Inf: each SNP is a cell)
.mono_cells <- function(zs, pts, n, w, G = 8L) {
  zs <- as.data.frame(zs)
  if (!is.finite(G)) return(list(id = seq_len(nrow(zs)), N = w, H = .mono_H(zs, pts, n)))
  id <- rep(1L, nrow(zs)); U <- vector("list", length(pts)); solo <- rep(FALSE, nrow(zs))
  for (j in seq_along(pts)) {
    P <- exp(pts[[j]]); L <- length(P)
    U[[j]] <- pmin(pmax(pmax(zs[[j]], 1 / n), P[1]), P[L])
    edges <- c(rep(P[-L], each = G) + rep(diff(P), each = G) * (seq_len(G) - 1) / G, P[L])
    k <- (id - 1) * as.numeric((L - 1L) * G) + findInterval(U[[j]], edges, all.inside = TRUE)
    id <- match(k, unique(k)); solo <- solo | U[[j]] < P[2L]
  }
  if (any(solo)) { id[solo] <- max(id) + seq_len(sum(solo)); id <- match(id, unique(id)) }
  N <- drop(rowsum(w, id))
  Uc <- as.data.frame(lapply(U, function(u) drop(rowsum(w * u, id)) / N))
  list(id = id, N = unname(N), H = .mono_H(Uc, pts, n))
}
## Estimate the SD of the prior of each covariate by REML using the
## Fellner-Schall update (Wood and Fasiolo, 2017), where s = 1 / SD^2. The
## update starts at the smallest SD, where a covariate with no enrichment
## stays. A covariate that stays there is updated again from the largest SD
## (otherwise, a few strongly enriched SNPs can be missed), and this estimate
## is used if its restricted likelihood is higher by more than 0.1 (a smaller
## difference is a tie). Such an update is stopped early if it converges by
## the rule of mgcv and is not higher.
.mono_reml <- function(fit, info, term, range = 10^c(-1.75, 2.75), tol = 1e-3, maxit = 200L, flat = NULL) {
  Kj <- tabulate(term)
  # REML score of each covariate and the restricted likelihood
  score_of <- function(o, s) {
    R <- tryCatch(chol(info(o$par, s[term])), error = function(e) NULL)
    if (is.null(R)) return(NULL)
    edf <- Kj - s * drop(rowsum(diag(chol2inv(R))[-1], term)); ss <- drop(rowsum(o$par[-1]^2, term))
    list(edf = edf, ss = ss, score = edf - s * ss, tol = tol * (edf + s * ss + 1),
         rl = -o$value + 0.5 * sum(Kj * log(s)) - sum(log(diag(R))))
  }
  run <- function(s, rl0 = -Inf) {
    o <- NULL; conv <- FALSE; k <- NULL; rl <- numeric(0); step <- Inf
    for (it in seq_len(maxit)) {
      o <- fit(s[term], o$par); k <- score_of(o, s)
      if (is.null(k)) break
      if (it == 1L && !is.null(flat) && flat(o$par)) { conv <- TRUE; break }
      rl[it] <- k$rl
      if (it > 4L && step < 0.05 && max(abs(diff(rl[(it - 3L):it]))) < 0.1 && k$rl <= rl0 + 0.1) break
      todo <- abs(k$score) > k$tol & !(s >= range[2] & k$score > 0) & !(s <= range[1] & k$score < 0)
      if (!any(todo)) { conv <- TRUE; break }
      s1 <- s; s1[todo] <- pmin(pmax(k$edf[todo] / k$ss[todo], range[1]), range[2])
      step <- max(abs(log(s1 / s))); s <- s1
      if (it == maxit) { o <- fit(s[term], o$par); k <- score_of(o, s) }
    }
    list(s = s, fit = o, iter = it, converged = conv, rl = if (is.null(k)) -Inf else k$rl)
  }
  a <- run(rep(range[2], length(Kj)))
  for (j in which(a$s >= range[2])) {                 # Update from the largest SD
    if (a$s[j] < range[2]) next
    b <- run(replace(a$s, j, range[1]), a$rl)
    if (b$rl > a$rl + 0.1) a <- b
  }
  a
}
## Fitted model (the fitted values are only used to select lambda)
.mono_model <- function(o, H, m, pts, n, cols, dir, lambda, monotone) {
  structure(list(coefficients = o$par, fitted.values = m * stats::plogis(o$par[1] - drop(H %*% o$par[-1])),
                 converged = o$convergence == 0, message = o$message, iter = unname(o$counts[1]), pts = pts, n = n,
                 cols = cols, dir = dir, lambda = lambda, monotone = monotone), class = "fpi0_additive")
}
## eta and pi0 at new covariates, where b = (b0, d) are the coefficients
.mono_eta <- function(pts, n, cols, dir, b, z) {
  z <- as.data.frame(z)[, cols, drop = FALSE]
  b[1] - drop(.mono_H(.mono_strong(z, dir), pts, n) %*% b[-1])
}
.mono_pi0 <- function(...) stats::plogis(.mono_eta(...))

#' @exportS3Method predict fpi0_additive
# Returns P(p >= lambda | z) for type = "response" or eta for type = "link"
predict.fpi0_additive <- function(object, newdata, type = c("response", "link"), ...) {
  type <- match.arg(type)
  e <- .mono_eta(object$pts, object$n, object$cols, object$dir, object$coefficients, newdata)
  if (type == "link") e else (1 - object$lambda) * stats::plogis(e)
}
