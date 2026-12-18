#' Estimate Functional Proportion of Null Tests
#'
#' @description
#' Estimates the functional proportion of null tests (pi0) by modeling
#' \eqn{P(p \ge \lambda | z) = (1 - \lambda) \pi_0(z)} across multiple lambda
#' thresholds and selecting the optimal lambda via MISE minimization.
#'
#' @details
#' \strong{Algorithm:}
#'
#' \enumerate{
#'   \item For each lambda threshold, fit \eqn{P(p \ge \lambda | z)} by maximum likelihood (see Models)
#'   \item Use the constrained link to ensure the fitted pi0 is in (0, 1)
#'   \item Select optimal lambda via MISE minimization
#' }
#'
#' \strong{Models:} When \code{constrained.p = TRUE}, we model
#' \eqn{P(p \ge \lambda | z) = (1 - \lambda) \pi_0(z)} where
#' \eqn{\pi_0(z) = \mathrm{logistic}(\eta(z))}, and fit the model by maximum
#' likelihood. For a model built by \code{\link{pi0_model}} or
#' \code{\link{pi0_model_echisq}}, \eqn{\eta} is a penalized additive model.
#' Specifically, each covariate is modeled by a cubic B-spline of its rank,
#' with a normal prior on the differences of neighboring coefficients and an
#' intercept of at most 25. This ensures that a fit with no enrichment stays
#' near pi0 = 1. The SD of the prior is estimated for each covariate by
#' restricted maximum likelihood (REML) at the selected lambda, and so an
#' uninformative covariate is shrunk toward no effect. By default
#' (\code{monotone = FALSE}), the shape of each covariate is unrestricted.
#' When \code{monotone = TRUE}, the differences are constrained to be
#' non-negative (with an SD of 1), and so pi0 is non-increasing as a
#' covariate gets stronger. If the fitted model has fewer than one non-null
#' test in total (the average of 1 - pi0 multiplied by the number of tests),
#' then pi0 is set to 1 for every test.
#' A formula that is modified or specified manually (or a
#' \code{pi0_model_echisq()} model with an annotation column) is fitted as its
#' formula with a normal prior on the contribution of each term to
#' \eqn{\eta}, where the SD of the prior is estimated for each term by REML.
#' Specifically, the columns of a term are centered and rotated to
#' uncorrelated columns with an SD of 1, and so the fit does not depend on the
#' basis or units of the term. When \code{penalized = FALSE}, the models
#' are fitted by maximum likelihood without the prior.
#' When \code{constrained.p = FALSE}, the plain logit
#' \eqn{P(p \ge \lambda | z) = \mathrm{logistic}(\eta(z))} of the model
#' formula is fitted and pi0 is capped at 1 afterwards.
#'
#' \strong{Computation:} The penalized additive model is fitted by Newton's
#' method. To reduce computation time, the model is first fitted to the number
#' of SNPs in bins of the covariates (each knot interval is divided into eight
#' bins, and the SNPs in the first knot interval are not binned). This fit is
#' then the starting value of the fit to the SNPs, and so the estimates are
#' those of the model fitted to the SNPs. When \code{binned = FALSE}, the
#' model is fitted to the SNPs only, which is slower. When
#' \code{monotone = TRUE}, the model is fitted by L-BFGS-B
#' (\code{\link[stats]{optim}}) under the constraints.
#'
#' \strong{LD:} For SNPs in linkage disequilibrium, we recommend fitting the
#' model using LD-independent SNPs (\code{indep_snps}). Alternatively, the
#' model can be fitted in folds (\code{folds}, e.g., chromosomes), where the
#' functional pi0 of each fold is estimated from the other folds. Note that
#' \code{folds} can be used with \code{indep_snps}, or with all SNPs when
#' LD-independent SNPs are not available. If the model is fitted once using
#' all SNPs, a large LD block with small p-values can be mistaken for
#' enrichment.
#'
#' \strong{Usage Patterns:}
#'
#' \strong{Pattern 1 (Recommended):} Use output from \code{\link{pi0_model}}
#' \preformatted{
#'   mpi0 <- pi0_model(z)
#'   # Clean syntax:
#'   fpi0_out <- fpi0est(p, mpi0)
#' }
#'
#' \strong{Pattern 2:} Manually specify formula and covariates
#' \preformatted{
#'   fpi0_out <- fpi0est(p, z = z_matrix, pi0_model = formula_obj)
#' }
#' Note that the formula from \code{pi0_model()} provided unchanged
#' (\code{pi0_model = mpi0$fmod}) fits the default model as in Pattern 1. A
#' formula that is modified (in \code{mpi0$fmod} or provided as
#' \code{pi0_model}) is fitted as written.
#'
#' @param p Numeric vector of p-values.
#' @param pi0_model_obj Optional list object returned by \code{\link{pi0_model}}.
#'   Must contain \code{fmod} (formula) and \code{zt} (rank-transformed covariates).
#'   If provided, \code{z} and \code{pi0_model} are extracted automatically.
#'   Default is NULL.
#' @param z Optional data frame or matrix of rank-transformed covariates.
#'   Required if \code{pi0_model_obj} is not provided. Default is NULL.
#' @param pi0_model Optional formula (as character string or formula object).
#'   Required if \code{pi0_model_obj} is not provided. Default is NULL.
#' @param indep_snps Optional independent SNPs for model fitting: a logical
#'   vector with one entry per p-value, row indices, or SNP ids matched against
#'   \code{rownames(z)}. Default is NULL (all SNPs used).
#' @param weights Optional numeric vector of weights in (0, 1], one per p-value,
#'   for the model fit. For GWAS data, this should be inverse LD scores (values
#'   above 1 are clamped to 1 with a warning). If these are available
#'   then you don't have to use the indep_snps argument, as the weights will effectively prioritize independent SNPs in the fitting process.
#' @param lambda Numeric vector of lambda thresholds in (0, 1). Default is \code{seq(0.05, 0.95, 0.05)}.
#' @param constrained.p Logical; use constrained binomial family. Default is TRUE.
#' @param monotone Logical; if TRUE, constrains the functional pi0 to be
#'   non-increasing as each covariate gets stronger (see Details), which is
#'   useful when the direction of each covariate is known. If FALSE, the
#'   penalized additive model is fitted without the shape constraint. This
#'   applies when \code{constrained.p = TRUE} and the model is built by
#'   \code{\link{pi0_model}} or \code{\link{pi0_model_echisq}} (given as
#'   \code{pi0_model_obj}). Default is FALSE.
#' @param penalized Logical; if TRUE, the model is fitted with a normal prior
#'   on its coefficients, where the SD of the prior is estimated by REML (see
#'   Details). If FALSE, the model is fitted by maximum likelihood without
#'   the prior. This applies when \code{constrained.p = TRUE}. Default is
#'   TRUE.
#' @param binned Logical; if TRUE, the penalized additive model is first
#'   fitted to binned data to reduce computation time (see Details). If
#'   FALSE, the model is fitted to the SNPs only. The estimates are the same.
#'   Default is TRUE.
#' @param tol Numeric; convergence tolerance for a model specified as a
#'   formula (fastglm). Default is 1e-9.
#' @param maxit Integer; maximum number of iterations for a model specified
#'   as a formula, which also caps fastglm's step halvings. Note that the
#'   penalized additive model is fitted by Newton's method until convergence
#'   (see Details). Default is 60.
#' @param ncores Integer; number of cores for parallel lambda fitting via
#'   \code{parallel::mclapply}. Fork-based parallelism (Unix/macOS only) -
#'   on Windows this falls back to sequential execution. Default is 1L.
#' @param verbose Logical; print progress messages. Default is TRUE.
#' @param folds Optional vector of fold labels (e.g., chromosomes), one per
#'   p-value. If given, lambda is chosen once and each fold's pi0 comes from the
#'   model refitted on the other folds, so a SNP's pi0 does not use its own
#'   p-value or its LD neighbours'. The fold models are kept with the estimates,
#'   and \code{sffdr()} with the same \code{folds} and \code{nfolds} scores each
#'   fold with its own model. Recommended with \code{sffdr(folds = )} when no
#'   LD-independent set (\code{indep_snps}) is available. Default is NULL.
#' @param nfolds Optional integer; with \code{folds}, the number of folds (the
#'   labels grouped as in \code{\link{sffdr}}). Default is NULL.
#' @param ... Additional arguments passed to \code{\link[fastglm]{fastglm}}.
#'
#' @examples
#' # Import data
#' data(bmi)
#'
#' # Separate main p-values and conditioning p-values
#' p <- sumstats$bmi
#' z <- as.matrix(sumstats[, -1])
#'
#' # Apply pi0_model to create model (uses adaptive knot selection)
#' fmod <- pi0_model(z)
#'
#' # Estimate functional pi0
#' fpi0_out <- fpi0est(p, fmod)
#' fpi0 <- fpi0_out$fpi0
#'
#' # Apply sffdr
#' sffdr_out <- sffdr(p, fpi0)
#'
#' @return An object of class \code{fpi0} (a list) containing:
#' \describe{
#'   \item{fpi0}{Numeric vector of functional pi0 estimates for each test,
#'     floored at 0.01. Tests with a missing p-value or covariate get 1. With
#'     \code{folds}, each test's estimate is from the model fitted without its
#'     fold, and the fold models are the attribute \code{"pi0_folds"}. With
#'     one covariate in the model, the covariate is the attribute
#'     \code{"surrogate"}, \code{sffdr()}'s default surrogate.}
#'   \item{tableLambda}{A data frame with one row per lambda value: the
#'     MISE, the mean fitted pi0, whether the fit converged, and whether it was
#'     chosen.}
#'   \item{MISE}{The Mean Integrated Squared Error (MISE) at each lambda.}
#'   \item{lambda}{The selected optimal lambda value.}
#'   \item{model}{The fitted model at the selected lambda (class
#'     \code{fpi0_additive} for the penalized additive model and \code{fastglm2}
#'     otherwise), where \code{predict()} gives \eqn{P(p \ge \lambda | z)}. For
#'     the penalized additive model, \code{model$sd} is the SD of the prior of
#'     each covariate (of each term for a formula).}
#' }
#'
#' @importFrom stats mad pnorm cor family predict model.matrix qnorm dnorm runif
#'   quantile na.pass optimize binomial dbinom formula fitted fitted.values
#'   gaussian median model.frame model.offset model.weights napredict
#'   delete.response terms .checkMFClasses .getXlevels dlogis plogis aggregate
#'   smooth.spline
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @export
fpi0est <- function(
  p,
  pi0_model_obj = NULL,
  z = NULL,
  pi0_model = NULL,
  indep_snps = NULL,
  weights = NULL,
  lambda = seq(0.05, 0.95, 0.05),
  constrained.p = TRUE,
  monotone = FALSE,
  penalized = TRUE,
  binned = TRUE,
  tol = 1e-9,
  maxit = 60,
  ncores = 1L,
  verbose = TRUE,
  folds = NULL,
  nfolds = NULL,
  ...
) {
  if (!is.logical(monotone) || length(monotone) != 1L || is.na(monotone)) stop("'monotone' must be TRUE or FALSE.")
  if (!is.logical(binned) || length(binned) != 1L || is.na(binned)) stop("'binned' must be TRUE or FALSE.")
  if (!is.logical(penalized) || length(penalized) != 1L || is.na(penalized)) stop("'penalized' must be TRUE or FALSE.")
  mono_dir <- NULL
  if (
    !is.null(pi0_model_obj) &&
      (is.data.frame(pi0_model_obj) || is.matrix(pi0_model_obj))
  ) {
    if (is.null(z)) {
      z <- pi0_model_obj
      pi0_model_obj <- NULL
    } else {
      stop(
        "Ambiguous input: You provided a matrix for 'pi0_model_obj' AND a 'z' argument."
      )
    }
  }

  if (!is.null(pi0_model_obj)) {
    if (
      !is.list(pi0_model_obj) || !all(c("fmod", "zt") %in% names(pi0_model_obj))
    ) {
      stop(
        "'pi0_model_obj' must be the output list from pi0_model() containing 'fmod' and 'zt'."
      )
    }

    if (is.null(z)) {
      z <- pi0_model_obj$zt
      # Strong end of each covariate: 0 for the ranks of p-values (pi0_model)
      # and 1 for the anchored ranks of expected chi-squared (pi0_model_echisq).
      # An annotation column has no anchor, and so no strong end.
      a <- pi0_model_obj$anchor
      mono_dir <- if (is.null(a)) "low" else if (length(a) && !anyNA(a)) "high" else NULL
    } else {
      warning("Both 'z' and 'pi0_model_obj' were provided. Using manual 'z'.")
    }

    # Extract Formula (pi0_model)
    if (is.null(pi0_model)) {
      pi0_model <- pi0_model_obj$fmod
    }
  }

  # A formula from pi0_model() is fitted as the default model, and a formula
  # that is modified is fitted as written
  if (is.null(pi0_model_obj) && inherits(pi0_model, "pi0_model")) mono_dir <- "low"
  if (!is.null(mono_dir) && !.is_default_formula(pi0_model)) mono_dir <- NULL

  if (is.null(z)) {
    stop(
      "Input 'z' is missing. Please provide either 'z' directly or 'pi0_model_obj'."
    )
  }

  if (!is.matrix(z) && !is.data.frame(z)) {
    stop("'z' must be a matrix or data frame.")
  }

  if (is.null(pi0_model)) {
    stop(
      "Input 'pi0_model' is missing. Please provide either 'pi0_model' directly or 'pi0_model_obj'."
    )
  }

  if (!is.numeric(p)) {
    stop("'p' must be a numeric vector of p-values.")
  }
  if (length(p) != nrow(z)) {
    stop("'p' must have one entry per row of 'z'.")
  }
  if (min(p, na.rm = TRUE) < 0 || max(p, na.rm = TRUE) > 1) {
    stop("P-values must be in [0, 1].")
  }
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != length(p)) {
      stop("'weights' must be a numeric vector with one entry per p-value.")
    }
    if (any(weights > 1, na.rm = TRUE)) {
      warning(
        "'weights' above 1 are clamped to 1: weights are expected in (0, 1], e.g. inverse LD scores, not LD scores."
      )
    }
  }
  if (
    !is.numeric(lambda) || length(lambda) == 0 || anyNA(lambda) ||
      any(lambda <= 0 | lambda >= 1)
  ) {
    stop("'lambda' must be numeric values in (0, 1).")
  }
  lambda <- sort(unique(lambda))
  if (!is.null(folds)) {
    if (length(folds) != length(p)) stop("'folds' must have one label per p-value.")
    if (!is.null(nfolds)) folds <- .group_folds(folds, nfolds)
    if (length(unique(folds[!is.na(folds)])) < 2L) stop("'folds' must have at least two distinct labels.")
  }
  train <- .train_set(indep_snps, length(p), rownames(z))

  if (verbose) {
    message("==================================================")
    message("Estimating Functional Pi0")
    message("==================================================")
  }

  # Handle missing values
  na_p <- is.na(p)
  na_z <- rowSums(is.na(z)) > 0
  valid_idx <- !na_z & !na_p

  p_valid <- p[valid_idx]
  z_valid <- z[valid_idx, , drop = FALSE]

  n_total <- length(p)
  n_valid <- sum(valid_idx)

  if (verbose && n_total != n_valid) {
    message(sprintf(
      "  Removed %d observations with missing values (%d remaining)",
      n_total - n_valid,
      n_valid
    ))
  }

  fit_idx <- train[valid_idx]

  if (!is.null(weights)) {
    fit_idx <- fit_idx & !is.na(weights[valid_idx]) & weights[valid_idx] > 0
  }

  p_fit <- p_valid[fit_idx]
  z_fit <- z_valid[fit_idx, , drop = FALSE]
  w_fit <- if (!is.null(weights)) weights[valid_idx][fit_idx] else NULL

  if (!is.null(w_fit)) {
    w_fit <- pmin(pmax(w_fit, 1e-6), 1.0)
  }

  # Provide safe explicit weights for fastglm
  w_fit_glm <- if (is.null(w_fit)) rep(1.0, length(p_fit)) else w_fit

  # Build formula for binomial regression
  fm <- formula(paste("phi", paste(pi0_model, collapse = " ")))

  # Penalized additive model (knots are placed using the training SNPs)
  mono_cols <- intersect(setdiff(all.vars(fm), "phi"), colnames(z))
  mono <- constrained.p && !is.null(mono_dir) && length(mono_cols) > 0L

  # --- Precompute design matrix (identical across all lambda values) ---
  # (not used by the penalized additive model)
  mf <- X <- NULL
  if (!mono) {
    z_fit_df <- as.data.frame(z_fit)
    z_fit_df$phi <- 0L # placeholder response
    mf <- model.frame(fm, data = z_fit_df, na.action = na.pass)
    X <- model.matrix(attr(mf, "terms"), data = mf)
  }
  fm_terms <- if (mono) stats::terms(fm) else attr(mf, "terms")
  # Precision of the prior while lambda is selected (SD of 1)
  s0 <- if (penalized) 1 else 1e-6
  # Formula: normal prior on the contribution of each term to eta. The columns
  # of a term are centered and rotated to uncorrelated columns with an SD of 1,
  # and so the fit does not depend on the basis or units of the term
  ridge <- !mono && constrained.p && penalized && attr(fm_terms, "intercept") == 1L && ncol(X) > 1L
  if (ridge) {
    asg <- attr(X, "assign"); pc <- which(asg > 0L); cn <- colnames(X); ws <- sum(w_fit_glm)
    xm <- colSums(w_fit_glm * X[, pc, drop = FALSE]) / ws
    Xc <- sweep(X[, pc, drop = FALSE], 2, xm); rot <- matrix(0, length(pc), 0L); term_r <- integer(0); term_id <- integer(0)
    for (j in unique(asg[pc])) {
      k <- which(asg[pc] == j)
      e <- eigen(crossprod(sqrt(w_fit_glm) * Xc[, k, drop = FALSE]) / ws, symmetric = TRUE)
      ok <- e$values > max(e$values, 0) * 1e-10          # Drop collinear columns
      if (!any(ok)) next
      rj <- matrix(0, length(pc), sum(ok)); rj[k, ] <- sweep(e$vectors[, ok, drop = FALSE], 2, sqrt(e$values[ok]), "/")
      rot <- cbind(rot, rj); term_id <- c(term_id, j); term_r <- c(term_r, rep(length(term_id), sum(ok)))
    }
    ridge <- ncol(rot) > 0L
  }
  if (ridge) {
    X <- NULL; Hr <- -(Xc %*% rot); Xc <- NULL
    flat_r <- function(b) n_valid * mean(stats::plogis(-(b[1] - drop(Hr %*% b[-1])))) < 1
    fit_r <- function(y, w, m, s = 1, par = NULL) .mono_newton(y, Hr, m, w, s, par = par)
    beta_r <- function(b) {
      out <- stats::setNames(numeric(length(cn)), cn); out[pc] <- drop(rot %*% b[-1]); out[-pc] <- b[1] - sum(xm * out[pc]); out
    }
    glm_r <- function(o, lam) structure(list(coefficients = beta_r(o$par), fitted.values = (1 - lam) * stats::plogis(o$par[1] - drop(Hr %*% o$par[-1])),
                                             family = constrained.binomial(1 - lam), rank = length(cn), converged = o$convergence == 0,
                                             iter = unname(o$counts[1]), message = o$message, terms = attr(mf, "terms"),
                                             xlevels = .getXlevels(attr(mf, "terms"), mf)), class = "fastglm2")
  }

  if (mono) {
    mono_d <- stats::setNames(rep(mono_dir, length(mono_cols)), mono_cols)
    zs_valid <- .mono_strong(as.data.frame(z_valid)[, mono_cols, drop = FALSE], mono_d)
    mono_n <- nrow(zs_valid)
    mono_pts <- .mono_knots(zs_valid, fit_idx, mono_n)
    zs_fit <- zs_valid[fit_idx, , drop = FALSE]; zs_valid <- NULL; mono_term <- .mono_term(mono_pts)
    cells <- .mono_cells(zs_fit, mono_pts, mono_n, w_fit_glm, G = if (binned) 8L else Inf)
    H <- if (binned) .mono_H(zs_fit, mono_pts, mono_n) else cells$H; zs_fit <- NULL    # Design matrix of the SNPs
    # pi0 = 1 for every SNP if the fit has fewer than one non-null SNP in total
    flat_of <- function(b) n_valid * mean(stats::plogis(-(b[1] - drop(H %*% b[-1])))) < 1
    # Fit by Newton's method: first to the counts in the cells, and then to the
    # SNPs starting from this fit (monotone = TRUE: L-BFGS-B)
    fit_of <- function(y, w, m, s = s0, par = NULL) {
      Nc <- if (binned) drop(rowsum(w, cells$id)) else w
      yc <- if (binned) drop(rowsum(w * y, cells$id)) / pmax(Nc, .Machine$double.xmin) else y
      if (monotone) {
        o <- .mono_fit(yc, cells$H, m, Nc, s = s, signs = TRUE, par = par)
        return(if (binned) .mono_fit(y, H, m, w, s = s, signs = TRUE, par = o$par) else o)
      }
      o <- .mono_newton(yc, cells$H, m, Nc, s, par = par)
      if (binned) .mono_newton(y, H, m, w, s, par = o$par) else o
    }
  }

  use_parallel <- ncores > 1L && .Platform$OS.type != "windows"

  if (verbose) {
    if (use_parallel) {
      message(sprintf(
        "  Fitting models across %d lambda values (ncores = %d)...",
        length(lambda),
        ncores
      ))
    } else {
      message(sprintf(
        "  Fitting models across %d lambda values...",
        length(lambda)
      ))
    }
  }

  # Fit pi0 model at a single lambda value using precomputed X
  fit_pi0_at_lambda <- function(lambda_val) {
    if (mono) return(.mono_model(fit_of(as.numeric(p_fit >= lambda_val), w_fit_glm, 1 - lambda_val), H, 1 - lambda_val,
                                 mono_pts, mono_n, mono_cols, mono_d, lambda_val, monotone))
    if (ridge) return(glm_r(fit_r(as.numeric(p_fit >= lambda_val), w_fit_glm, 1 - lambda_val), lambda_val))
    y <- as.numeric(p_fit >= lambda_val)
    fam <- if (constrained.p) {
      constrained.binomial(1 - lambda_val)
    } else {
      binomial()
    }

    rval <- suppressWarnings(
      fastglm::fastglm(
        x = X,
        y = y,
        family = fam,
        weights = w_fit_glm,
        method = 3L,
        tol = tol,
        maxit = maxit
      )
    )

    # Restore the attributes required by the custom predict.fastglm2 method
    rval$terms <- attr(mf, "terms")
    rval$xlevels <- .getXlevels(attr(mf, "terms"), mf)
    rval$call <- match.call()
    class(rval) <- "fastglm2"

    return(rval)
  }

  # Compute global pi0
  if (is.null(w_fit)) {
    pi0_global <- qvalue::pi0est(p_fit, pi0.method = "bootstrap")$pi0
  } else {
    pi0_global <- pi0est_weighted(
      p_fit,
      weights = w_fit,
      pi0.method = "bootstrap"
    )$pi0
  }

  # MISE and mean of one lambda's pi0, against the first lambda's (ref_pi0)
  ref_pi0 <- one_minus_ref <- denom <- NULL
  pi0_of <- function(fit, l) pmin(fitted.values(fit) / (1 - l), 1)
  stat_of <- function(fpi0_i) {
    # Closed-form solution for k minimizing mean((ref - k*(1-ref) - f)^2).
    # For a flat reference (pi0 = 1 at every training test), denom = 0 and k = 0
    k <- if (isTRUE(denom > 0)) mean((ref_pi0 - fpi0_i) * one_minus_ref) / denom else 0
    # Ensure k stays strictly within the [-1, 1] bounds
    k <- max(-1, min(1, k))
    phi_hat <- pmin(ref_pi0 - k * one_minus_ref, 1)
    omega <- mean((fpi0_i - phi_hat)^2)
    delta_sq <- (max(mean(fpi0_i) - pi0_global, 0))^2
    c(mise = omega + delta_sq, mean = mean(fpi0_i), conv = NA)
  }
  set_ref <- function(f) { ref_pi0 <<- f; one_minus_ref <<- 1 - f; denom <<- mean(one_minus_ref^2) }

  # Fit models across all lambda values (parallel if ncores > 1)
  fit_hat <- NULL
  if (use_parallel) {
    fits <- parallel::mclapply(
      lambda,
      fit_pi0_at_lambda,
      mc.cores = ncores
    )
    # Check for errors from mclapply
    failed <- vapply(fits, inherits, logical(1), "try-error")
    if (any(failed)) {
      warning(sprintf(
        "%d lambda fits failed in parallel; falling back to sequential.",
        sum(failed)
      ))
      for (i in which(failed)) {
        fits[[i]] <- tryCatch(
          fit_pi0_at_lambda(lambda[i]),
          error = function(e) NULL
        )
      }
    }
    set_ref(pi0_of(fits[[1]], lambda[1]))
    st <- lapply(seq_along(lambda), function(i) replace(stat_of(pi0_of(fits[[i]], lambda[i])), "conv", isTRUE(fits[[i]]$converged)))
  } else {
    # One lambda at a time: a fit is kept only while its MISE is the lowest
    best <- Inf
    st <- .lapply_pb(seq_along(lambda), function(i) {
      fit <- fit_pi0_at_lambda(lambda[i]); f <- pi0_of(fit, lambda[i])
      if (i == 1L) set_ref(f)
      s <- replace(stat_of(f), "conv", isTRUE(fit$converged))
      if (isTRUE(s[["mise"]] < best)) { best <<- s[["mise"]]; fit_hat <<- fit }
      s
    }, verbose = verbose)
  }
  mise_stats <- vapply(st, function(s) s[["mise"]], numeric(1))
  mean_fpi0 <- vapply(st, function(s) s[["mean"]], numeric(1))
  conv_lambda <- vapply(st, function(s) s[["conv"]] == 1, logical(1))

  # Select optimal lambda via closed-form MISE
  if (verbose) {
    message("  Selecting optimal lambda via MISE...")
  }

  # Guard against all-NA MISE
  min_idx <- which.min(mise_stats)
  if (length(min_idx) == 0) {
    warning("All MISE values are NA; defaulting to largest lambda.")
    min_idx <- length(lambda)
    fit_hat <- NULL
  }
  lambda_hat <- lambda[min_idx]

  if (verbose) {
    message(sprintf("  Selected lambda: %.2f", lambda_hat))
  }

  if (use_parallel) { fit_hat <- fits[[min_idx]]; fits <- NULL }
  if (is.null(fit_hat)) fit_hat <- fit_pi0_at_lambda(lambda_hat)

  # Estimate the SD of the prior of each covariate by REML at the selected lambda
  if (mono) s_hat <- rep(s0, length(mono_cols))
  if (mono && !monotone && penalized) {
    if (verbose) message("  Estimating the SD of the prior by REML...")
    y_hat <- as.numeric(p_fit >= lambda_hat); m_hat <- 1 - lambda_hat
    reml <- .mono_reml(function(s, par) fit_of(y_hat, w_fit_glm, m_hat, s, par),
                       function(b, s) { q <- stats::plogis(b[1] - drop(H %*% b[-1]))
                         .mono_info(H, w_fit_glm * m_hat * q * (1 - q)^2 / (1 - m_hat * q), s) }, mono_term, flat = flat_of)
    s_hat <- reml$s
    fit_hat <- .mono_model(reml$fit, H, 1 - lambda_hat, mono_pts, mono_n, mono_cols, mono_d, lambda_hat, monotone)
    fit_hat$reml <- reml[c("iter", "converged")]
    if (!reml$converged) warning(sprintf("The REML estimate of the SD of the prior at lambda = %.2f did not converge.", lambda_hat))
  }
  if (ridge) {                                          # the SD of the prior of each term
    if (verbose) message("  Estimating the SD of the prior by REML...")
    y_hat <- as.numeric(p_fit >= lambda_hat); m_hat <- 1 - lambda_hat
    reml <- .mono_reml(function(s, par) fit_r(y_hat, w_fit_glm, m_hat, s, par),
                       function(b, s) { q <- stats::plogis(b[1] - drop(Hr %*% b[-1]))
                         .mono_info(Hr, w_fit_glm * m_hat * q * (1 - q)^2 / (1 - m_hat * q), s) }, term_r, flat = flat_r)
    s_hat_r <- reml$s; par_r <- reml$fit$par; fit_hat <- glm_r(reml$fit, lambda_hat); fit_hat$reml <- reml[c("iter", "converged")]
    fit_hat$sd <- stats::setNames(1 / sqrt(s_hat_r), attr(fm_terms, "term.labels")[term_id])
    if (!reml$converged) warning(sprintf("The REML estimate of the SD of the prior at lambda = %.2f did not converge.", lambda_hat))
    if (!fit_hat$converged) warning(sprintf("The penalized pi0 model at lambda = %.2f did not converge: %s", lambda_hat, fit_hat$message))
  }
  if (mono) {
    fit_hat$sd <- stats::setNames(if (penalized) 1 / sqrt(s_hat) else rep(Inf, length(mono_cols)), mono_cols)
    fit_hat$fitted.values <- NULL                       # Only used to select lambda
    if (!fit_hat$converged) warning(sprintf("The %spi0 model at lambda = %.2f did not converge: %s", if (penalized) "penalized " else "", lambda_hat, fit_hat$message))
  } else attr(fit_hat$terms, ".Environment") <- topenv()      # not this frame
  if (!mono && !ridge && isFALSE(fit_hat$converged)) {
    warning(sprintf(
      "The pi0 model at lambda = %.2f did not converge in %d iterations; consider increasing 'maxit' or simplifying the model.",
      lambda_hat,
      maxit
    ))
  }

  # Predict for all valid observations (chunk-wise for large data memory safety)
  if (verbose) {
    message("  Generating predictions...")
  }

  chunk_size <- 500000
  n_valid <- nrow(z_valid)

  if (n_valid > chunk_size) {
    fpi0_pred <- numeric(n_valid)
    n_chunks <- ceiling(n_valid / chunk_size)

    for (i in seq_len(n_chunks)) {
      idx_start <- chunk_size * (i - 1) + 1
      idx_end <- min(chunk_size * i, n_valid)

      # Extract sub-matrix and match column names implicitly through data.frame
      z_chunk <- as.data.frame(z_valid[idx_start:idx_end, , drop = FALSE])

      fpi0_pred[idx_start:idx_end] <- pmin(
        predict(
          fit_hat,
          newdata = z_chunk,
          type = "response"
        ) /
          (1 - lambda_hat),
        1
      )
    }
  } else {
    fpi0_pred <- pmin(
      predict(
        fit_hat,
        newdata = as.data.frame(z_valid),
        type = "response"
      ) /
        (1 - lambda_hat),
      1
    )
  }

  # Apply floor to fpi0 predictions
  fpi0_pred <- pmax(fpi0_pred, 0.01)
  if (mono && flat_of(fit_hat$coefficients)) fpi0_pred[] <- 1
  if (ridge && flat_r(par_r)) fpi0_pred[] <- 1

  # Folds: refit at lambda_hat without each fold, keep the models for sffdr()
  pi0_folds <- NULL
  if (!is.null(folds)) {
    fv <- folds[valid_idx]; ff <- fv[fit_idx]; ids <- sort(unique(fv[!is.na(fv)]))
    y_hat <- as.numeric(p_fit >= lambda_hat)
    fam <- if (constrained.p) constrained.binomial(1 - lambda_hat) else binomial()
    if (verbose) message(sprintf("  Refitting in %d folds at lambda = %.2f...", length(ids), lambda_hat))
    fold_conv <- logical(0); fold_flat <- logical(0)
    refit <- function(f) {
      tr <- !is.na(ff) & ff != f
      if (mono) {
        # The fit without fold f (weight 0), starting from the fit to all folds
        o <- fit_of(y_hat, w_fit_glm * tr, 1 - lambda_hat, s_hat[mono_term], par = fit_hat$coefficients)
        fold_conv[as.character(f)] <<- o$convergence == 0; fold_flat[as.character(f)] <<- flat_of(o$par)
        return(o$par)
      }
      if (ridge) {
        o <- fit_r(y_hat, w_fit_glm * tr, 1 - lambda_hat, s_hat_r[term_r], par = par_r)
        fold_conv[as.character(f)] <<- o$convergence == 0; fold_flat[as.character(f)] <<- flat_r(o$par)
        return(beta_r(o$par))
      }
      g <- suppressWarnings(fastglm::fastglm(x = X[tr, , drop = FALSE], y = y_hat[tr], family = fam, weights = w_fit_glm[tr],
                                             method = 3L, tol = tol, maxit = maxit))
      fold_conv[as.character(f)] <<- isTRUE(g$converged)
      g$coefficients
    }
    tt <- fm_terms; attr(tt, ".Environment") <- topenv()                   # not this frame (every lambda's fit)
    pi0_folds <- list(labels = folds, ids = ids, coef = do.call(cbind, .lapply_pb(ids, refit, verbose = verbose)), coef_all = fit_hat$coefficients, lambda = lambda_hat,
                      terms = tt, xlevels = if (mono) NULL else .getXlevels(tt, mf), constrained = constrained.p, z = z, converged = fold_conv)
    if (mono) pi0_folds[c("mono", "pts", "n", "cols", "dir", "flat", "flat_all")] <-
      list(TRUE, mono_pts, mono_n, mono_cols, mono_d, unname(fold_flat[as.character(ids)]), flat_of(fit_hat$coefficients))
    if (ridge) pi0_folds[c("flat", "flat_all")] <- list(unname(fold_flat[as.character(ids)]), flat_r(par_r))
    if (!all(fold_conv)) warning(sprintf("The pi0 model refitted without fold(s) %s at lambda = %.2f did not converge%s.",
                                         paste(names(fold_conv)[!fold_conv], collapse = ", "), lambda_hat,
                                         if (mono || ridge) "" else sprintf(" in %d iterations; consider increasing 'maxit' or simplifying the model", maxit)))
    for (f in ids) {
      te <- which(!is.na(fv) & fv == f)
      fpi0_pred[te] <- .fpi0_of_fold(pi0_folds, f, rows = which(valid_idx)[te])
    }
  }

  # Fill results: tests with a missing p-value or covariate get fpi0 = 1
  fpi0_out <- rep(1, length(p))
  fpi0_out[valid_idx] <- fpi0_pred
  attr(fpi0_out, "pi0_folds") <- pi0_folds

  # One covariate: the default surrogate, missing values at the null end
  v <- intersect(all.vars(delete.response(fm_terms)), colnames(z))
  if (length(v) == 1L && is.numeric(s <- if (is.data.frame(z)) z[[v]] else z[, v])) {
    if (anyNA(s)) {
      r <- suppressWarnings(cor(s, fpi0_out, method = "spearman", use = "complete.obs"))
      s <- if (isTRUE(r < 0)) -s else s
      s[is.na(s)] <- Inf
    }
    attr(fpi0_out, "surrogate") <- as.numeric(s)
  }

  if (verbose) {
    message("  Done.")
    message("==================================================")
    message("")
  }
  # Return S3 object; only the chosen model is kept (each fit holds several
  # vectors of length n)
  structure(
    list(
      fpi0 = fpi0_out,
      tableLambda = data.frame(
        lambda = lambda,
        MISE = mise_stats,
        mean_fpi0 = mean_fpi0,
        converged = conv_lambda,
        chosen = lambda == lambda_hat
      ),
      MISE = mise_stats,
      lambda = lambda_hat,
      model = fit_hat
    ),
    class = "fpi0"
  )
}

## pi0 under fold k's model (k NULL: the global model), 1 for a missing covariate
.fpi0_of_fold <- function(pf, k, rows = seq_len(nrow(pf$z)), chunk_size = 500000) {
  b <- if (is.null(k)) pf$coef_all else pf$coef[, match(k, pf$ids)]; b[is.na(b)] <- 0
  out <- rep(1, length(rows)); zz <- pf$z[rows, , drop = FALSE]; ok <- which(stats::complete.cases(zz))
  if (isTRUE(if (is.null(k)) pf$flat_all else pf$flat[match(k, pf$ids)])) return(out)     # fewer than one non-null SNP
  if (isTRUE(pf$mono)) {                                # Penalized additive model
    for (i in split(ok, ceiling(seq_along(ok) / chunk_size)))
      out[i] <- pmax(pmin(.mono_pi0(pf$pts, pf$n, pf$cols, pf$dir, b, zz[i, , drop = FALSE]), 1), 0.01)
    return(out)
  }
  tt <- delete.response(pf$terms)
  for (i in split(ok, ceiling(seq_along(ok) / chunk_size))) {
    X <- model.matrix(tt, model.frame(tt, as.data.frame(zz[i, , drop = FALSE]), xlev = pf$xlevels))
    mu <- plogis(drop(X[, names(b), drop = FALSE] %*% b))
    out[i] <- pmax(pmin(if (pf$constrained) mu else mu / (1 - pf$lambda), 1), 0.01)
  }
  out
}

constrained.binomial <- function(maximum) {
  link <- structure(
    list(
      name = paste0("constrained.logit (0, ", maximum, ")"),
      linkfun = function(mu) {
        epsilon <- .Machine$double.eps
        mu <- pmax(epsilon, pmin(maximum - epsilon, mu))
        prop <- mu / maximum
        log(prop / (1 - prop))
      },
      linkinv = function(eta) {
        maximum * plogis(eta)
      },
      mu.eta = function(eta) {
        val <- maximum * dlogis(eta)
        pmax(val, .Machine$double.eps)
      },
      valideta = function(eta) TRUE
    ),
    class = "link-glm"
  )

  fam <- binomial(link)

  # Bernoulli variance: the response is 0 / 1 with mean mu (at most `maximum`).
  # Previously, mu (1 - mu / maximum) was used (up to version 1.2.5)
  fam$variance <- function(mu) {
    var <- mu * (1 - mu)
    pmax(var, 1e-10)
  }

  fam$validmu <- function(mu) all(mu >= 0) && all(mu <= maximum)
  fam$family <- paste0("constrained.binomial (0, ", maximum, ")")

  fam$d2link <- function(mu) {
    p <- mu / maximum
    (1 / (1 - p)^2 - 1 / p^2) / maximum^2
  }
  fam$d3link <- function(mu) {
    p <- mu / maximum
    (2 / (1 - p)^3 + 2 / p^3) / maximum^3
  }
  fam$d4link <- function(mu) {
    p <- mu / maximum
    (6 / (1 - p)^4 - 6 / p^4) / maximum^4
  }

  fam$dvar <- function(mu) 1 - 2 * mu
  fam$d2var <- function(mu) rep(-2, length(mu))
  fam$d3var <- function(mu) rep(0, length(mu))

  epsilon <- 1e-4
  new_init <- bquote({
    mustart <- mustart * .(maximum)
    mustart <- pmax(mustart, .(epsilon))
    mustart <- pmin(mustart, .(maximum) - .(epsilon))
  })
  fam$initialize <- as.expression(c(fam$initialize, new_init))

  fam
}

updated_fastglm <- function(
  formula,
  data,
  method = 3,
  family = gaussian(),
  weights = NULL,
  offset = NULL,
  tol = 1e-08,
  maxit = 100L,
  ...
) {
  call <- match.call()
  M <- match.call(expand.dots = FALSE)
  m <- match(
    c("formula", "data", "subset", "weights", "na.action", "offset"),
    names(M),
    0L
  )
  M <- M[c(1L, m)]
  M$drop.unused.levels <- TRUE
  M[[1L]] <- quote(stats::model.frame)
  M <- eval(M, parent.frame())
  y <- M[[1]]
  tf <- attr(M, "terms")
  X <- model.matrix(tf, M)
  weights <- as.vector(model.weights(M))
  offset <- model.offset(M)
  if (is.null(offset)) {
    offset <- rep(0, length(y))
  }
  rval <- fastglm::fastglm(
    y = y,
    x = X,
    family = family,
    method = method,
    weights = weights,
    offset = offset,
    tol = tol,
    maxit = maxit,
    ...
  )
  if (ncol(M) > 1) {
    for (i in 2:ncol(M)) {
      if (is.factor(M[, i])) {
        rval$levels[[names(M)[i]]] <- levels(M[, i])
      }
    }
  }

  rval$terms <- tf
  rval$call <- call
  rval$xlevels <- .getXlevels(tf, M)
  rval$formula <- formula
  class(rval) <- "fastglm2"
  rval
}

#' @keywords internal
#' @exportS3Method family fastglm2
# Internal S3 method for fastglm2 family extraction
family.fastglm2 <- function(object, ...) {
  object$family
}

#' @keywords internal
#' @exportS3Method predict fastglm2
# Internal S3 method for fastglm2 predictions
predict.fastglm2 <- function(
  object,
  newdata,
  type = c("link", "response"),
  na.action = na.pass,
  ...
) {
  type <- match.arg(type)
  na.act <- object$na.action
  object$na.action <- NULL

  if (missing(newdata)) {
    pred <- if (type == "link") {
      object$linear.predictors
    } else {
      fitted(object)
    }
    if (!is.null(na.act)) pred <- napredict(na.act, pred)
  } else {
    pred <- get_predict(
      object,
      newdata,
      na.action = na.action
    )
    if (type == "response") {
      pred <- family(object)$linkinv(pred)
    }
  }
  pred
}

get_predict <- function(object, newdata, na.action = na.pass, ...) {
  tt <- terms(object)
  if (missing(newdata) || is.null(newdata)) {
    if (is.null(object$fitted.values)) {
      return(object$fitted.values)
    }
  } else {
    Terms <- delete.response(tt)
    m <- model.frame(
      Terms,
      newdata,
      na.action = na.action,
      xlev = object$xlevels
    )
    if (!is.null(cl <- attr(Terms, "dataClasses"))) {
      .checkMFClasses(cl, m)
    }
    X <- model.matrix(Terms, m, contrasts.arg = object$contrasts)
    offset <- rep(0, nrow(X))
    if (!is.null(off.num <- attr(tt, "offset"))) {
      for (i in off.num) {
        offset <- offset + eval(attr(tt, "variables")[[i + 1]], newdata)
      }
    }
    if (!is.null(object$call$offset)) {
      offset <- offset + eval(object$call$offset, newdata)
    }
  }
  p <- object$rank
  ord <- colnames(X)
  if (p < ncol(X) && !(missing(newdata) || is.null(newdata))) {
    warning("prediction from a rank-deficient fit may be misleading")
  }
  beta <- object$coefficients
  beta[is.na(beta)] <- 0
  predictor <- drop(X[, ord, drop = FALSE] %*% beta[ord])
  if (!is.null(offset)) {
    predictor <- predictor + offset
  }
  if (missing(newdata) && !is.null(na.act <- object$na.action)) {
    predictor <- napredict(na.act, predictor)
  }
  predictor
}

#' @noRd
.lapply_pb <- function(X, FUN, verbose = TRUE, pb_width = 47, ...) {
  if (!verbose || length(X) == 0) {
    return(lapply(X, FUN, ...))
  }

  # Progress bar with the time left
  n <- length(X)
  t0 <- proc.time()[["elapsed"]]
  show <- function(i) {
    k <- round(pb_width * i / n)
    left <- if (i > 0 && i < n) sprintf(", about %s left  ", .time_left((proc.time()[["elapsed"]] - t0) / i * (n - i))) else strrep(" ", 24)
    cat(sprintf("\r  |%s%s| %3d%%%s", strrep("=", k), strrep(" ", pb_width - k), round(100 * i / n), left))
  }

  # Safety: If code crashes, this ends the line so the console doesn't break
  on.exit(cat("\n"))
  show(0)

  result <- vector("list", n)
  for (i in seq_len(n)) {
    result[[i]] <- FUN(X[[i]], ...)
    show(i)
  }

  # Success: cancel the safety hook and overwrite the line with spaces
  on.exit()
  cat("\r", strrep(" ", pb_width + 40), "\r", sep = "")

  result
}

.time_left <- function(s) {
  if (s < 90) sprintf("%.0f s", s) else if (s < 5400) sprintf("%.0f min", s / 60) else sprintf("%.1f h", s / 3600)
}

pi0est_weighted <- function(
  p,
  weights = NULL,
  lambda = seq(0.05, 0.95, 0.05),
  pi0.method = c("smoother", "bootstrap"),
  smooth.df = 3,
  smooth.log.pi0 = FALSE,
  ...
) {
  # 1. NA Handling
  rm_na <- !is.na(p)
  if (!is.null(weights)) {
    rm_na <- rm_na & !is.na(weights)
  }

  p <- p[rm_na]

  if (!is.null(weights)) {
    weights <- weights[rm_na]
    weights <- pmin(pmax(weights, 1e-6), 1.0)
  } else {
    weights <- rep(1.0, length(p))
  }

  pi0.method <- match.arg(pi0.method)
  m_eff <- sum(weights)
  lambda <- sort(lambda)
  ll <- length(lambda)

  if (min(p) < 0 || max(p) > 1) {
    stop("ERROR: p-values not in valid range [0, 1].")
  } else if (ll > 1 && ll < 4) {
    stop(sprintf(paste(
      "ERROR:",
      paste("length(lambda)=", ll, ".", sep = ""),
      "If length of lambda greater than 1, you need at least 4 values."
    )))
  } else if (min(lambda) < 0 || max(lambda) >= 1) {
    stop("ERROR: Lambda must be within [0, 1).")
  }

  # Vectorized weighted pi0: sort-once + cumsum + findInterval
  ord <- order(p)
  p_sorted <- p[ord]
  w_sorted <- weights[ord]
  w_cumsum <- cumsum(w_sorted)
  total_w <- w_cumsum[length(w_cumsum)]

  # For each lambda, W = sum of weights where p >= lambda
  W <- vapply(
    lambda,
    function(l) {
      i <- findInterval(l, p_sorted, left.open = TRUE)
      if (i == 0L) total_w else total_w - w_cumsum[i]
    },
    numeric(1)
  )

  pi0 <- W / (m_eff * (1 - lambda))
  pi0.lambda <- pi0

  if (ll == 1) {
    pi0 <- min(pi0, 1)
    pi0Smooth <- NULL
  } else {
    if (pi0.method == "smoother") {
      if (smooth.log.pi0) {
        pi0_log <- log(pi0)
        spi0 <- smooth.spline(lambda, pi0_log, df = smooth.df)
        pi0Smooth <- exp(predict(spi0, x = lambda)$y)
        pi0 <- min(pi0Smooth[ll], 1)
      } else {
        spi0 <- smooth.spline(lambda, pi0, df = smooth.df)
        pi0Smooth <- predict(spi0, x = lambda)$y
        pi0 <- min(pi0Smooth[ll], 1)
      }
    } else if (pi0.method == "bootstrap") {
      minpi0 <- quantile(pi0, prob = 0.1)

      mse <- (W / (m_eff^2 * (1 - lambda)^2)) *
        (1 - W / m_eff) +
        (pi0 - minpi0)^2

      pi0 <- min(pi0[mse == min(mse)], 1)
      pi0Smooth <- NULL
    } else {
      stop("ERROR: pi0.method must be one of \"smoother\" or \"bootstrap\".")
    }
  }

  if (pi0 <= 0) {
    stop(
      "ERROR: The estimated pi0 <= 0. Check that you have valid p-values or use a different range of lambda."
    )
  }

  return(list(
    pi0 = pi0,
    pi0.lambda = pi0.lambda,
    lambda = lambda,
    pi0.smooth = pi0Smooth
  ))
}
