#' Surrogate Functional False Discovery Rate Analysis
#'
#' @description
#' Estimate functional p-values, q-values, and local false discovery rates (lfdr)
#' for GWAS data leveraging summary statistics from related traits. Functional p-values map from the
#' functional q-value (FDR-based measure) to a p-value for type I error rate control,
#' accounting for pleiotropy that impacts the prior probability of
#' association.
#'
#' @details
#' The surrogate functional FDR (sfFDR) methodology extends the functional FDR
#' framework to leverage multiple informative variables (e.g., functional annotations,
#' GWAS summary statistics) for increased power while controlling
#' false discovery rates.
#'
#' Workflow:
#'
#' \enumerate{
#'   \item Estimate functional pi0 (proportion of nulls) using \code{\link{fpi0est}}
#'   \item Call \code{sffdr()} with p-values and estimated functional pi0
#'   \item Use returned functional p-values/q-values/local FDRs for significance testing
#' }
#'
#' Surrogate Variable:
#' If not specified, the surrogate is the covariate of the functional pi0 model
#' when it has one (\code{\link{fpi0est}} attaches it to its estimates), and the
#' estimated functional pi0 otherwise: the pi0 compresses several covariates
#' into one.
#'
#' Weights and LD:
#' The joint density is estimated over all tested SNPs, which is the set the
#' functional p-values count errors in, so \code{sffdr()} no longer reweights
#' it. Inverse-LD weights change the density to that of independent signals;
#' because associated SNPs have larger LD scores, this biases the local FDR
#' (conservative with inverse-LD weights, anti-conservative with weights that
#' are larger at associated SNPs). LD scores carry information about
#' association, so their place is the functional pi0 model, as a covariate
#' (see the vignette); as inverse weights they remain available in
#' \code{\link{pi0_model}} and \code{\link{fpi0est}} in place of an LD-pruned
#' training set.
#'
#' LD and the functional pi0:
#' In GWAS, SNPs are often correlated due to linkage disequilibrium (LD). We
#' recommend estimating the functional pi0 using LD-independent SNPs
#' (\code{indep_snps} in \code{\link{pi0_model}} and \code{\link{fpi0est}})
#' and cross-fitting the density by chromosome (\code{folds}). Alternatively,
#' the functional pi0 can be estimated in the same folds
#' (\code{fpi0est(folds = )}), where the functional pi0 of each chromosome is
#' estimated from the other chromosomes. If the functional pi0 model is fitted
#' once using all SNPs, a large LD block with small p-values can be mistaken
#' for enrichment, and the entire block may then be significant.
#'
#' Constant functional pi0:
#' If \code{fpi0} is constant and no \code{surrogate} is specified, there is
#' no information to reorder the tests. Thus, the functional p-values are the
#' p-values, and the functional q-values and local FDRs are those of
#' \code{\link[qvalue]{qvalue}} at that pi0.
#'
#' Normalization:
#' The density in each surrogate bin is normalized to integrate to one over the
#' p-values before monotonicity is enforced. Note that the fitted density does
#' not integrate to one at the two ends of the surrogate variable, and versions
#' before 1.3.0 did not apply this normalization.
#'
#' Perfect-LD copies:
#' SNPs with identical p-values are copies of one signal (perfect LD). Each
#' set of copies contributes one point to the density fit, and the density is
#' then evaluated for every SNP, so copies do not narrow the effective window
#' in the tail (which inflated functional p-values below 1e-3 before 1.1.4).
#' Rounded p-values tie between unrelated SNPs too, almost only in the bulk
#' of the distribution where values are dense per significant digit, and
#' collapsing those would distort the density; so identical p-values count as
#' copies only when they are at least half as common below p = 0.023 as above
#' it, which holds for LD copies and fails for rounding. The window itself
#' spans about 5,000 of the rows the density is fitted on; see
#' \code{\link{kernelEstimator}}.
#'
#' Interpretation note: Functional p-values reflect the global ranking of all
#' SNPs by the functional local FDR. A SNP with a small functional p-value but
#' large flfdr (> 0.5) has weak individual evidence but ranks favorably
#' relative to null SNPs. This happens when there is strong prior evidence (fpi0) of the SNP
#' being non-null. Thus, users should also consider flfdr (and fqvalues) alongside fpvalues
#' when assessing individual SNP evidence. SNPs with flfdr > 0.5 should
#' be interpreted cautiously regardless of their functional p-value.
#' Note that the functional p-values control the type I error rate across all
#' tests, and not within values of the surrogate variable. Thus, for a trait
#' with little or no signal, noise in the estimated density determines which
#' surrogate bins are ranked first, and significant tests below genome-wide
#' significance can concentrate at the two ends of the surrogate variable.
#'
#' Cross-fitting: when the number of effective tests is much smaller than the
#' number of SNPs (e.g., imputed data), set \code{folds} to the chromosome
#' labels to obtain calibrated functional p-values from leave-one-chromosome-out
#' fits (cross-fitting as in Liley and Wallace, 2021); \code{nfolds}
#' groups the chromosomes into fewer folds. Each fold refits the density's
#' tail (p < 0.1), where a fold's own SNPs move the fit; the bulk above it is
#' one fit on every SNP. Without an LD-pruned set for the pi0 model, estimate
#' pi0 in the same folds (\code{fpi0est(folds = )}): each fold is then scored
#' with the pi0 model fitted without it, which gives every SNP its pi0 and,
#' unless \code{surrogate} is given, its surrogate rank (the tail is refitted
#' on those ranks, the bulk is one fit on the global model's). A SNP beyond
#' the smallest p-value of the other folds, where the fit has no data, is
#' ranked by its own p-value:
#' its bin's local FDR at that edge, falling in proportion to p. The local FDR
#' returned for such a SNP is its bin's local FDR at that edge. The functional
#' q-values are calculated from the cross-fitted functional p-values using
#' \code{\link[qvalue]{qvalue}}.
#'
#' @param p.value Numeric vector of p-values to analyze, in [0, 1]. Exact
#'   zeros are clamped to the smallest positive double with a warning;
#'   negative values are an error.
#' @param fpi0 Numeric vector of functional pi0 estimates, obtained
#'   from \code{\link{fpi0est}}. Values must be in [0, 1]. From
#'   \code{fpi0est(folds = )} it carries the fold models, which the
#'   cross-fitting uses (give the same \code{folds} and \code{nfolds}).
#' @param surrogate Optional numeric vector (same length as \code{p.value}) used
#'   as a surrogate variable for compression. If NULL (default), the pi0
#'   model's covariate when it has one, else \code{fpi0} (with pi0 estimated
#'   in folds, each fold's model's pi0). With \code{folds}, a surrogate given
#'   here is used in every fold, so it must not be fitted on the p-values.
#' @param weights Ignored, with a warning (kept for compatibility with sffdr
#'   1.1.2); see Details.
#' @param epsilon Numeric; lower bound for p-value clamping during density estimation.
#'   Default is \code{.Machine$double.xmin}.
#' @param nn Numeric; nearest-neighbor bandwidth for \code{\link{kernelEstimator}},
#'   a fraction of the rows the density is fitted on. If NULL (default), the
#'   window spans ~5000 of those rows. With \code{folds}, \code{"cv"} chooses
#'   among 1/4, 1/2, 1, 2 and 4 times that window by the held-out
#'   log-likelihood of the tail (p < 0.023) on the left-out folds, kept as the
#'   attribute \code{"nn"} of the result.
#' @param monotone Logical; if TRUE, enforces monotonicity of the estimated density with respect to p-values within bins of the surrogate variable. Default is TRUE.
#'   With \code{folds}, the running minimum is always used, and so \code{monotone = FALSE} and \code{monotone_method = "pava"} are not used (a warning is given).
#' @param monotone_method Character; method for enforcing monotonicity. Options are "min" (running minimum) or "pava" (Pool Adjacent Violators Algorithm). Default is "min".
#'   We do not recommend "pava" for GWAS data sets due to LD, but it may be better for expression data.
#' @param fp_ties Logical; whether to break ties in functional p-values using the
#'   original p-value ordering. Default is TRUE. Not used with \code{folds}.
#' @param seed Integer; random seed for reproducibility of rank tie-breaking,
#'   the jitter and the null downsampling in the density fit. Default is 2026.
#' @param keep_fit Logical; if TRUE, the fitted density surface and the
#'   surrogate bins are kept in the result (element \code{fit}). Default is
#'   FALSE; it does not change any other element of the result. Note that
#'   no density is fitted for a constant \code{fpi0} without a
#'   \code{surrogate} (see Details).
#' @param folds Optional vector of fold labels (e.g., chromosomes), one per SNP.
#'   If given, the density's tail (p < 0.1) is refitted leave-one-fold-out and
#'   each SNP is scored on the fit that did not see its fold; \code{fpvalues} are then calibrated
#'   when the number of effective tests is much smaller than the number of
#'   SNPs. Default is NULL (no cross-fitting).
#' @param nfolds Optional integer; with \code{folds}, the number of folds to
#'   use: the labels are grouped into \code{nfolds} folds of similar size,
#'   whole labels (chromosomes) kept together. Default is NULL (one fold per
#'   label).
#' @param ncores Integer; number of cores for fitting folds in parallel
#'   (\code{parallel::mclapply}; not on Windows). Default is 1.
#' @param verbose Logical; print progress messages. Default is TRUE.
#' @param ... Additional arguments passed to \code{\link{kernelEstimator}}.
#'
#' @return
#' An S3 object of class \code{"sffdr"} containing:
#' \item{call}{The function call.}
#' \item{pvalues}{The p-values as analysed (exact zeros clamped).}
#' \item{fpvalues}{Functional p-values.}
#' \item{fqvalues}{Functional q-values.}
#' \item{flfdr}{Functional local false discovery rates.}
#' \item{fpi0}{Functional pi0 estimates.}
#' \item{fx}{Joint density estimates at observed (p-value, surrogate) pairs.}
#' \item{fit}{With \code{keep_fit = TRUE}: the fitted surface (the locfit
#'   object), the surrogate ranks, their bins and the inputs.}
#' \item{folds}{The fold labels used, if given (\code{fpvalues},
#'   \code{fqvalues}, \code{flfdr} and \code{fx} are then the cross-fitted
#'   values).}
#'
#' @examples
#' \dontrun{
#' # Import data
#' data(bmi)
#'
#' # Separate main p-values and conditioning p-values
#' p <- sumstats$bmi
#' z <- as.matrix(sumstats[, -1])
#'
#' # Apply pi0_model to create model
#' # (note: use indep_snps argument to specify independent SNPs for training)
#' fmod <- pi0_model(z)
#'
#' # Estimate functional pi0
#' # (note: use indep_snps argument to specify independent SNPs for training)
#' fpi0_out <- fpi0est(p, fmod)
#' fpi0 <- fpi0_out$fpi0
#'
#' # Apply sffdr
#' sffdr_out <- sffdr(p, fpi0)
#'
#' # Plot significance results
#' plot(sffdr_out)
#'
#' # Extract functional quantities
#' fp <- sffdr_out$fpvalues
#' fq <- sffdr_out$fqvalues
#' flfdr <- sffdr_out$flfdr
#'
#' # Cross-fit by chromosome (recommended for imputed data); nfolds = 5 groups
#' # the chromosomes into five folds
#' sffdr_cv <- sffdr(p, fpi0, folds = chr)
#' }
#'
#' @author Andrew J. Bass
#' @seealso \code{\link{fpi0est}}, \code{\link{plot.sffdr}}, \code{\link{kernelEstimator}}
#' @keywords sffdr
#' @aliases sffdr
#' @export
sffdr <- function(
  p.value,
  fpi0,
  surrogate = NULL,
  weights = NULL,
  epsilon = .Machine$double.xmin,
  nn = NULL,
  monotone = TRUE,
  monotone_method = c("min", "pava"),
  fp_ties = TRUE,
  seed = 2026,
  keep_fit = FALSE,
  folds = NULL,
  nfolds = NULL,
  ncores = 1L,
  verbose = TRUE,
  ...
) {
  if (verbose) {
    message("==================================================")
    message(sprintf(
      "Running sfFDR Analysis (v%s)",
      utils::packageVersion("sffdr")
    ))
    message("==================================================")
  }

  # Set random seed for reproducibility
  if (!is.null(seed)) {
    withr::local_seed(seed)
  }
  cl <- match.call()

  # Input validation
  n <- length(p.value)
  monotone_method <- match.arg(monotone_method, c("min", "pava"))

  if (!is.numeric(p.value)) {
    stop("'p.value' must be a numeric vector.")
  }

  if (!is.numeric(fpi0)) {
    stop("'fpi0' must be a numeric vector.")
  }

  if (length(fpi0) != n) {
    stop("Length of 'fpi0' must match 'p.value'.")
  }

  if (!is.null(surrogate) && length(surrogate) != n) {
    stop("Length of 'surrogate' must match 'p.value'.")
  }

  if (any(p.value < 0, na.rm = TRUE)) {
    stop("Found p-values < 0: 'p.value' must hold p-values, not log p-values.")
  }

  if (any(p.value > 1, na.rm = TRUE)) {
    stop("Found p-values > 1.")
  }

  if (any(p.value == 0, na.rm = TRUE)) {
    warning("Found p-values equal to 0. Clamping to the smallest positive double.")
    p.value <- pmax(p.value, .Machine$double.xmin, na.rm = FALSE)
  }

  if (any(fpi0 < 0 | fpi0 > 1, na.rm = TRUE)) {
    stop("'fpi0' values must be in [0, 1].")
  }

  # From fpi0est(): the fold models, and the surrogate for one covariate
  pi0_folds <- attr(fpi0, "pi0_folds")
  if (is.null(surrogate)) surrogate <- attr(fpi0, "surrogate")
  attr(fpi0, "pi0_folds") <- NULL
  attr(fpi0, "surrogate") <- NULL

  if (identical(nn, "cv") && is.null(folds)) {
    stop("nn = \"cv\" needs 'folds'.")
  }

  # Handle NAs: identify valid indices, compute on valid subset, map back
  valid <- !is.na(p.value) & !is.na(fpi0)
  if (!is.null(surrogate)) {
    valid <- valid & !is.na(surrogate)
  }

  if (!any(valid)) {
    stop("No non-NA observations.")
  }

  # Work on valid subset
  p_valid <- p.value[valid]
  fpi0_valid <- fpi0[valid]
  n_valid <- sum(valid)

  # Weights no longer enter the density: it is estimated over all tested SNPs
  if (!is.null(weights)) {
    warning(
      "sffdr: 'weights' are ignored; the density is estimated over all tested SNPs. ",
      "Use 'weights' in pi0_model() and fpi0est(), or include the LD score as a covariate."
    )
  }

  # Set surrogate variable
  if (verbose) {
    message("  Transforming surrogate variable...")
  }

  surrogate_var <- if (is.null(surrogate)) fpi0_valid else surrogate[valid]

  # A constant functional pi0 with no surrogate variable has no information to
  # reorder the tests, and so the functional p-values are the p-values
  flat <- .is_constant(fpi0_valid) && .is_constant(surrogate_var)
  if (flat && is.null(folds)) return(.flat_out(cl, p.value, fpi0, valid, verbose = verbose))

  # Cross-fit by fold (Liley and Wallace 2021)
  if (!is.null(folds)) {
    if (length(folds) != n) stop("'folds' must have one label per SNP.")
    if (!is.null(nfolds)) folds <- .group_folds(folds, nfolds)
    if (!is.null(pi0_folds) && !identical(as.vector(pi0_folds$labels), as.vector(folds))) {
      stop("'fpi0' was estimated in other folds: give sffdr() the 'folds' and 'nfolds' given to fpi0est().")
    }
    if (flat) return(.flat_out(cl, p.value, fpi0, valid, folds = folds, verbose = verbose))
    if (!monotone || monotone_method != "min") {
      warning(
        "sffdr: 'monotone' and 'monotone_method' are not used with 'folds'. ",
        "The cross-fitted density always uses the running minimum."
      )
    }
    if (verbose) message("  Cross-fitting by fold...")
    sv <- NULL
    if (is.null(pi0_folds) || !is.null(surrogate)) { sv <- rep(NA_real_, n); sv[valid] <- surrogate_var }   # else each fold's pi0
    nn_cv <- if (identical(nn, "cv")) .cv_nn(p.value, fpi0, sv, folds, ncores = ncores, seed = seed, epsilon = epsilon, verbose = verbose,
                                             pi0_folds = pi0_folds, ...)
    cv <- .sffdr_cross(p.value, fpi0, sv, folds, ncores = ncores, verbose = verbose, seed = seed, nn = if (is.null(nn_cv)) nn else nn_cv, epsilon = epsilon,
                       pi0_folds = pi0_folds, ...)
    cv <- .merge_folds(list(cv), p.value)
    if (verbose) { message("  Done."); message("==================================================") }
    return(structure(list(call = match.call(), pvalues = p.value, fpvalues = cv$fpvalues, fqvalues = cv$fqvalues,
                          flfdr = cv$flfdr, fpi0 = fpi0, fx = cv$fx, folds = folds), class = "sffdr", nn = nn_cv))
  }

  # Rank-transform surrogate to percentile scale
  z <- rank(surrogate_var, ties.method = "random") / n_valid

  # Perfect-LD copies (SNPs with identical p-values) carry one point each in
  # the density fit; the density is then evaluated for every SNP. Ties that
  # come from rounded p-values are left alone (see .ld_copies).
  copies <- .ld_copies(p_valid)
  if (verbose && any(copies)) {
    message(sprintf(
      "  %d SNPs share their p-value with another SNP (%d below p = 0.023); the density is fitted on %d distinct rows...",
      sum(copies),
      sum(copies & p_valid < pnorm(-2)),
      n_valid - sum(copies)
    ))
  }

  # Fit joint density
  if (verbose) {
    message("  Fitting kernel density...")
  }

  xp <- cbind(z, p_valid)
  kd <- kernelEstimator(
    x = if (any(copies)) xp[!copies, , drop = FALSE] else xp,
    eval.points = xp,
    nn = nn,
    epsilon = epsilon,
    weights = NULL,
    verbose = verbose,
    ...
  )
  fx_valid <- pmax(kd$fx, .Machine$double.xmin)

  # Normalize the density within each surrogate bin (~1,000 SNPs per bin)
  n_bins <- as.integer(max(10, min(1000, floor(n_valid / 1000))))
  groups <- as.integer(cut(z, breaks = n_bins, labels = FALSE))
  fx_valid <- fx_valid / .bin_areas(attr(kd, "lfit"), z, groups, p_min = min(p_valid))[groups]

  if (monotone) {
    if (verbose) {
      msg <- sprintf(
        "  Enforcing conditional monotonicity using the '%s' method...",
        monotone_method
      )
      message(msg)
    }

    if (verbose) {
      message(sprintf(
        "    Dividing data into %d conditional surrogate bins...",
        n_bins
      ))
    }

    ord <- order(groups, p_valid)

    # Route to the appropriate C++ engine based on user choice
    if (monotone_method == "min") {
      smoothed_fx <- monoSmooth_conditional(
        pvalue = p_valid[ord],
        density = fx_valid[ord],
        group = groups[ord]
      )
    } else {
      smoothed_fx <- monoSmooth_pava(
        pvalue = p_valid[ord],
        density = fx_valid[ord],
        group = groups[ord]
      )
    }

    # Invert the order to map back to valid subset
    fx_valid[ord] <- smoothed_fx
  }

  # Compute functional local FDR
  if (verbose) {
    message("  Computing functional local FDRs...")
  }

  lfdr_valid <- pmin(fpi0_valid / fx_valid, 1)

  # Compute functional p-values and q-values
  if (verbose) {
    message("  Computing functional p-values and q-values...")
  }

  fpq <- if (!fp_ties) {
    fpvalues(lfdr_valid)
  } else {
    fpvalues(lfdr_valid, p_valid)
  }

  if (verbose) {
    message("  Done.")
    message("==================================================")
    message("")
  }

  # Map back to full length, NAs for invalid positions
  fpvalues_out <- rep(NA_real_, n)
  fqvalues_out <- rep(NA_real_, n)
  flfdr_out <- rep(NA_real_, n)
  fx_out <- rep(NA_real_, n)

  fpvalues_out[valid] <- fpq$fp
  fqvalues_out[valid] <- fpq$fq
  flfdr_out[valid] <- lfdr_valid
  fx_out[valid] <- fx_valid

  # Return results
  out <- list(
    call = match.call(),
    pvalues = p.value,
    fpvalues = fpvalues_out,
    fqvalues = fqvalues_out,
    flfdr = flfdr_out,
    fpi0 = fpi0,
    fx = fx_out
  )

  # The fitted surface and the surrogate bins (keep_fit)
  if (keep_fit) {
    out$fit <- list(
      lfit = attr(kd, "lfit"),
      z = z,
      groups = groups,
      n_bins = n_bins,
      p = p_valid,
      fpi0 = fpi0_valid,
      surrogate = surrogate_var,
      fx = fx_valid,
      lfdr = lfdr_valid,
      valid = valid
    )
  }

  structure(out, class = "sffdr")
}

## Standard analysis for a constant functional pi0 and no surrogate variable:
## the functional p-values are the p-values
.is_constant <- function(x) length(x) > 0L && all(x == x[1L])
.flat_sffdr <- function(p, pi0) {
  fq <- tryCatch(qvalue::qvalue(p, pi0 = pi0, lfdr.out = FALSE)$qvalues,
                 error = function(e) pmin(pi0 * stats::p.adjust(p, method = "BH"), 1))
  lfdr <- tryCatch(qvalue::lfdr(p, pi0 = pi0), error = function(e) rep(NA_real_, length(p)))
  list(fp = p, fq = fq, lfdr = lfdr, fx = pi0 / pmax(lfdr, .Machine$double.xmin))
}
.flat_out <- function(cl, p.value, fpi0, valid, folds = NULL, verbose = FALSE) {
  fl <- .flat_sffdr(p.value[valid], fpi0[valid][1L])
  full <- function(x) { out <- rep(NA_real_, length(p.value)); out[valid] <- x; out }
  if (verbose) { message("  Done."); message("==================================================") }
  out <- list(call = cl, pvalues = p.value, fpvalues = full(fl$fp), fqvalues = full(fl$fq), flfdr = full(fl$lfdr), fpi0 = fpi0, fx = full(fl$fx))
  if (!is.null(folds)) out$folds <- folds
  structure(out, class = "sffdr")
}

## SNPs whose p-value is shared with an earlier SNP: perfect-LD copies, which
## tie as often in the tail (p < 0.023, the rows the density is fitted on
## without downsampling) as in the bulk. Rounded p-values tie between
## unrelated SNPs, almost only in the bulk where values are dense per digit;
## collapsing those would move mass out of the bulk and onto other SNPs'
## surrogate values, so when ties are less than half as common in the tail as
## in the bulk nothing is collapsed.
.ld_copies <- function(p) {
  dup <- duplicated(p)
  if (!any(dup)) {
    return(dup)
  }
  tied <- dup | duplicated(p, fromLast = TRUE)
  tail <- p < pnorm(-2)
  if (sum(tied & tail) < 20 || sum(tied) > 20 * sum(tied & !dup)) {
    return(rep(FALSE, length(p)))                     # nothing to gain / coarse rounding
  }
  if (sum(!tail) >= 100 && mean(tied[tail]) < 0.5 * mean(tied[!tail])) {
    return(rep(FALSE, length(p)))                     # ties by rounding
  }
  dup
}

#' @importFrom qvalue qvalue pi0est
#' @importFrom locfit locfit lp rbox
#' @importFrom splines ns
#' @useDynLib sffdr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL
