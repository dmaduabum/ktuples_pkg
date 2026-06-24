#' Precompute design sensitivity for a given set of k values
#'
#' Call this once before any simulation loop and pass the result into
#' \code{calcQuants} to avoid recomputing for each stratum.
#'
#' @param k_list Integer vector of match sizes to evaluate (k >= 3).
#' @param n Number of Monte Carlo samples. Default 100000.
#' @param tau Treatment effect size. Default 1/2.
#' @param trim Trimming parameter for Huber M-statistic. Default 2.
#' @param tol Tolerance for uniroot. Default 1e-5.
#' @param interval Interval passed to uniroot for root-finding. Default c(3, 6).
#'
#' @return Named numeric vector of design sensitivity values, one per k.
#' @export
precompute_design_sens <- function(k_list, n = 100000, tau = 1/2,
                                   trim = 2, tol = 1e-5, interval = c(3, 6)) {
  setNames(
    sapply(k_list, function(ki) {
      cat("  Precomputing design sensitivity for k =", ki, "...\n")
      set.seed(64)
      uniroot(design_sens_k, interval = interval,
              k = ki, n = n, tau = tau, trim = trim, tol = tol)$root
    }),
    as.character(k_list)
  )
}


#' Compute matching quantities for k-tuples design comparison
#'
#' For a given stratum with mt_st treated and mc_st control units, computes
#' key quantities across one or more values of k to inform the choice of k.
#'
#' @param mt_st Number of treated units in the stratum.
#' @param k Integer or integer vector of match sizes to evaluate (k >= 3).
#' @param mc_st Number of control units in the stratum.
#' @param sigmasq Estimated outcome variance, used to compute variance of the
#'   ATE estimator.
#' @param compute_design_sens Logical. If TRUE, computes design sensitivity via
#'   uniroot for each k (slow). If FALSE, looks up from \code{design_sens_precomp}.
#'   Default TRUE.
#' @param design_sens_precomp Named numeric vector of precomputed design
#'   sensitivity values, one per k, as returned by \code{precompute_design_sens}.
#'   Only used when \code{compute_design_sens = FALSE}.
#' @param design_sens_n Number of Monte Carlo samples for design sensitivity
#'   computation. Default 100000.
#' @param design_sens_tau Treatment effect size used in design sensitivity
#'   computation. Default 1/2.
#' @param design_sens_trim Trimming parameter for design sensitivity. Default 2.
#' @param design_sens_tol Tolerance for uniroot. Default 1e-5.
#' @param design_sens_interval Interval passed to uniroot for root-finding.
#'   Default c(3, 6).
#'
#' @return Named list with elements:
#'   \code{b_st} number of (k-1):1 majority-treated matches,
#'   \code{bstar_st} number of 1:(k-1) majority-control matches,
#'   \code{mtstar_st} total treated units used,
#'   \code{mcstar_st} total control units used,
#'   \code{effSample} effective sample size for the ATE estimand,
#'   \code{varATE_st} variance of the ATE estimator for the stratum,
#'   \code{designSens} design sensitivity value(s), one per k.
#' @noRd
calcQuants <- function(mt_st, k, mc_st, sigmasq,
                       compute_design_sens = TRUE,
                       design_sens_precomp = NULL,
                       design_sens_n = 100000, design_sens_tau = 1/2,
                       design_sens_trim = 2, design_sens_tol = 1e-5,
                       design_sens_interval = c(3, 6)) {

  # Compute b, bstar, mt_star per k
  bb        <- calc_b(mt = rep(mt_st, length(k)), mc = rep(mc_st, length(k)), k = k)
  b_st      <- bb$b
  bstar_st  <- bb$bstar
  mtstar_st <- bb$mt_star

  # Number of matches total
  M_st <- b_st + bstar_st

  # Effective sample size for the ATE estimand: 2(k-1)(b + b*)/k,
  # same harmonic mean in every match
  effSample <- (2 * (k - 1) * M_st) / k

  # Variance of ATE estimator for stratum: k * sigma^2 / ((k - 1) * B), where B = b + b*
  varATE_st <- (k * sigmasq) / ((k - 1) * M_st)

  # Design sensitivity: compute from scratch if compute_design_sens = TRUE,
  # otherwise look up from precomputed named vector (one value per k)
  if (!compute_design_sens) {
    designSens <- if (!is.null(design_sens_precomp)) {
      design_sens_precomp[as.character(k)]
    } else {
      rep(NA_real_, length(k))
    }
  } else {
    designSens <- sapply(k, function(ki) {
      set.seed(64)
      uniroot(design_sens_k, interval = design_sens_interval,
              k = ki, n = design_sens_n, tau = design_sens_tau, trim = design_sens_trim,
              tol = design_sens_tol)$root
    })
  }

  return(list(b_st = b_st, bstar_st = bstar_st,
              mtstar_st = mtstar_st,
              mcstar_st = b_st + (k - 1) * bstar_st,
              effSample = effSample,
              varATE_st = varATE_st, designSens = designSens))
}

# Example: compare triples (k=3), quads (k=4), and k=5
# calcQuants(mt_st = 30, k = 3:5, mc_st = 20, sigmasq = 1)
