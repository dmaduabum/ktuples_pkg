#' Create a k-tuples match from a dataframe
#'
#' A high-level wrapper that takes a dataframe and handles propensity score
#' estimation, stratification, distance matrix construction, and matching.
#' Supports both the three-step network algorithm and the randomized rounding
#' approach.
#'
#' @param data A dataframe containing all variables needed for matching.
#' @param treatment String. Name of the binary treatment column (0 = control,
#'   1 = treated).
#' @param covariates Character vector of covariate column names to use for
#'   distance matrix construction and propensity score estimation.
#' @param k Total number of units in each matched set (k >= 3). Default 3.
#' @param method Matching method. Either \code{"network"} (three-step network
#'   algorithm, default) or \code{"rr"} (randomized rounding).
#' @param st Optional integer vector of stratum assignments, one per row of
#'   \code{data}. If \code{NULL}, strata are created automatically by cutting
#'   the estimated propensity score into \code{n_strata} quantile-based strata.
#'   Any user-defined stratification is accepted (covariate-based, PS-based,
#'   or otherwise).
#' @param n_strata Number of propensity score strata to create when \code{st}
#'   is \code{NULL}. Ignored if \code{st} is supplied. Default 5.
#' @param solver Solver for the network flow algorithm. Either \code{"rlemon"}
#'   (default) or \code{"rrelaxiv"}.
#' @param n_rr Number of randomized rounding attempts. The match with the
#'   lowest cost is returned. Only used when \code{method = "rr"}. Default 1.
#'
#' @return Named list with elements:
#'   \code{match} named integer vector of match IDs (NA for unmatched units),
#'   \code{cost} total matching cost,
#'   \code{opt_info} technical solver output per stratum,
#'   \code{st} stratum assignments used,
#'   \code{ps} estimated propensity scores.
#' @export
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 100
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' z <- as.integer(x1 + x2 + rnorm(n) > 0.5)
#' df <- data.frame(z = z, x1 = x1, x2 = x2)
#' m <- ktuples_match(data = df, treatment = "z",
#'                    covariates = c("x1", "x2"), k = 3,
#'                    n_strata = 3)
#' }
#' @importFrom stats glm binomial quantile
ktuples_match <- function(data,
                          treatment,
                          covariates,
                          k          = 3,
                          method     = "network",
                          st         = NULL,
                          n_strata   = 5,
                          solver     = "rlemon",
                          n_rr       = 1) {

  # Input checks
  stopifnot(is.data.frame(data))
  stopifnot(is.character(treatment) && length(treatment) == 1)
  stopifnot(treatment %in% names(data))
  stopifnot(all(covariates %in% names(data)))
  stopifnot(method %in% c("network", "rr"))
  stopifnot(k >= 3)

  # Extract treatment vector and covariate matrix
  z <- as.integer(data[[treatment]])
  X <- data[, covariates, drop = FALSE]

  if (!all(z %in% c(0L, 1L))) stop("Treatment column must contain only 0 and 1.")
  if (anyNA(z)) stop("Treatment column must not contain missing values.")

  # Name units by row index if not already named
  unit_names <- if (!is.null(rownames(data))) rownames(data) else as.character(seq_len(nrow(data)))
  names(z) <- unit_names

  # Estimate propensity score via logistic regression on covariates
  # (used for auto-stratification and RR trimming regardless of st input)
  ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
  ps <- glm(ps_formula, data = data, family = binomial)$fitted.values
  names(ps) <- unit_names

  # Create strata if not user-supplied
  if (is.null(st)) {
    breaks <- c(0, quantile(ps, probs = seq(1/n_strata, 1 - 1/n_strata, by = 1/n_strata)), 1)
    st <- as.integer(cut(ps, breaks = breaks, labels = seq_len(n_strata),
                         include.lowest = TRUE))
    cat("Strata created from propensity score quantiles (n_strata =", n_strata, ").\n")
  } else {
    stopifnot(length(st) == nrow(data))
    stopifnot(!anyNA(st))
    cat("Using user-supplied strata.\n")
  }
  names(st) <- unit_names

  # Print stratum summary
  cat("Stratum sizes (rows = treatment, cols = stratum):\n")
  print(table(z, st))

  # Build cost matrix (Mahalanobis distance, one matrix per stratum)
  cost <- dist_mahal(X, z, st)

  # Run matching
  if (method == "network") {
    cat("Running three-step network matching for k =", k, "...\n")
    result <- ktuples_network(cost   = cost,
                              z      = z,
                              st     = st,
                              solver = solver,
                              k      = k)

  } else {
    cat("Running randomized rounding matching for k =", k, "...\n")
    # Standardize covariates by treated SD for LP balance constraints
    covs_stand <- apply(as.matrix(X), 2, function(v) v / sqrt(var(v[z == 1])))
    rownames(covs_stand) <- unit_names
    result <- ktuples_rr_match(cost  = cost,
                               z     = z,
                               st    = st,
                               covs  = covs_stand,
                               ps    = ps,
                               k     = k,
                               n_rr  = n_rr)
  }

  cat("Done. Total cost:", round(result$cost, 3), "\n")
  cat("Units matched:", sum(!is.na(result$match)), "of", length(z), "\n")

  return(list(
    match    = result$match,
    cost     = result$cost,
    opt_info = result$opt_info,
    st       = st,
    ps       = ps
  ))
}
