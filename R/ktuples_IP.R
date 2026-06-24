#' Integer program for finding optimal k-tuples match
#'
#' Finds the optimal k-tuples match using a quadratic program. The \pkg{gurobi}
#' package must be installed. This function is suited for small to moderate
#' problems; for large problems, a heuristic solver may be faster. Setting
#' \code{time_limit} is recommended since the solver may find a good solution
#' even if not proven optimal.
#'
#' @param z Treatment indicator vector. 0 for control, 1 for treated
#' @param cost Matrix of costs. Rows correspond to treated units; columns to controls
#' @param mt The number of treated units to be used
#' @param mc The number of control units to be used
#' @param time_limit The amount of time before the solver should abort
#' @param threads The number of threads that should be allocated
#' @param verbose Whether the output of the gurobi solver should be printed. 0 if not, 1 if so
#' @param k Total number of units in each match (either k-1 treated and 1 control or vice versa).
#'   Default is 3 (triples).
#'
#' @return A named list with three elements: \code{match}, \code{cost}, and
#'   \code{opt_info}. \code{match} is a named vector with unit names as names and
#'   values equal to the match ID (integer) if matched, \code{NA} otherwise.
#'   \code{cost} is the total cost of the match. \code{opt_info} contains
#'   technical output from the optimization solver.
#' @export
#' @importFrom rlang is_installed
#'
#' @examplesIf rlang::is_installed("gurobi")
#' set.seed(1)
#' n <- 40
#' x <- rnorm(n, 0, 1)
#' nt <- floor(n * 0.4)
#' nc <- n - nt
#' z <- c(rep(1, nt), rep(0, nc))
#' ps <- glm(z ~ x, family = binomial)$fitted.values
#' ps_st <- cut(ps, c(0, quantile(ps, 1/3 * 1:2), 1), labels = 1:3)
#' dist <- dist_mahal(data.frame(x = x), z, ps_st)
#' mIP <- ktuplesIP(z = z[ps_st == 1], cost = dist[[1]],
#'              mt = 5, mc = 7, time_limit = 30, threads = 1, verbose = 0, k = 3)
#'

ktuplesIP <- function(z, cost, mt, mc, time_limit = Inf, threads = 1, verbose = 0, k = 3) {

  if(!requireNamespace("gurobi", quietly = TRUE)) {
    stop("'gurobi' must be installed to use this function.\n")
  }

  nt <- sum(z)
  n <- length(z)
  nc <- n - nt
  stopifnot(nt == nrow(cost))
  stopifnot(nc == ncol(cost))

  nmatch <- (mt+mc) / k
  # Each person has an indicator for each match,
  #     and then there is a slack variable for each match
  nvar <- n * nmatch + nmatch

  Q <- matrix(0, nrow = nvar, ncol = nvar)
  # For each match, the quadratic matrix in the objective
  #    is the cost matrix in the upper right corner of a nxn matrix of 0s
  for (i in 1:nmatch) {
    Q[(i-1)*n + 1:nt, (i-1)*n + ((nt+1):n)] <- cost
  }

  # There are constraints for the total number of units in each match,
  #     the number of treated in each match,
  #     the total number of treated,
  #     the total number of control,
  #     and the number of times each unit is used
  ncon <- 2 * nmatch + 2 + n
  rhs <- rep(0, ncon)
  A <- matrix(0, nrow = ncon, ncol = nvar)
  for (i in 1:nmatch) {
    # Total number of units in each match should be k
    A[i, (i-1)*n + 1:n] <- 1
    rhs[i] <- k
    # Match type: slack=0 => (k-1)T:1C, slack=1 => 1T:(k-1)C
    # Encoded as: treated + (k-2)*slack = k-1 (so slack=0 => treated=k-1, slack=1 => treated=1)
    A[nmatch + i, (i-1)*n + 1:nt] <- 1
    A[nmatch + i, n * nmatch + i] <- k - 2
    rhs[nmatch + i] <- k - 1
    # Sum the number of treated across matches
    A[2 * nmatch + 1, (i-1)*n + 1:nt] <- 1
    # Sum the number of controls across matches
    A[2 * nmatch + 2, (i-1)*n + (nt+1):n] <- 1
  }
  rhs[2 * nmatch + 1] <- mt
  rhs[2 * nmatch + 2] <- mc
  for (i in 1:n) {
    A[2 * nmatch + 2 + i, (0:(nmatch - 1)) * n + i] <- 1
  }
  rhs[2 * nmatch + 2 + 1:n] <- 1

  lb <- rep(0, nvar)
  ub <- rep(1, nvar)

  int_con <- rep(TRUE, nvar)

  # All linear constraints are equalities except the final n which are \leq
  # Gurobi uses < to mean \leq
  sense <- c(rep("=", ncon - n), rep("<", n))

  model <- list(Q = Q,    # Quadratic objective matrix
                A = A,    # Linear constraint matrix
                sense = sense,    # Type of linear inequality
                rhs = rhs,  # Right hand side of linear constraints
                lb = lb,  # Lower bound of variables
                ub = ub,  # Upper bound of variables
                vtype = "I"   # All variables are integer
                )
  o <- gurobi::gurobi(model, params = list(TimeLimit = time_limit, Threads = threads, OutputFlag = verbose, MIPFocus = 1))

  if (is.null(o$x)) {
    #return NA results
    message("Gurobi did not return a solution. Status: ", o$status)
    return(list(
      match    = NULL,
      cost     = NA,
      opt_info = list(
        objval   = NA,
        objbound = if (!is.null(o$objbound)) o$objbound else NA,
        runtime  = if (!is.null(o$runtime))  o$runtime  else NA,
        status   = o$status
      )
    ))
  }

  # Ensure xvec is a plain vector (Gurobi/slam may return matrix-like structure
  # that causes sapply to return list instead of logical)
  xvec <- as.vector(o$x)

  # Unit names: treated (cost rows) then control (cost columns)
  unit_names <- c(rownames(cost), colnames(cost))
  if (is.null(unit_names) || length(unit_names) != n) {
    unit_names <- paste0("unit_", 1:n)
  } else if (any(is.na(unit_names) | unit_names == "")) {
    missing <- which(is.na(unit_names) | unit_names == "")
    unit_names[missing] <- paste0("unit_", missing)
  }

  # Build match vector: names = unit names, values = match ID or NA
  match_vec <- rep(NA_integer_, n)
  names(match_vec) <- unit_names
  for (j in 1:n) {
    in_match <- integer(0)
    for (m in 1:nmatch) {
      if (c(xvec[(m - 1) * n + j]) == 1) in_match <- c(in_match, m)
    }
    if (length(in_match) > 0) {
      match_vec[j] <- in_match[1]
    }
  }

  # Total cost
  total_cost <- 0
  for (i in 1:nmatch) {
    t_used <- which(c(xvec[(i - 1) * n + 1:nt]) == 1)
    c_used <- which(c(xvec[(i - 1) * n + nt + 1:nc]) == 1)
    t_names <- rownames(cost)[t_used]
    c_names <- colnames(cost)[c_used]
    for (ti in t_names) {
      for (ci in c_names) {
        total_cost <- total_cost + cost[ti, ci]
      }
    }
  }

  return(list(match = match_vec, cost = total_cost, opt_info = o))
}
