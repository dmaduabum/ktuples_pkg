# Design sensitivity for (k-1) to 1 and 1 to (k-1) matching for m-statistic

#' Difference used to find design sensitivity for k-tuples matching
#'
#' Computes Psi_Gamma - theta for the m-statistic in (k-1)-to-1 and 1-to-(k-1)
#' matching. The design sensitivity is the value of Gamma at which this equals zero,
#' typically found via \code{uniroot}. At Gamma = design sensitivity, an
#' arbitrarily large treatment effect can be distinguished from unmeasured
#' confounding of that magnitude.
#'
#' @param Gam The sensitivity parameter Gamma.
#' @param k Match size: total units per matched set (k = 2 for pairs, 3 for triples, etc.).
#' @param n Number of Monte Carlo samples for the simulation.
#' @param tau Treatment effect (default 1/2 in the m-statistic setup).
#' @param trim Trim parameter for the Huber psi function.
#' @return The difference Psi_Gamma - theta. Use \code{uniroot} to find Gamma
#'   such that this equals zero (the design sensitivity).
#'
#' @references Rosenbaum, P.R. (2013). Impact of multiple matched controls on
#'   design sensitivity in observational studies. \emph{Biometrics}, 69(1),
#'   118--127. \doi{10.1111/j.1541-0420.2012.01821.x}
#'
#' @noRd
design_sens_k <- function(Gam, k, n, tau, trim) {
  
  # Solve for the value of the median long-term (s -> sigma)
  ntc <- k - 1
  n0 <- choose(k - 1, 2)
  nd <- choose(k, 2)
  
  integrand <- function(y, tau) {1/sqrt(2 * pi) * exp(-1/2 * (y-tau)^2)}
  lambda_eq <- function(sigma_full) {
    ntc/nd * integrate(integrand, -sigma_full, sigma_full, tau)$value +
      n0/nd * integrate(integrand, -sigma_full, sigma_full, 0)$value - 0.5}
  sigma_full <- uniroot(lambda_eq, c(0.3, 1.5))$root
  
  # Generate matched sets
  
  Yi <- cbind(rnorm(n, tau, sqrt(1/2)),
              matrix(rnorm((k - 1) * n, 0, sqrt(1/2)), nrow = n, ncol = k - 1))
  
  # Calculate mu tilde for each set
  
  qij <- function(i, Yi, sigma_full, trim) {
    diffs <- outer(Yi[i, ], Yi[i, ], "-")
    psis <- psi(diffs / sigma_full, trim = trim)
    q_temp <- rowSums(psis)
    return(q_temp[order(q_temp)])
  }
  
  cond_exp <- function(gam, uj, i) {sum(qij(i, Yi, sigma_full, trim) * exp(gam * uj)) / sum(exp(gam * uj))}
  mu <- function(gam, i, k) {
    uset <- matrix(0, nrow = k - 1, ncol = k)
    for (j in 1:(k - 1)) {
      uset[j, (k + 1 - j):k] <- 1
    }
    inner_max <- rep(NA, k - 1)
    for (j in 1:(k - 1)) {
      inner_max[j] <- cond_exp(gam, uset[j, ], i)
    }
    return(max(inner_max))
  }
  
  # Estimate theta by averaging all the t-c differences
  
  psi <- function(y, trim) {sign(y) *  pmin(abs(y), trim)}
  psi_tcs <- c()
  for (j in 2:k) {
    psi_tcs <- c(psi_tcs,
                 psi((Yi[, 1] - Yi[, j])/sigma_full, trim = trim))
  }
  
  
  theta <- mean(psi_tcs)
  
  # Estimate Psi_Gamma by averaging
  
  mus <- sapply(1:n, FUN = function(x) mu(log(Gam), x, k)/(k - 1))
  Psi_Gamma <- mean(mus)
  
  # Want Psi_Gamma and theta to be equal, meaning the output of this function is 0
  
  return(Psi_Gamma - theta)
}
