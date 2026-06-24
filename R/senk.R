#' Sensitivity analysis for a k-tuples match in an observational study
#'
#' This function parallels [sensitivityfull::senfm()] for full matches and
#' [triplesmatch::sentrip()] for triples matches.
#' However, this function does not force the scores used for the test to be
#' Huber's M-statistic. Instead, scores should be calculated ahead of time
#' and then entered here. Performs either a randomization test or the
#' corresponding Rosenbaum sensitivity analysis.
#'
#' @param scores A matrix of scores. Rows correspond to matched k-tuples and
#' the k columns correspond to the k units in each matched set. When
#' `treated1 == TRUE` for a row, the first column is the single treated unit and
#' the remaining k-1 columns are control units (a 1T:(k-1)C match). When
#' `treated1 == FALSE` for a row, the first column is the single control unit and
#' the remaining k-1 columns are treated units (a (k-1)T:1C match).
#' This can easily be created from the k-tuples match using
#' the [formatk()] function with `type == "wide"`.
#' @param treated1 A logical vector with length equal to the number of matched sets.
#' `TRUE` if there is only one treated unit in the matched set (a 1T:(k-1)C match);
#' `FALSE` if there are k-1 treated units and only one control unit (a (k-1)T:1C match).
#' This can easily be created from the k-tuples match using
#' the [formatk()] function with `type == "wide"`.
#' @param gamma The sensitivity parameter \eqn{\Gamma \geq 1}. Setting \eqn{\Gamma = 1}
#' performs a randomization test that assumes ignorable treatment assignment
#' given the matched sets.
#' @param alternative One of `greater`, `less` or `both`. `greater` implies the
#' alternative hypothesis is that the treatment has a positive effect on the scores,
#' `less` implies the alternative hypothesis is that the treatment has a negative
#' effect on the scores, and `both` conducts a two-sided hypothesis test.
#'
#' @return Named list with 5 elements: `pval` is the upper bound on the one or two-sided
#' P-value depending on `alternative`, `deviate` is the deviate that was compared to the
#' Normal distribution to produce pval, `statistic` is the value of the statistic
#' that is the sum of scores among treated units, `expectation` is the maximum
#' expectation of this statistic for the given \eqn{\Gamma}, and `variance` is the
#' maximum variance of this statistic among treatment assignments that achieve the maximum
#' expectation.
#' @export
#'
#' @seealso sensitivityfull::senfm for more details, especially for the interpretation
#' of the `expectation` and `variance` components of the output and relevant references.
#' @seealso formatk for easily creating inputs to this function.
#'
#' @examples
#' # Generate some data
#' set.seed(246)
#' n <- 30
#' x <- rnorm(n, 0, 3)
#' nt <- floor(n * 0.5)
#' nc <- n - nt
#' z <- c(rep(1, nt), rep(0, nc))
#' names(z) <- 1:n
#' # Create a distance matrix (all units in one stratum)
#' dist <- dist_mahal(data.frame(x = x), z, rep(1, n))
#' # Create the k-tuples match
#' ktuplesm <- ktuples_network_st(cost = dist[[1]], z = z, solver = "rlemon")
#' # Create an outcome
#' y <- 1:n
#' names(y) <- 1:n
#' # Reformat the k-tuples match
#' ywide <- formatk(m = ktuplesm, y = y, z = z, type = "wide")
#' # Use the outcomes directly as scores here for illustration
#' # Conduct a one-sided hypothesis test with a bias of gamma = 1.25
#' senk(scores = ywide$ymat, treated1 = ywide$treated1, gamma = 1.25, alternative = "greater")

senk <- function(scores, treated1, gamma = 1, alternative = "greater") {
  stopifnot(alternative %in% c("greater", "less", "both"))
  stopifnot(is.logical(treated1))
  stopifnot(!anyNA(treated1))
  stopifnot(gamma >= 1)
  stopifnot(is.matrix(scores))
  if (!is.numeric(scores)) {
    stop("`scores` must be a numeric matrix.\n")
  }
  if (anyNA(scores)) {
    stop("`scores` must not contain missing values.\n")
  }
  stopifnot(nrow(scores) == length(treated1))

  k <- ncol(scores)

  # Convert (k-1)T:1C matches into equivalent 1T:(k-1)C matches.
  # This preserves all T-C differences within each matched set while
  # expressing everything in the standard 1T:(k-1)C form expected by
  # sensitivityfull::separable1f.
  #
  # For a (k-1)T:1C match (treated1 == FALSE):
  #   scores[i, 1]       = single control score c
  #   scores[i, 2:k]     = k-1 treated scores t_1, ..., t_{k-1}
  #
  # T-C differences: tc_j = t_j - c
  # New 1T:(k-1)C equivalent:
  #   new_t     = (match_total + sum(tc_j)) / k
  #   new_c_j   = new_t - tc_j
  # which satisfies new_t - new_c_j = tc_j for each j (differences preserved).
  match_totals <- rowSums(scores)
  for (i in seq_along(treated1)) {
    if (!treated1[i]) {
      tc <- scores[i, 2:k] - scores[i, 1]  # length k-1 vector of T-C differences
      new_t <- (match_totals[i] + sum(tc)) / k
      scores[i, ] <- c(new_t, new_t - tc)
    }
  }

  if (alternative == "less") {
    scores <- (-scores)
  }

  res <- sensitivityfull::separable1f(scores, gamma = gamma)

  if (alternative == "both") {
    res1 <- sensitivityfull::separable1f(-scores, gamma = gamma)
    pval <- min(1, 2 * min(res1$pval, res$pval))
    if (res1$pval < res$pval) {
      res1$pval <- pval
      return(res1)
    } else {
      res$pval <- pval
    }
  }

  return(res)
}
