#' Create a k-tuples match
#'
#' @param cost List of matrices of distances between treated (rows) and control (columns) units within a stratum
#'        with one entry in the list per stratum
#' @param z Vector of treatment assignment (0 for control, 1 for treated)
#' @param st Vector of stratum assignments
#' @param solver Solver to use for the network problem. Either 'rrelaxiv' or 'rlemon'.
#' 'rrelaxiv' can be downloaded from "https://github.com/josherrickson/rrelaxiv/"
#' @param k Total number of units in each match (k >= 3, default 3)
#'
#' @return Named list with three elements: \code{match}, \code{cost}, and
#'   \code{opt_info}. \code{match} is a named vector with unit names as names and
#'   values equal to the match ID (integer) if matched, \code{NA} otherwise.
#'   \code{cost} is the total cost of the match. \code{opt_info} contains
#'   technical output from the optimization solver for each stratum.
#' @export
#'
#' @examples
#' # Generate some data
#' set.seed(1)
#' n <- 40
#' x <- rnorm(n, 0, 1)
#' nt <- floor(n * 0.4)
#' nc <- n - nt
#' z <- c(rep(1, nt), rep(0, nc))
#' # Create some strata
#' ps <- glm(z ~ x, family = binomial)$fitted.values
#' ps_st <- cut(ps, c(0, quantile(ps, 1/3 * 1:2), 1), labels = 1:3)
#' # Create a distance matrix
#' dist <- dist_mahal(data.frame(x = x), z, ps_st)
#' # Construct the k-tuples match
#' ktuplesm <- ktuples_network(cost = dist, z = z, st = ps_st, solver = "rlemon")
#'
#' @import rlemon
#' @import rcbalance
ktuples_network <- function (cost, z, st, solver = "rrelaxiv", k = 3)
{
  stopifnot(k >= 3)
  if (solver == "rrelaxiv" && !requireNamespace("rrelaxiv",
                                                quietly = TRUE)) {
    warning("Package 'rrelaxiv' needed if \"solver\" parameter set to \"rrelaxiv\". \n It can be downloaded from \"https://github.com/josherrickson/rrelaxiv/\". \n Switching solver to 'rlemon' instead.")
    solver <- "rlemon"
  }
  # Check input
  stopifnot(is.list(cost))
  S <- length(unique(st))
  stopifnot(length(cost) == S)
  stopifnot(length(st)==length(z))
  old_st_names <- sort(unique(st))
  if (!is.factor(st) | !all(old_st_names == 1:S)) {
    st <- factor(st, levels = old_st_names, labels = 1:S)
  }
  for (i in 1:S) {
    stopifnot((dim(cost[[i]])[1])==sum(z[st == i])) # number of rows must match number of treated units
    stopifnot((dim(cost[[i]])[2])==sum(1-z[st == i])) # number of columns must match number of control units
  }
  stopifnot(is.vector(z) & all((z==0)|(z==1)))

  for (i in 1:S) {
    z_ist <- z[st == i]
    if (is.null(names(z_ist)) & !is.null(rownames(cost[[i]])) & !is.null(colnames(cost[[i]]))) {
      names(z_ist)[z_ist==1] <- rownames(cost[[i]])
      names(z_ist)[z_ist==0] <- colnames(cost[[i]])
    }
  }

  if(is.null(names(z))) {
    names(z) <- 1:length(z)
  }

  last_match <- 0
  match_vec <- rep(NA_integer_, length(z))
  names(match_vec) <- names(z)
  total_cost <- 0
  opt_info_list <- list()

  for (i in 1:S) {

    z_ist <- z[st == i]

    if (sum(z_ist) > 0 & length(z_ist) >= k) {
      if (is.null(rownames(cost[[i]])) | !is.null(colnames(cost[[i]]))) {
        rownames(cost[[i]]) <- names(z_ist)[z_ist == 1]
        colnames(cost[[i]]) <- names(z_ist)[z_ist == 0]
      }

      m_st_temp <- ktuples_network_st(cost = cost[[i]], z = z_ist, solver = solver, k = k)
      if (!is.null(m_st_temp)) {
        # Convert stratum match IDs to global IDs
        st_match <- m_st_temp$match
        st_match[!is.na(st_match)] <- st_match[!is.na(st_match)] + last_match
        n_matches_st <- sum(!is.na(st_match)) / k
        last_match <- last_match + n_matches_st

        # Fill in match_vec for units in this stratum
        for (u in names(st_match)) {
          idx <- match(u, names(match_vec))
          if (!is.na(idx)) match_vec[idx] <- st_match[u]
        }
        total_cost <- total_cost + m_st_temp$cost
        opt_info_list[[i]] <- m_st_temp$opt_info
      }
    }
  }

  return(list(match = match_vec, cost = total_cost, opt_info = opt_info_list))
}

