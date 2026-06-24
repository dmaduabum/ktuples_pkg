# =============================================================================
# cost-calculation helpers
# =============================================================================
#' Calculate total cost contribution for one matched set
#'
#' @param units Unit IDs in one matched set
#' @param z Treatment indicator (named by unit IDs)
#' @param cost Distance/cost matrix (treated rows, control columns)
#' @return Scalar total cost for the set
#' @noRd
calc_match_set_cost <- function(units, z, cost) {
  units <- as.character(units)
  t_units <- units[z[units] == 1]
  c_units <- units[z[units] == 0]
  if (length(t_units) == 0 || length(c_units) == 0) return(0)
  sum(cost[t_units, c_units, drop = FALSE])
}

#' Convert fullmatch factor output to matched-unit sets
#'
#' @param match_obj Factor match object from optmatch::fullmatch (or NULL)
#' @return List of character vectors, one vector per matched set
#' @noRd
fullmatch_to_sets <- function(match_obj) {
  if (is.null(match_obj)) return(list())
  sets <- list()
  for (m in levels(match_obj)) {
    units <- names(match_obj)[which(match_obj == m)]
    if (length(units) > 0) {
      sets[[length(sets) + 1L]] <- units
    }
  }
  sets
}

#' Calculate total cost from matched-unit sets
#'
#' @param match_sets List of matched-unit vectors
#' @param z Treatment indicator (named by unit IDs)
#' @param cost Distance/cost matrix
#' @return Scalar total cost
#' @noRd
calc_total_cost_from_sets <- function(match_sets, z, cost) {
  if (length(match_sets) == 0) return(0)
  sum(vapply(match_sets, calc_match_set_cost, FUN.VALUE = numeric(1), z = z, cost = cost))
}

#' Calculate total cost of k-tuples match
#'
#' Sums costs from distance matrix for all treated-control pairs
#' across one-to-(k-1) and (k-1)-to-one matches.
#'
#' @param one_to_km1_match Match object from pairmatch for one-to-many stratum (or NULL)
#' @param km1_to_one_match Match object from pairmatch for many-to-one stratum (or NULL)
#' @param z Treatment indicator
#' @param cost Distance/cost matrix
#' @return Total cost (scalar)
#' @noRd
calc_total_cost <- function(one_to_km1_match, km1_to_one_match, z, cost) {
  match_sets <- c(fullmatch_to_sets(one_to_km1_match),
                  fullmatch_to_sets(km1_to_one_match))
  calc_total_cost_from_sets(match_sets = match_sets, z = z, cost = cost)
}
