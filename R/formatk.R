#' Formats the k-tuples match for input to other functions
#'
#' @param m The k-tuples match, typically the output of [ktuples_network()] or
#' [ktuples_network_st()]. Can be the full list output or just the `match` named
#' vector element.
#' @param y A vector or matrix containing the outcome(s). If there are multiple
#' outcomes, there should be a column for each. The rows (or vector elements) correspond to units.
#' The vector should have names or the matrix should have rownames specifying the unit name.
#' These unit names should correspond to those used as names in `m`.
#' @param z A named vector of treatment assignments (1 for treated, 0 for control). The names
#' should correspond to the unit names used in `m`.
#' @param type Either `wide` or `long`. `wide` formats the match for input to [senk()] whereas
#' `long` formats the match for input to downstream inference functions.
#' `wide` can only be used if there is
#' exactly one outcome in `y`. `wide` creates a matrix `ymat` of outcomes with a row
#' corresponding to each matched set and k columns corresponding to the units in the set.
#' It also creates a logical vector `treated1` stating whether the first unit in
#' the corresponding row of `ymat` is the single treated unit in the matched set
#' (i.e., a 1T:(k-1)C match) or not (i.e., a (k-1)T:1C match, in which case the first
#' column is the single control unit).
#' `long` creates a list of three elements: `y`, `z`, and `mset`. `y` is a matrix of
#' outcomes with a row for each matched unit and a column for each outcome variable.
#' `z` is a vector that is 1 if treated and 0 otherwise, and `mset` is a vector of the
#' matched set ID to which each unit belongs. `z` and `mset` have one element per matched unit.
#'
#' @return A list containing either two elements `ymat` and `treated1` if `type == "wide"`
#' or three elements `y`, `z`, and `mset` if `type == "long"`
#' @export
#'
#' @examples
#' # Generate some data
#' set.seed(316)
#' n <- 30
#' x <- rnorm(n, 0, 1)
#' nt <- floor(n * 0.4)
#' nc <- n - nt
#' z <- c(rep(1, nt), rep(0, nc))
#' names(z) <- 1:n
#' # Create a distance matrix (all units in one stratum here)
#' dist <- dist_mahal(data.frame(x = x), z, rep(1, n))
#' # Conduct the k-tuples match
#' ktuplesm <- ktuples_network_st(cost = dist[[1]], z = z, solver = "rlemon")
#' # Create an outcome
#' y <- rnorm(n)
#' names(y) <- 1:n
#' # Reformat the k-tuples match (wide, for use with senk)
#' ywide <- formatk(m = ktuplesm, y = y, z = z, type = "wide")
#' # Long version works with multiple outcomes
#' y2 <- cbind(y, runif(n))
#' rownames(y2) <- 1:n
#' ylong <- formatk(m = ktuplesm, y = y2, z = z, type = "long")

formatk <- function(m, y, z, type = "wide") {
  if (is.list(m) && "match" %in% names(m)) {
    m <- m$match
  }
  stopifnot(is.vector(m))
  if (is.null(names(m))) {
    stop("`m` must be a named vector with names corresponding to unit names.\n")
  }
  stopifnot(type %in% c("wide", "long"))
  stopifnot(is.vector(y) | is.matrix(y))
  if ((is.vector(y) && is.null(names(y))) || (is.matrix(y) && is.null(rownames(y)))) {
    stop("`y` must be a vector or matrix with names or rownames corresponding to those
         used as names in `m`.\n")
  }
  if (is.null(names(z))) {
    stop("`z` must be a named vector with names corresponding to those used as names in `m`.\n")
  }

  match_ids <- sort(unique(m[!is.na(m)]))
  n_matches <- length(match_ids)
  if (n_matches == 0) {
    stop("No matched sets found in `m`.\n")
  }

  # Determine k from the sizes of the matched sets
  k_vals <- vapply(match_ids, function(id) sum(m == id, na.rm = TRUE), integer(1L))
  k <- k_vals[1L]
  if (!all(k_vals == k)) {
    stop("Not all matched sets have the same size. `formatk` requires uniform k-tuples.\n")
  }

  if (type == "wide") {
    if (is.matrix(y) && ncol(y) == 1L) {
      y <- setNames(as.vector(y), rownames(y))
    }
    if (!is.vector(y)) {
      stop("`y` must be a vector or single-column matrix if `type == 'wide'`.\n")
    }
    ymat <- matrix(NA_real_, nrow = n_matches, ncol = k)
    treated1 <- rep(NA, n_matches)
    for (i in seq_along(match_ids)) {
      mid <- match_ids[i]
      units_in_match <- names(m)[!is.na(m) & m == mid]
      z_match <- z[units_in_match]

      if (length(z_match) != k || anyNA(z_match) || !all(z_match %in% c(0L, 1L))) {
        stop("`z` must contain 0/1 treatment assignments for every unit in each matched set.\n")
      }

      n_treated <- sum(z_match == 1L)
      if (n_treated == 1L) {
        # 1T:(k-1)C: first column is the single treated unit
        t_unit <- units_in_match[z_match == 1L]
        c_units <- units_in_match[z_match == 0L]
        if (!all(c(t_unit, c_units) %in% names(y))) {
          stop("`y` must contain outcomes (by name) for every unit in each matched set.\n")
        }
        ymat[i, ] <- y[c(t_unit, c_units)]
        treated1[i] <- TRUE
      } else if (n_treated == (k - 1L)) {
        # (k-1)T:1C: first column is the single control unit
        c_unit <- units_in_match[z_match == 0L]
        t_units <- units_in_match[z_match == 1L]
        if (!all(c(c_unit, t_units) %in% names(y))) {
          stop("`y` must contain outcomes (by name) for every unit in each matched set.\n")
        }
        ymat[i, ] <- y[c(c_unit, t_units)]
        treated1[i] <- FALSE
      } else {
        stop("Each matched set must contain either 1 treated unit or 1 control unit.\n")
      }
    }
    return(list(ymat = ymat, treated1 = treated1))
  }

  if (type == "long") {
    if (is.vector(y)) {
      y <- matrix(y, ncol = 1, dimnames = list(names(y), NULL))
    }

    matched_units <- names(m)[!is.na(m)]
    if (!all(matched_units %in% rownames(y))) {
      stop("`y` must contain outcomes (by rowname) for every matched unit.\n")
    }
    if (!all(matched_units %in% names(z))) {
      stop("`z` must contain treatment assignments (by name) for every matched unit.\n")
    }

    matched <- rownames(y) %in% matched_units

    n_total <- k * n_matches
    unit_vec  <- character(n_total)
    mset_vec  <- integer(n_total)
    z_vec     <- integer(n_total)
    idx <- 1L
    for (i in seq_along(match_ids)) {
      mid <- match_ids[i]
      units_in_match <- names(m)[!is.na(m) & m == mid]
      unit_vec[idx:(idx + k - 1L)]  <- units_in_match
      mset_vec[idx:(idx + k - 1L)]  <- mid
      z_vec[idx:(idx + k - 1L)]     <- as.integer(z[units_in_match])
      idx <- idx + k
    }

    y_out <- y[matched, , drop = FALSE]

    # Reorder to match the row order of y
    row_order <- match(rownames(y_out), unit_vec)
    if (anyNA(row_order)) {
      stop("Internal error: failed to align matched units between `y` and `m`.\n")
    }

    return(list(
      y    = y_out,
      z    = z_vec[row_order],
      mset = mset_vec[row_order]
    ))
  }
}
