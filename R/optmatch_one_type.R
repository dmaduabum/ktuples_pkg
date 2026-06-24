#' Run optmatch fullmatch for the single-match-type case
#'
#' Helper shared by \code{ktuples_network_st} and \code{ktuples_rr_match}:
#' when every matched set has the same treated:control ratio and no units have
#' been pre-trimmed, both pipelines reduce to a single \code{fullmatch} call.
#' Centralising this logic guarantees both pipelines produce identical results
#' in this case.
#'
#' Should only be called when exactly one match type is used:
#' \itemize{
#'   \item All 1T:(k-1)C: set \code{b_st = 0L} and \code{nt_drop = 0L}.
#'   \item All (k-1)T:1C: set \code{b_st} to the number of (k-1):1 matches and
#'     \code{nt_drop} to the number of treated units that cannot be matched.
#'     Only call this branch when \code{ncontrol <= b_st} (i.e. no excess
#'     controls); otherwise the network flow algorithm should be used instead.
#' }
#'
#' @param cost Matrix of distances (rows = treated, cols = control).
#' @param z Named treatment indicator (1 = treated, 0 = control).
#'   Row/column names of \code{cost} must match the names of \code{z}.
#' @param ntreated Number of treated units.
#' @param ncontrol Number of control units.
#' @param k Total number of units per match (k >= 3).
#' @param b_st Number of (k-1):1 majority-treated matches.
#'   Use \code{0L} when all matches are 1:(k-1) majority-control.
#' @param nt_drop Number of treated units that cannot be matched and will be
#'   omitted.  Should be \code{0L} for the majority-control case.
#' @return An \code{optmatch} object (factor) with matched-set labels.
#' @noRd
optmatch_one_type <- function(cost, z, ntreated, ncontrol, k, b_st, nt_drop) {
  km1 <- k - 1L
  if (b_st == 0) {
    # All matches are 1T:(k-1)C; excess controls dropped by fullmatch
    cont          <- km1
    omit.fraction <- (ncontrol - km1 * ntreated) / ncontrol
  } else {
    # All matches are (k-1)T:1C; excess treated dropped by fullmatch
    cont          <- 1 / km1
    omit.fraction <- -nt_drop / ntreated
  }
  optmatch::fullmatch(cost, min.controls = cont, max.controls = cont,
                      omit.fraction = omit.fraction, data = z)
}
