#' Compute optimal b and bstar for k-tuples matching in one stratum
#'
#' Given mt treated and mc control units available in a stratum, returns the number of (k-1)-to-1
#' majority-treated matches (b) and 1-to-(k-1) majority-control matches (bstar)
#' that first maximize treated units used, then subject to that maximize control
#' units used.
#'
#' @param mt Number of treated units available in the stratum. Can be a vector
#'   with one entry per stratum.
#' @param mc Number of control units available in the stratum. Can be a vector
#'   with one entry per stratum.
#' @param k  Match size: total units per matched set (k >= 3)
#'
#' @return Named list with four elements:
#'   \code{b}       number of (k-1):1 majority-treated matches,
#'   \code{bstar}   number of 1:(k-1) majority-control matches,
#'   \code{mt_star} total treated units used = (k-1)*b + bstar,
#'   \code{mc_star} total control units used = b + (k-1)*bstar
#' @export
#'
#' @examples
#' # 90 treated, 210 controls, triples (k=3)
#' calc_b(mt = 90, mc = 210, k = 3)
#'
#' # 174 treated, 126 controls, quadruples (k=4)
#' calc_b(mt = 174, mc = 126, k = 4)
#'
#' # Edge case: all matches forced to one type
#' calc_b(mt = 36, mc = 264, k = 5)
calc_b <- function(mt, mc, k) {
  stopifnot(mt >= 0, mc >= 0)
  
  # mapply iterates over mt, mc, and k simultaneously (all can be vectors,
  # one entry per stratum). Each call receives scalar mt_i, mc_i, k_i.
  result <- mapply(function(mt_i, mc_i, k_i) {
    km1 <- k_i - 1L
    
    # bmax_t: maximum possible b when bstar = 0
    #   - can't exceed mc (each majority-treated match uses exactly 1 control)
    #   - can't exceed floor(mt/(k-1)) (each majority-treated match uses k-1 treated)
    bmax_t <- min(mc_i, floor(mt_i / km1))
    
    # f(bt): number of treated units used given bt majority-treated matches
    #   = (k-1)*bt treated in T-heavy sets
    #   + floor((mc - bt)/(k-1)) treated in C-heavy sets (one per such match)
    f <- function(bt) km1 * bt + floor((mc_i - bt) / km1)
    
    if (f(bmax_t) < mt_i) {
      # Even at maximum b we cannot use all treated units —
      # so use as many as possible by setting b = bmax_t
      b     <- bmax_t
      bstar <- floor((mc_i - bmax_t) / km1)
      
    } else {
      # We can use all treated units; find the *smallest* b that achieves this
      # (smallest b maximizes controls used, since controls used is decreasing
      # in b once all treated are matched)
      
      # b0: theoretical lower bound on the smallest b achieving f(b) >= mt
      b0 <- min(bmax_t, max(0L, floor((km1 * mt_i - mc_i) / (km1^2 - 1))))
      
      if (f(b0) >= mt_i) {
        b <- b0
      } else {
        # f(b0) = mt - 1, so b0 + 1 is the smallest feasible value
        b <- b0 + 1L
      }
      
      # With all treated used, bstar is pinned: mt = (k-1)*b + bstar
      bstar <- mt_i - km1 * b
    }
    
    # Total units used in the match
    c(b       = b,
      bstar   = bstar,
      mt_star = km1 * b + bstar,  # = (k-1)*b + bstar treated units matched
      mc_star = b + km1 * bstar)  # = b + (k-1)*bstar control units matched
    
  }, mt, mc, k)  
  
  as.data.frame(t(result))
}