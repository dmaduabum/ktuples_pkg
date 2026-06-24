# K-tuples matching via randomized rounding
# Functions for the LP-based approach with randomized rounding

# =============================================================================
# trim_excl
# =============================================================================
#' Trim units to make sample sizes compatible with match structure
#'
#' Excludes units when the number of treated or control units exceeds what
#' \code{calc_b} can use. Trims the most extreme units based on propensity score.
#'
#' @param mt_star Number of treated units to be used (from \code{calc_b})
#' @param mc_star Number of control units to be used (from \code{calc_b})
#' @param mt Number of treated units in stratum
#' @param mc Number of control units in stratum
#' @param n Total number of units in stratum
#' @param ps Propensity scores
#' @param z Treatment indicator
#' @return Binary inclusion indicator vector
#' @noRd

trim_excl <- function(mt_star, mc_star, mt, mc, n, ps, z) {
  exclude_mt <- mt - mt_star
  include <- rep(1, n)
  
  if (exclude_mt > 0) {
    exclude_t <- sort(ps[z == 1], decreasing = TRUE,
                      index.return = TRUE)$ix[1:exclude_mt]
    trt_positions <- which(z == 1)
    include[trt_positions[exclude_t]] <- 0
  }
  
  # Number of control units to exclude to match mc_star determined by calc_b
  exclude_mc <- mc - mc_star
  if (exclude_mc > 0) {
    exclude_c <- sort(ps[z == 0], index.return = TRUE)$ix[1:exclude_mc]
    ctrl_positions <- which(z == 0)
    include[ctrl_positions[exclude_c]] <- 0
  }
  return(include)
}


# =============================================================================
# create_model
# =============================================================================
#' Create linear program model for deciding which type of match each unit will
#' be in for k-tuples matching.
#'
#'
#' @param n Number of units
#' @param J Number of covariates
#' @param b Number of (k-1)-to-1 matches  (must be > 0)
#' @param bstar Number of 1-to-(k-1) matches  (must be > 0)
#' @param k Match size
#' @param include Inclusion indicator from trim_excl
#' @param covs Covariate matrix
#' @param z Treatment indicator
#' @return Model list in Gurobi format
#' @noRd
create_model <- function(n, J, b, bstar, k, include, covs, z) {
  model <- list()
  
  # Specify direction of optimization
  model$modelsense <- "min"
  
  # Specify variable names
  model$varnames <- c(paste0("a_", 1:n),
                      paste0("astar_", 1:n),
                      paste0("eps0_", 1:J),
                      paste0("eps0_prime", 1:J),
                      paste0("eps1_", 1:J),
                      paste0("eps1_prime", 1:J))
  
  # Specify lower bounds
  model$lb <- c(rep(0, 2 * n + 4 * J))
  
  # Specify upper bounds
  model$ub <- c(rep(1, 2 * n),
                rep(Inf, 4 * J))
  
  # Specify all variables to be continuous
  model$vtype <- "C"
  
  # Specify objective function (minimize total covariate imbalance via epsilons)
  model$obj <- c(rep(0, 2 * n),
                 rep(1, 4 * J))
  
  # Specify constraint names
  model$constrnames <- c(paste0("bal0_", 1:J),
                         paste0("bal1_", 1:J),
                         "size_t0",
                         "size_c0",
                         "size_t1",
                         "size_c1",
                         paste0("used_at_most_once", 1:n))
  
  # Specify right hand side of constraints
  model$rhs <- c(rep(0, 2 * J),
                 (k - 1) * b,
                 b,
                 bstar,
                 (k - 1) * bstar,
                 include)
  
  # Specify direction of constraints
  model$sense <- c(rep("=", 2 * J + 4),
                   rep("<", n))
  
  # Create linear constraint matrix
  model$A <- NULL
  
  # Balance constraint for km1 type: divides by b (crashes if b = 0!)
  x0 <- covs
  x0[z == 1, ] <- x0[z == 1, ] / ((k - 1) * b)
  x0[z == 0, ] <- - x0[z == 0, ] / (b)
  
  zeroJ <- matrix(0, nrow = J, ncol = J)
  zeroJn <- matrix(0, nrow = J, ncol = n)
  zeronJ <- t(zeroJn)
  
  model$A <- rbind(model$A,
                   cbind(t(x0), zeroJn, diag(J), -diag(J), zeroJ, zeroJ))
  
  x1 <- covs
  x1[z == 1, ] <- x1[z == 1, ] / (bstar)
  x1[z == 0, ] <- - x1[z == 0, ] / ((k - 1) * bstar)
  
  model$A <- rbind(model$A,
                   cbind(zeroJn, t(x1), zeroJ, zeroJ, diag(J), -diag(J)))
  
  # Add sample size constraints
  model$A <- rbind(model$A,
                   c(z, rep(0, n + 4 * J)),
                   c(1-z, rep(0, n + 4 * J)),
                   c(rep(0, n), z, rep(0, 4 * J)),
                   c(rep(0, n), 1-z, rep(0, 4 * J)))
  
  # Add constraints such that each unit is used at most once
  model$A <- rbind(model$A,
                   cbind(diag(n), diag(n), zeronJ, zeronJ, zeronJ, zeronJ))
  
  return(model)
}


# =============================================================================
# run_rr
# =============================================================================
#' Randomized rounding of LP solution
#'
#'
#' @param x LP solution vector from Gurobi
#' @param n Number of units
#' @param z Treatment indicator
#' @return List with st_one (1-to-(k-1)) and st_km1 ((k-1)-to-1) match type assignments
#' @noRd
#' 
run_rr <- function(x, n, z, include = NULL) {  # Add include parameter...
  if (is.null(include)) {
    include <- rep(1, n)
  }
  km1_to_one <- x[1:n]
  one_to_km1  <- x[(n+1):(2*n)]
  
  # Zero out excluded units before rounding so they don't interfere
  # The LP should do this via constraints but floating point can leave
  # small fractional values for excluded units
  km1_to_one[include == 0] <- 0
  one_to_km1[include == 0] <- 0
  
  treated <- z == 1
  control <- z == 0
  
  # To make zeros and ones truly zeros and ones
  one_to_km1 <- round(one_to_km1, 6)
  km1_to_one <- round(km1_to_one, 6)
  
  # These will contain the randomized rounding results
  km1_to_one_rounded <- km1_to_one #store my results
  one_to_km1_rounded <- 1 - km1_to_one
  
  need <- round(sum(km1_to_one[treated]), 5) #i.e, I want ~20
  have <- sum(km1_to_one[treated] == 1)
  frac <- ! km1_to_one %in% c(0, 1) #who are my fractional units
  
  
  if (need - have == 1) { #if theres only one individual I need to have
    #I will sample one person
    use <- sample(1:sum(frac & treated), 1, prob = km1_to_one[frac & treated])
  } else if (need - have == 0) {
    use <- NULL
  } else {
    #sampling with the probability we want
    pik <- sampling::inclusionprobabilities(km1_to_one[frac & treated], need - have)
    use <- which(sampling::UPmidzuno(pik) == 1)
  }
  
  # Round treated units
  km1_to_one_rounded[which(frac & treated)] <- 0
  km1_to_one_rounded[which(frac & treated)[use]] <- 1
  one_to_km1_rounded[which(frac & treated)] <- 1
  one_to_km1_rounded[which(frac & treated)[use]] <- 0
  
  # Round control units
  need <- round(sum(km1_to_one[control]), 5)
  have <- sum(km1_to_one[control] == 1)
  
  if (need - have == 1) {
    use <- sample(1:sum(frac & control), 1, prob = km1_to_one[frac & control])
  } else if (need - have == 0) {
    use <- NULL
  } else {
    pik <- sampling::inclusionprobabilities(km1_to_one[frac & control], need - have)
    use <- which(sampling::UPmidzuno(pik) == 1)
  }
  
  # Controls: one_to_km1 is complement of km1_to_one
  km1_to_one_rounded[which(frac & control)] <- 0
  km1_to_one_rounded[which(frac & control)[use]] <- 1
  one_to_km1_rounded[which(frac & control)] <- 1 - km1_to_one_rounded[which(frac & control)]
  
  
  return(list(st_one = one_to_km1_rounded,
              st_km1 = km1_to_one_rounded))
}


# =============================================================================
# ktuples_rr_match  (main function)
# =============================================================================
#' Create k-tuples match via randomized rounding
#'
#' Runs the full RR workflow: LP to assign match types, randomized rounding,
#' then pairmatch within each type.
#'
#' @param cost List of distance matrices, one per stratum (rows=treated, cols=control)
#' @param z Treatment indicator
#' @param st Stratum assignments
#' @param covs Covariate matrix for balance (standardized by user if desired)
#' @param ps Propensity scores for trimming
#' @param k Match size (default 3)
#' @param n_rr Number of RR runs; returns the lowest-cost match (default 1)
#' @return List with \code{match} (named vector), \code{cost}, \code{opt_info}
#' @export
#' @importFrom optmatch fullmatch

ktuples_rr_match <- function(cost, z, st, covs, ps, k = 3, n_rr = 1) {
  stopifnot(k >= 3)
  stopifnot(requireNamespace("gurobi", quietly = TRUE))
  stopifnot(requireNamespace("sampling", quietly = TRUE))
  stopifnot(requireNamespace("optmatch", quietly = TRUE))
  
  S <- length(unique(st))
  st_fct <- factor(st, levels = sort(unique(st)), labels = seq_len(S))
  mc <- as.vector(table(z, st_fct)[1, ])
  mt <- as.vector(table(z, st_fct)[2, ])
  # Compute b, bstar, mt_star per stratum 
  bb      <- calc_b(mt = mt, mc = mc, k = k)
  mt_star <- bb$mt_star
  mc_star <- bb$mc_star
  b       <- bb$b
  bstar   <- bb$bstar
  
  match_vec <- rep(NA_integer_, length(z))
  names(match_vec) <- if (is.null(names(z))) seq_along(z) else names(z)
  total_cost <- 0
  last_match_id <- 0L
  opt_info_list <- vector("list", S)
  
  for (st_idx in seq_len(S)) {
    if (b[st_idx] <= 0 && bstar[st_idx] <= 0) next
    
    z_st    <- z[st_fct == st_idx]
    n_st    <- length(z_st)
    J       <- ncol(covs)
    covs_st <- covs[st_fct == st_idx, , drop = FALSE]
    cost_st <- cost[[st_idx]]
    
    if (b[st_idx] > 0 && bstar[st_idx] > 0) {
      include <- trim_excl(mt_star = mt_star[st_idx], mc_star = mc_star[st_idx],
                           mt = mt[st_idx], mc = mc[st_idx],
                           n = n_st, ps = ps[st_fct == st_idx], z = z_st)
    } else {
      include <- rep(1, n_st)
    }
    
    stratum_best_cost <- Inf
    stratum_best_one  <- NULL
    stratum_best_km1  <- NULL
    
    for (rr in seq_len(n_rr)) {
      
      # -------------------------------------------------------------------
      # STEP 1: Assign units to match types
      # -------------------------------------------------------------------
      
      inc_t <- include[z_st == 1] == 1  # which treated are included
      inc_c <- include[z_st == 0] == 1  # which controls are included
      
      if (b[st_idx] > 0 && bstar[st_idx] > 0) {
        # Both match types present — run LP + randomized rounding
        model   <- create_model(n = n_st, J = J,
                                b = b[st_idx], bstar = bstar[st_idx],
                                k = k, include = include,
                                covs = covs_st, z = z_st)
        result  <- gurobi::gurobi(model, params = list(OutputFlag = 0))
        rounded <- run_rr(x = result$x, n = n_st, z = z_st, include = include)
        
        # Intersect LP assignments with include mask so excluded units are never
        # placed in either submatrix (floating-point residuals are zeroed by
        # run_rr, but the & here is a belt-and-suspenders guard).
        idx_t_one <- (rounded$st_one[z_st == 1] == 1) & inc_t
        idx_c_one <- (rounded$st_one[z_st == 0] == 1) & inc_c
        idx_t_km1 <- (rounded$st_km1[z_st == 1] == 1) & inc_t
        idx_c_km1 <- (rounded$st_km1[z_st == 0] == 1) & inc_c
        
        # -------------------------------------------------------------------
        # STEP 2: Subset cost matrix for each type
        # -------------------------------------------------------------------
        cost_st_t <- cost_st[idx_t_one, idx_c_one, drop = FALSE]  # for one type
        cost_st_k <- cost_st[idx_t_km1, idx_c_km1, drop = FALSE]  # for km1 type
        
      } else if (b[st_idx] > 0) {
        # Only (k-1)T:1C matches (use full cost matrix directly)
        cost_st_k <- cost_st
        
      } else {
        # Only 1T:(k-1)C matches (use full cost matrix directly)
        cost_st_t <- cost_st
        
      }
      
      # -------------------------------------------------------------------
      # STEP 3: Build z vectors and run optmatch for each type
      # -------------------------------------------------------------------
      
      # one type (1T:(k-1)C) — only run if bstar > 0 (i.e. this type exists)
      one_to_km1_match <- NULL
      if (bstar[st_idx] > 0) {
        z_match_t <- c(rep(1, nrow(cost_st_t)), rep(0, ncol(cost_st_t)))
        names(z_match_t) <- c(rownames(cost_st_t), colnames(cost_st_t))
        # In the mixed case, RR produces an exact ratio so omit.fraction = 0.
        # optmatch_one_type handles both cases uniformly.
        one_to_km1_match <- optmatch_one_type(
          cost = cost_st_t, z = z_match_t,
          ntreated = nrow(cost_st_t), ncontrol = ncol(cost_st_t),
          k = k, b_st = 0L, nt_drop = 0L
        )
      }
      
      # km1 type ((k-1)T:1C) — only run if b > 0 (i.e. this type exists).
      km1_to_one_match <- NULL
      if (b[st_idx] > 0) {
        z_fm <- c(rep(1, nrow(cost_st_k)), rep(0, ncol(cost_st_k)))
        names(z_fm) <- c(rownames(cost_st_k), colnames(cost_st_k))
        # In the mixed case all treated are used so nt_drop = 0 and omit.fraction = 0;
        # in the single-type case nt_drop may be positive.  optmatch_one_type handles both.
        nt_drop <- mt[st_idx] - mt_star[st_idx]
        km1_to_one_match <- optmatch_one_type(
          cost = cost_st_k, z = z_fm,
          ntreated = nrow(cost_st_k), ncontrol = ncol(cost_st_k),
          k = k, b_st = b[st_idx], nt_drop = nt_drop
        )
      }
      
      # -------------------------------------------------------------------
      # STEP 4: Track best cost across n_rr attempts
      # -------------------------------------------------------------------
      tc <- calc_total_cost(one_to_km1_match, km1_to_one_match, z_st, cost_st)
      if (tc < stratum_best_cost) {
        stratum_best_cost <- tc
        stratum_best_one  <- one_to_km1_match
        stratum_best_km1  <- km1_to_one_match
      }
      
      
      if (b[st_idx] <= 0 || bstar[st_idx] <= 0) break
      
    } # end RR attempts loop
    
    # -------------------------------------------------------------------
    # STEP 5: Assign match IDs into the global match vector
    # -------------------------------------------------------------------
    if (stratum_best_cost < Inf) {
      
      # one type (1T:(k-1)C)
      if (!is.null(stratum_best_one)) {
        for (m in levels(stratum_best_one)) {
          units <- names(stratum_best_one)[which(stratum_best_one == m)]
          if (length(units) > 0) {
            last_match_id <- last_match_id + 1L
            for (u in units) {
              idx <- match(u, names(match_vec))
              if (!is.na(idx)) match_vec[idx] <- last_match_id
            }
          }
        }
      }
      
      # km1 type ((k-1)T:1C)
      if (!is.null(stratum_best_km1)) {
        for (m in levels(stratum_best_km1)) {
          units <- names(stratum_best_km1)[which(stratum_best_km1 == m)]
          if (length(units) > 0) {
            last_match_id <- last_match_id + 1L
            for (u in units) {
              idx <- match(u, names(match_vec))
              if (!is.na(idx)) match_vec[idx] <- last_match_id
            }
          }
        }
      }
      
      total_cost <- total_cost + stratum_best_cost
      opt_info_list[[st_idx]] <- list(cost = stratum_best_cost)
    }
    
  } # end stratum loop
  
  list(match = match_vec, cost = total_cost, opt_info = opt_info_list)
}
