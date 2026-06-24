#' Create a k-tuples match for a single stratum
#'
#' @param cost Matrix of distances between treated (rows) and control (columns) units within the stratum
#' @param z Vector of treatment assignments for units within the stratum (0 for control, 1 for treated)
#' @param solver Solver to use for the network problem. Either 'rrelaxiv' or 'rlemon'.
#' 'rrelaxiv' can be downloaded from "https://github.com/josherrickson/rrelaxiv/"
#' @param k Total number of units in each match (default 3 for triples)
#'
#' @return Named list with three elements: \code{match}, \code{cost}, and
#'   \code{opt_info}. \code{match} is a named vector with unit names as names and
#'   values equal to the match ID (integer) if matched, \code{NA} otherwise.
#'   \code{cost} is the total cost of the match. \code{opt_info} contains
#'   technical output from the optimization solver (optmatch or network flow).
#'
#' @export
#'
#' @examples
#' set.seed(10)
#' n <- 20
#' x <- rnorm(n, 0, 1)
#' nt <- floor(n * 0.62)
#' nc <- n - nt
#' z <- c(rep(1, nt), rep(0, nc))
#' dist <- dist_mahal(data.frame(x = x), z, rep(1, n))[[1]]
#' ktuples_network_st(cost = dist, z = z, solver = "rlemon")
#'
#' @import rlemon
#' @import rcbalance
#' @importFrom optmatch fullmatch

ktuples_network_st <- function (cost, z, solver = "rrelaxiv", k = 3)
{
  if (solver == "rrelaxiv" && !requireNamespace("rrelaxiv", quietly = TRUE)) {
    warning("Package 'rrelaxiv' needed if \"solver\" parameter set to \"rrelaxiv\". \n
            It can be downloaded from \"https://github.com/josherrickson/rrelaxiv/\". \n
            Switching solver to 'rlemon' instead. \n")
    solver <- "rlemon"
  }
  # Check inputs
  stopifnot(is.vector(z) & all((z==0)|(z==1)))
  ntreated <- sum(z)
  ncontrol <- sum(1-z)
  if (ntreated==0){
    warning(paste0("A stratum with ", ncontrol, " controls has zero treated individuals.\n",
                   "No matches produced for this stratum.\n"))
    return(NULL)
  }
  if (ncontrol==0){
    warning(paste0("A stratum with ", ntreated, " treated units has zero control individuals.\n",
                   "No matches produced for this stratum.\n"))
    return(NULL)
  }
  stopifnot(k >= 3)
  stopifnot((dim(cost)[1])==ntreated) # number of rows must match number of treated units
  stopifnot((dim(cost)[2])==ncontrol) # number of columns must match number of control units

  # Save names of units before reordering by treatment status
  if (!is.null(names(z))) {
    old_names <- names(z)
  } else if (!is.null(rownames(cost)) & !is.null(colnames(cost))) {
    old_names <- rep(NA, length(z))
    old_names[z==1] <- rownames(cost)
    old_names[z==0] <- colnames(cost)
  } else {
    old_names <- 1:length(z)
  }
  # Reorder cost matrix if not in same order as z
  cost <- cost[old_names[z == 1], , drop = FALSE]
  cost <- cost[, old_names[z == 0], drop = FALSE]

  # Put treated first, then number 1,...,Sample Size
  o <- order(1-z)
  z <- z[o]
  names(z) <- 1:length(z)
  rownames(cost) <- 1:nrow(cost)
  colnames(cost) <- (nrow(cost) + 1):length(z)

  km1 <- k - 1L
  
  # Use optmatch when all matches are of one type (same treated:control ratio)
  use_optmatch <- TRUE
  
  # Compute b, bstar, mt_star, mc_star via Proposition 1
  res_b    <- calc_b(mt = ntreated, mc = ncontrol, k = k)
  b_st     <- res_b$b
  bstar_st <- res_b$bstar
  mt_st    <- res_b$mt_star
  mc_st    <- res_b$mc_star
  nmatches <- b_st + bstar_st
  
  if (mt_st < ntreated & mc_st < ncontrol) {
    # Both treated and control units dropped — cannot use optmatch
    nt_drop <- ntreated - mt_st
    use_optmatch <- FALSE
    warning(paste0("In one stratum, both treated and control units will not be matched. \n",
                   nt_drop, " treated will not be matched. \n"))
  } else if (mt_st < ntreated) {
    # More treated than the design can accommodate — drop the excess
    nt_drop <- ntreated - mt_st
    warning(paste0("In one stratum, treated individuals exceed (k-1) times the controls. \n",
                   nt_drop, " treated will not be matched. \n"))
  } else {
    nt_drop <- 0
  }
  
  if (nmatches < 0) stop("The number of matches to be made, b_st + bstar_st, must be nonnegative.")
  
  # If all matches will be (k-1)T:1C but controls need to be dropped,
  #   do not use optmatch
  if (b_st == nmatches & ncontrol > nmatches) {
    use_optmatch <- FALSE
  }
  m <- NULL
  step3_result <- NULL
  match_sets <- list()
  match_ids <- integer(0)
  full_bound <- NA_real_
  # If all matches are of one type and no exceptions occurred, then use optmatch.
  # Delegate to the shared helper so RR and network pipelines are identical here.
  if (use_optmatch & (b_st == 0 | b_st == nmatches)) {
    m <- optmatch_one_type(cost = cost, z = z, ntreated = ntreated,
                           ncontrol = ncontrol, k = k, b_st = b_st,
                           nt_drop = nt_drop)

    # Build matched sets directly from fullmatch output
    match_levels <- levels(m)
    for (m_no in seq_along(match_levels)) {
      m_id <- match_levels[m_no]
      m_units <- names(m[!is.na(m) & m == m_id])
      t_units <- as.integer(m_units[m_units %in% rownames(cost)])
      c_units <- as.integer(m_units[m_units %in% colnames(cost)])
      if (length(t_units) > 0 && length(c_units) > 0) {
        match_sets[[length(match_sets) + 1L]] <- c(t_units, c_units)
        match_ids <- c(match_ids, m_no)
      }
    }
    
  } else {

    # Step 1 network
    net1temp <- step1network(ntreated = ntreated, ncontrol = ncontrol,
                             nmatches = nmatches, cost = cost)
    net1 <- net1temp$net1

    # Run the minimum cost flow algorithm on the network
    res1 <- rcbalance::callrelax(net1, solver=solver)
    if ((res1$crash==1)) stop("First step crashed")
    if ((!res1$feasible)) stop("First step infeasible")

    # Summary table of matched pairs from first match
    tb <- data.frame("treated" = net1$startn, "control" = net1$endn,
                     "used" = res1$x, "costStep1" = net1temp$cost01)[1:net1temp$nedges, ]
    tb <- tb[tb$used==1,]
    tb$triple <- 1:nmatches

    # Step 2 network (adds 1 unit per pair; step 3 will add k-3 more for k>3)
    # Pass b_st, bstar_st to ensure step 2 produces correct 2T:1C vs 1T:2C split
    # (required for step 3 feasibility when k>3; equivalent for k=3)
    net2temp <- step2network(tb = tb, ntreated = ntreated, ncontrol = ncontrol,
                             nt_drop = nt_drop, cost = cost, b_st = b_st, bstar_st = bstar_st)
    net2 <- net2temp$net2

    # Run the minimum cost flow algorithm on the network
    res2 <- rcbalance::callrelax(net2, solver=solver)
    if ((res2$crash==1)) stop("Second step crashed")
    if ((!res2$feasible)) stop("Second step infeasible")

    # Summary table of matched triples combining the two steps
    tb2 <- data.frame("triple" = net2$startn, "used" = res2$x,
                      "costStep2" = net2temp$cost02)[1:net2temp$nedges, ]
    tb2$third <- net2temp$ids
    tb2 <- tb2[tb2$used==1, ]
    tb2 <- tb2[order(tb2$triple), ]
    ot <- cbind(tb, tb2)
    ot <- ot[, c("triple", "treated", "control", "third", "costStep1", "costStep2")]
    ot$nOfTreated <- 1L + (ot$third<=ntreated)

    # Calculate bound on the total cost based on the corresponding full match
    full_bound <- calc_bound(ncontrol = ncontrol, nt_drop = nt_drop, nmatches = nmatches,
                             cost = cost, z = z, ot = ot, k = k)

    # Step 3: add k-3 more units when k>3 (optmatch for each case)
    step3_result <- NULL
    if (k > 3) {
      step3_result <- step3network(ot = ot, ntreated = ntreated, ncontrol = ncontrol,
                                    cost = cost, k = k)
      ot <- step3_result$ot
    }

    # Build matched sets from network output table
    ot_valid <- ot[!is.na(ot$triple), , drop = FALSE]
    for (i in seq_len(nrow(ot_valid))) {
      units_in_match <- c(ot_valid$treated[i], ot_valid$control[i], ot_valid$third[i])
      if (k > 3) {
        for (j in 4:k) {
          col_nm <- paste0("unit", j)
          if (col_nm %in% names(ot_valid) && !is.na(ot_valid[[col_nm]][i])) {
            units_in_match <- c(units_in_match, ot_valid[[col_nm]][i])
          }
        }
      }
      match_sets[[length(match_sets) + 1L]] <- as.integer(units_in_match)
    }
    match_ids <- as.integer(ot_valid$triple)
  }

  all_units <- as.integer(unlist(match_sets, use.names = FALSE))
  un <- length(unique(all_units[!is.na(all_units)]))
  expected_units <- k * length(match_sets)
  if (un != expected_units) {
    warning(paste0("Issue: expected ", expected_units,
                   " unique matched individuals but found ", un))
  }

  total_cost <- 0
  if (length(match_sets) > 0) {
    total_cost <- calc_total_cost_from_sets(
      match_sets = lapply(match_sets, as.character),
      z = z,
      cost = cost
    )
  }
  if (use_optmatch & (b_st == 0 | b_st == nmatches)) {
    # Full match is equal to k-tuples match in this case
    full_bound <- total_cost
  }

  # Build match vector: names = unit names, values = match ID or NA
  unit_names <- as.character(old_names)
  match_vec <- rep(NA_integer_, length(unit_names))
  names(match_vec) <- unit_names
  for (i in seq_along(match_sets)) {
    triple_id <- match_ids[i]
    orig_units <- old_names[o[match_sets[[i]]]]
    for (unit in orig_units) {
      idx <- match(as.character(unit), unit_names)
      if (!is.na(idx)) match_vec[idx] <- triple_id
    }
  }

  # Build opt_info from solver output
  if (use_optmatch & (b_st == 0 | b_st == nmatches)) {
    opt_info <- list(method = "optmatch", result = m, bound = full_bound)
  } else {
    opt_info <- list(method = "network", res1 = res1, res2 = res2, bound = full_bound)
    if (k > 3 && !is.null(step3_result)) {
      opt_info$step3 <- step3_result
    }
  }

  return(list(match = match_vec, cost = total_cost, opt_info = opt_info))
}
