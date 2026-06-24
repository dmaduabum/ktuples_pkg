.step3_unit_cost <- function(triple_id, unit_id, triple_prefix, ot, cost, ntreated) {
  if (triple_prefix == "C") {
    sum(cost[unit_id, as.vector(ot$control[triple_id]) - ntreated])
  } else {
    sum(cost[as.vector(ot$treated[triple_id]), unit_id - ntreated])
  }
}

step3_run_one_case <- function(cost_mat, triple_ids, unit_ids, triple_prefix, unit_prefix,
                               n_add, ot, ot_new, cost, ntreated) {
  n_triples <- length(triple_ids)
  n_units <- length(unit_ids)
  if (n_triples == 0 || n_units == 0 || n_add == 0) {
    return(list(ot_new = ot_new, cost_step3 = 0, optmatch_result = NULL))
  }
  # cost_mat: rows = "treated" (units to add), cols = "control" (triples)
  rownames(cost_mat) <- paste0(unit_prefix, unit_ids)
  colnames(cost_mat) <- paste0(triple_prefix, triple_ids)
  # Rows = candidates to attach, cols = triples. transpose so optmatch ROWS =
  # focal triples each receiving controls = n_add units from columns (candidate pool).
  # Reciprocal fullmatch(cost_mat, ..., min.controls = 1/n_add) intermittently hits
  # infeasible omit.fraction; pairmatch formulation matches ktuples_rr CASE A subgraphs.
  tc <- t(cost_mat)
  rownames(tc) <- paste0(triple_prefix, triple_ids)
  colnames(tc) <- paste0(unit_prefix, unit_ids)
  z_pm <- c(rep(1, nrow(tc)), rep(0, ncol(tc)))
  names(z_pm) <- c(rownames(tc), colnames(tc))

  fm <- suppressWarnings(optmatch::pairmatch(tc,
    controls = n_add,
    data = z_pm,
    remove.unmatchables = TRUE
  ))

  cost_added <- 0
  triple_names <- paste0(triple_prefix, triple_ids)
  triples_unmatched <- character(0)
  triples_incomplete <- character(0)
  for (j in seq_len(n_triples)) {
    triple_id <- triple_ids[j]
    tn <- triple_names[j]
    match_id <- fm[tn]
    if (length(match_id) != 1L || is.na(match_id)) {
      triples_unmatched <- c(triples_unmatched, tn)
      next
    }
    matched <- names(fm)[!is.na(fm) & fm == match_id]
    matched <- matched[startsWith(matched, unit_prefix)]
    matched_ids <- as.integer(sub(paste0("^", unit_prefix), "", matched))
    if (length(matched_ids) < n_add) {
      triples_incomplete <- c(triples_incomplete, tn)
    }
    for (a in seq_len(min(length(matched_ids), n_add))) {
      ot_new[[paste0("unit", 3 + a)]][triple_id] <- matched_ids[a]
      cost_added <- cost_added + .step3_unit_cost(triple_id, matched_ids[a],
        triple_prefix, ot, cost, ntreated)
    }
  }

  if (length(triples_unmatched) || length(triples_incomplete)) {
    parts <- character(0)
    if (length(triples_unmatched)) {
      parts <- c(parts, paste0("unmatched: ", paste(triples_unmatched, collapse = ", ")))
    }
    if (length(triples_incomplete)) {
      parts <- c(parts, paste0(
        "fewer than ", n_add, " additions: ",
        paste(triples_incomplete, collapse = ", ")
      ))
    }
    warning("step3 pairmatch: ", paste(parts, collapse = "; "), call. = FALSE)
  }
  list(ot_new = ot_new, cost_step3 = cost_added, optmatch_result = fm)
}

#' Third step of the k-tuples match algorithm (for k > 3)
#'
#' Adds k-3 additional units to each triple from step 2. Triples with two treated
#' receive k-3 more treated; triples with two controls receive k-3 more controls.
#' Uses two separate optmatch calls, one for each case.
#'
#' @param ot Data.frame from step 2 with columns: triple, treated, control, third,
#'   costStep1, costStep2, nOfTreated
#' @param ntreated Number of treated units
#' @param ncontrol Number of control units
#' @param cost Cost matrix (rows = treated, cols = control)
#' @param k Total number of units per match (must be > 3)
#'
#' @return Named list with `ot` (updated match table with additional unit columns
#'   and costStep3), `cost_step3` (additional cost from this step), and
#'   `optmatch_2t`, `optmatch_1t` (optmatch results for each case, if run).
#' @noRd
#' @importFrom optmatch pairmatch
step3network <- function(ot, ntreated, ncontrol, cost, k) {
  stopifnot(k > 3)
  stopifnot(nrow(cost) == ntreated)
  stopifnot(ncol(cost) == ncontrol)

  n_add <- k - 3L

  # Split triples by type: 2T:1C vs 1T:2C
  idx_2t <- which(ot$nOfTreated == 2L)
  idx_1t <- which(ot$nOfTreated == 1L)

  units_in_triples <- c(ot$treated, ot$control, ot$third)
  remaining_treated <- setdiff(1:ntreated, units_in_triples)
  remaining_controls <- setdiff((ntreated + 1):(ntreated + ncontrol), units_in_triples)

  ot_new <- ot
  for (i in 4:k) ot_new[[paste0("unit", i)]] <- NA_integer_

  # Case 1: Add k-3 treated to 2T:1C triples. Rows = remaining treated, cols = triples.
  # Cost[i,j] = sum(cost[treated_i, controls_in_triple_j])
  cost_2t <- matrix(Inf, nrow = length(remaining_treated), ncol = length(idx_2t))
  for (j in seq_along(idx_2t)) {
    ctrl <- ot$control[idx_2t[j]]
    for (i in seq_along(remaining_treated)) {
      cost_2t[i, j] <- sum(cost[remaining_treated[i], as.vector(ctrl) - ntreated])
    }
  }
  res_2t <- step3_run_one_case(cost_2t, idx_2t, remaining_treated, "C", "T",
    n_add, ot, ot_new, cost, ntreated)
  ot_new <- res_2t$ot_new

  # Case 2: Add k-3 controls to 1T:2C triples. Rows = triples, cols = remaining controls.
  # Cost[i,j] = sum(cost[treated_in_triple_i, control_j]). Triples = "treated", controls = "control"
  cost_1t <- matrix(Inf, nrow = length(idx_1t), ncol = length(remaining_controls))
  for (j in seq_along(idx_1t)) {
    trt <- ot$treated[idx_1t[j]]
    for (i in seq_along(remaining_controls)) {
      cost_1t[j, i] <- sum(cost[as.vector(trt), remaining_controls[i] - ntreated])
    }
  }
  res_1t <- step3_run_one_case(t(cost_1t), idx_1t, remaining_controls, "T", "C",
    n_add, ot, res_2t$ot_new, cost, ntreated)

  list(
    ot = res_1t$ot_new,
    cost_step3 = res_2t$cost_step3 + res_1t$cost_step3,
    optmatch_2t = res_2t$optmatch_result,
    optmatch_1t = res_1t$optmatch_result
  )
}
