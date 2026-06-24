#' Second network of the k-tuples match algorithm
#'
#' Creates the network that is used in the second step of the k-tuples match.
#' This network has edges between previously constructed pair matches
#' to the remaining available units. Each pair receives 1 additional unit.
#' (Step 3 will add the remaining k-3 units for k>3.)
#'
#' @param tb Data.frame containing a summary from first step.
#' Columns include `treated`, `control`, `used`, `costStep1`, `triple`
#' @param ntreated Number of treated units
#' @param ncontrol Number of control units
#' @param nt_drop Number of treated units to be dropped
#' @param cost The cost matrix to be used in the optimization. Number of rows
#' should equal `ntreated` and number of columns should equal `ncontrol`
#' @param b_st Number of (k-1)T:1C matches (pairs that receive a treated in step 2)
#' @param bstar_st Number of 1T:(k-1)C matches (pairs that receive a control in step 2).
#'   For feasibility, step 2 must add exactly b_st treated and bstar_st controls
#'   so that step 3 (k>3) has enough remaining units.
#'
#' @return Named list with four elements: `net2` contains the network,
#' `cost02` contains the true costs of the edges in the network before
#' they are manipulated for the purposes of the network optimization,
#' `nedges` contains the number of edges between pairs and remaining units,
#' and `ids` contains the names of the remaining individual involved in each edge.
#' The network `net2` is itself a named list, containing five elements:
#' `startn`, `endn`, `ucap`, `cost`, `b`. These describe the starting node,
#' ending node, capacity, cost, and supply of each of the edges in the network.
#' @noRd

step2network <- function(tb, ntreated, ncontrol, nt_drop, cost, b_st = NULL, bstar_st = NULL) {
  stopifnot(nrow(cost) == ntreated)
  stopifnot(ncol(cost) == ncontrol)

  # Network 2 has used pairs vs unused individuals
  # Each pair receives 1 additional unit (step 3 will add k-3 more for k>3)
  # Demand split: b_st pairs get treated (-> 2T:1C), bstar_st get control (-> 1T:2C)
  # When b_st/bstar_st provided, use them for feasibility (needed when k>3)
  # Otherwise use k=3 formula: (mt_st - nmatches, 2*nmatches - mt_st) = (b_st, bstar_st)

  nmatches <- nrow(tb)
  ij <- 1:nmatches

  # Create node numbers for unused individuals
  # unmatched_id contains id numbers for individuals not matched in first match
  # unmatched_node assigns them node numbers
  unmatched_id <- (1:(ntreated+ncontrol))
  unmatched_id <- unmatched_id[!is.element(unmatched_id, c(tb$treated, tb$control))]
  unmatched_node <- nmatches+1:length(unmatched_id)

  # Nodes
  # 1 to nmatches are the used pairs, the next length(unmatched_id) are the unused units (control or treated)
  nodes2 <- c(ij,unmatched_node)

  # Add a source and a sink
  source <- length(nodes2)+1
  sinkT <- length(nodes2)+2
  sinkC <- length(nodes2)+3
  nodes2 <- c(nodes2,source,sinkT,sinkC)

  # Flow supply/demand (1 unit per pair)
  # Use b_st/bstar_st when provided (ensures feasibility for k>3 step 3)
  if (!is.null(b_st) && !is.null(bstar_st)) {
    treated_demand <- b_st
    control_demand <- bstar_st
  } else {
    treated_demand <- ntreated - nt_drop - nmatches
    control_demand <- (2 * nmatches) - ntreated + nt_drop
  }
  b2 <- c(rep(0, length(nodes2) - 3),
          nmatches,
          -treated_demand,
          -control_demand)

  # Edges
  # Pair-unused edges
  # Start at each pair going to unused individual 1, then repeat for remaining unused:
  #     Pair1 to unused1, pair2 to unused1, ...
  startn2 <- rep(ij,length(unmatched_node))
  endn2 <- rep(unmatched_node, each = nmatches)
  # Create the costs
  cost2 <- matrix(NA,nmatches,length(unmatched_node))
  rownames(cost2) <- ij
  colnames(cost2) <- unmatched_node
  for (p in ij){
    whoi <- tb$treated[p] # Treated in the pair
    whoj <- tb$control[p] # Control in the pair
    for (u in (unmatched_node-nmatches)){
      who_unmatched <- unmatched_id[u] # Unused person to add
      # Cost is always treated-control
      #    Between unused person and whoever has opposite treatment in the pair
      if (who_unmatched<=ntreated) cost2[p,u] <- cost[who_unmatched, whoj - ntreated]
      else cost2[p, u] <- cost[whoi, who_unmatched - ntreated]
    }
  }
  cost2 <- as.vector(cost2)
  # Drop any edges that have infinite cost
  startn2 <- startn2[cost2 < Inf]
  endn2 <- endn2[cost2 < Inf]
  ids2 <- rep(unmatched_id, each = nmatches)
  ids2 <- ids2[cost2 < Inf]
  cost2 <- cost2[cost2 < Inf]
  nedges2 <- length(startn2)

  # Source-pair edges (cost 0)
  startn2 <- c(startn2, rep(source, nmatches))
  endn2 <- c(endn2, ij)
  cost2 <- c(cost2, rep(0, nmatches))

  # Unused person - corresponding sink edges (cost 0)
  startn2 <- c(startn2, unmatched_node)
  for (u in (unmatched_node-nmatches)) {
    who_unmatched <- unmatched_id[u]
    if (who_unmatched<=ntreated) endn2 <- c(endn2, sinkT)
    else endn2 <- c(endn2, sinkC)
  }
  cost2 <- c(cost2, rep(0, length(unmatched_node)))

  # Add stability increment and convert to integers
  cost02 <- cost2
  cost2 <- (cost2 + 1)/1e-05
  cost2 <- round(cost2)

  # Every edge has capacity 1
  ucap2 <- c(rep(1L, length(startn2)))

  # If none of the edges end at sinkT, remove it and change the number of sinkC accordingly
  if (!sinkT %in% endn2) {
    endn2[endn2 == sinkC] <- sinkC - 1
    nodes2 <- nodes2[-length(nodes2)]
    b2 <- b2[-sinkT]
    sinkC <- sinkC - 1
    sinkT <- NA
  }

  # If none of the edges end at sinkC, remove it
  if (!sinkC %in% endn2) {
    nodes2 <- nodes2[-length(nodes2)]
    b2 <- b2[-sinkC]
    sinkC <- NA
  }
  net2 = list(startn = startn2, endn = endn2, ucap = ucap2, cost = cost2, b = b2)

  return(list(net2 = net2, cost02 = cost02, nedges = nedges2, ids = ids2))
}
