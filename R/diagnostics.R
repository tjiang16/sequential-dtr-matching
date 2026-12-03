## Descriptive stratification diagnostics and design-error classification.
within_total_ss_ratio <- function(x, strata) {
  x <- as.matrix(x)
  total <- sum(sweep(x, 2L, colMeans(x), "-")^2)
  if (!is.finite(total) || total <= 0) return(NA_real_)
  within <- sum(vapply(split(seq_len(nrow(x)), strata), function(idx) {
    block <- x[idx, , drop = FALSE]
    sum(sweep(block, 2L, colMeans(block), "-")^2)
  }, numeric(1L)))
  within / total
}

stratification_diagnostics <- function(X1, X2, A1, strata, w_X1 = NULL, w_X2 = NULL) {
  X1 <- design_matrix(X1, "X1")
  X2 <- design_matrix(X2, "X2", nrow(X1))
  A1 <- validate_binary_vector(A1, nrow(X1), "A1")
  if (length(strata) != nrow(X1) || anyNA(strata)) stop("strata must align with the input rows")
  weights <- function(w, p) {
    if (is.null(w)) return(rep(1, p))
    if (!is.numeric(w) || length(w) != p || any(!is.finite(w)) || any(w < 0))
      stop("Distance weights must be finite nonnegative vectors of the appropriate length")
    w
  }
  x <- standardize_balance_features(X1, nrow(X1))
  z <- standardize_balance_features(X2, nrow(X2))
  wx <- weights(w_X1, ncol(x)); wz <- weights(w_X2, ncol(z))
  # Phi agrees with the solver's weighted distance. The other ratios retain
  # their original unweighted covariate-homogeneity interpretation.
  phi <- cbind(sweep(x, 2, sqrt(wx), "*"),
               sweep((A1 == 1L) * z, 2, sqrt(wz), "*"),
               sweep((A1 == 0L) * z, 2, sqrt(wz), "*"))
  history <- cbind(x, z)
  branch_ratio <- function(a) {
    idx <- A1 == a
    if (!any(idx)) return(NA_real_)
    within_total_ss_ratio(history[idx, , drop = FALSE], strata[idx])
  }
  c(phi_wss_ratio = within_total_ss_ratio(phi, strata),
    baseline_wss_ratio = within_total_ss_ratio(x, strata),
    history_A1_0_wss_ratio = branch_ratio(0L),
    history_A1_1_wss_ratio = branch_ratio(1L))
}

follower_support_requirements <- function(data, rules, S, b_fol_min) {
  ## Retain known totals/bounds even when no feasible partition is found.
  rows <- list()
  add_cell <- function(g, decision, branch, mask) {
    total <- sum(mask)
    rows[[length(rows) + 1L]] <<- data.frame(
      regime = g, decision = decision, branch = branch, stratum = seq_len(S),
      count = NA_real_, total = total,
      minimum = max(2L, floor(b_fol_min * total / S)), support_ok = NA
    )
  }
  for (g in names(rules)) {
    rule <- rules[[g]]
    followers <- data$A1 == rule$A1 & data$A2 == rule$A2
    add_cell(g, 1L, "empty", followers)
    for (a in 0:1) {
      if (any(data$A1 == rule$A1 & data$A1 == a)) {
        add_cell(g, 2L, paste0("A1=", a), followers & data$A1 == a)
      }
    }
  }
  do.call(rbind, rows)
}

classify_design_error <- function(error) {
  if (inherits(error, "design_no_incumbent")) {
    if (identical(error$solver_status, "INFEASIBLE")) return("solver_infeasible")
    if (identical(error$solver_status, "TIME_LIMIT")) return("time_limit_no_incumbent")
    return("solver_no_incumbent")
  }
  support_errors <- c("follower-count constraints are infeasible",
                      "overall stratum and k=1 branch-cell lower bounds are infeasible",
                      "Each A1 branch must contain at least S units")
  if (any(vapply(support_errors, grepl, logical(1L),
                 x = conditionMessage(error), fixed = TRUE))) {
    return("support_infeasible")
  }
  "error"
}
