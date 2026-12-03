# Generic two-stage binary-treatment workflow.
# All feature matrices and decision vectors are supplied by the caller.

matching_result_record <- function(fit, n, allowed = seq_len(n), elapsed) {
  if (inherits(fit, "error")) return(list(status = "error", message = conditionMessage(fit),
    solver_status = fit$solver_status, elapsed = elapsed))
  i <- fit$index
  good <- is.numeric(i) && all(is.finite(i)) && !anyDuplicated(i) &&
    all(i == floor(i) & i %in% allowed) && isTRUE(fit$diagnostic$feasibility_check$valid)
  if (!good) return(list(status = "error", message = "Invalid or unchecked incumbent",
    diagnostic = fit$diagnostic, elapsed = elapsed))
  list(status = if (length(i)) "ok" else "empty_matching", index = i,
    diagnostic = fit$diagnostic, elapsed = elapsed)
}

validate_matching_result <- function(fit, n, allowed = seq_len(n)) {
  record <- matching_result_record(fit, n, allowed, elapsed = NA_real_)
  if (!record$status %in% c("ok", "empty_matching")) stop(record$message)
  fit
}

design_control <- function(control, fun, reserved) {
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyNA(names(control)) || any(!nzchar(names(control))) ||
       anyDuplicated(names(control)))))
    stop("control must be a uniquely named list")
  unknown <- setdiff(names(control), names(formals(fun)))
  if (length(unknown)) stop("Unknown control fields: ", paste(unknown, collapse = ", "))
  forbidden <- intersect(names(control), c(reserved, "return_model"))
  if (length(forbidden)) stop("Use the dedicated arguments, not control, for: ",
                               paste(forbidden, collapse = ", "))
  control
}

design_arguments <- function(fun, required, defaults, control) {
  control <- design_control(control, fun, names(required))
  for (name in names(control)) defaults[name] <- control[name]
  c(required, defaults)
}

run_stage_one_matching <- function(X1, A1, features = NULL, control = list()) {
  X1 <- design_matrix(X1, "X1")
  A1 <- validate_binary_vector(A1, nrow(X1), "A1")
  extra <- design_matrix(features, "stage1", nrow(X1), allow_null = TRUE, allow_zero_cols = TRUE)
  args <- design_arguments(match_stage_one,
    list(X = X1, A1 = A1, balance_extra = extra),
    list(target_X1_mean = colMeans(X1)), control)
  fit <- do.call(match_stage_one, args)
  validate_matching_result(
    list(index = fit$matched_index, diagnostic = extract_matching_diagnostics(fit)), nrow(X1))
}

run_stage_two_matching <- function(X1, X2, A1, A2, idx1, features = NULL, control = list()) {
  X1 <- design_matrix(X1, "X1")
  X2 <- design_matrix(X2, "X2", nrow(X1))
  A1 <- validate_binary_vector(A1, nrow(X1), "A1")
  A2 <- validate_binary_vector(A2, nrow(X1), "A2")
  features <- validate_balance_features(features, nrow(X1))
  if (!is.numeric(idx1) || !length(idx1) || any(!is.finite(idx1)) ||
      any(idx1 != floor(idx1)) || anyDuplicated(idx1) || any(!idx1 %in% seq_len(nrow(X1))))
    stop("idx1 must contain unique valid original-row indices")
  i1 <- idx1[A1[idx1] == 1]
  i0 <- idx1[A1[idx1] == 0]
  if (!length(i1) || !length(i0)) stop("Empty first-stage branch")
  args <- design_arguments(match_stage_two,
    list(X1 = X1, X2 = X2, A1 = A1, A2 = A2, index1 = i1, index3 = i0,
         balance_extra_stage1 = features$stage1, balance_extra_stage2 = features$stage2),
    list(target_X1_mean = colMeans(X1),
         target_X2_a1_mean = colMeans(X2[i1, , drop = FALSE]),
         target_X2_a0_mean = colMeans(X2[i0, , drop = FALSE])), control)
  fit <- do.call(match_stage_two, args)
  validate_matching_result(
    list(index = fit$matched_index, diagnostic = extract_matching_diagnostics(fit)), nrow(X1), idx1)
}

run_stratification <- function(X1, X2, A1, A2, rules = NULL, features = NULL,
                               S, control = list(), seed = 1L) {
  X1 <- design_matrix(X1, "X1")
  X2 <- design_matrix(X2, "X2", nrow(X1))
  A1 <- validate_binary_vector(A1, nrow(X1), "A1")
  A2 <- validate_binary_vector(A2, nrow(X1), "A2")
  rules <- validate_regime_rules(rules, nrow(X1))
  features <- validate_balance_features(features, nrow(X1))
  if (!is.numeric(S) || length(S) != 1L || !is.finite(S) || S < 1 || S != floor(S))
    stop("S must be a positive integer")
  args <- design_arguments(stratify_sample,
    list(X1 = X1, X2 = X2, A1 = A1, A2 = A2, regime_rules = rules, S = S,
         balance_extra_stage1 = features$stage1, balance_extra_stage2 = features$stage2),
    list(), control)
  set.seed(seed)
  fit <- do.call(stratify_sample, args)
  if (length(fit$stratum) != nrow(X1) || anyNA(fit$stratum) ||
      length(unique(fit$stratum)) != S || !isTRUE(fit$follower_support_ok) ||
      !isTRUE(fit$path_support_ok) || (length(rules) && is.null(fit$follower_cell_count)))
    stop("Returned partition failed support/assignment validation")
  list(stratum = fit$stratum, cells = fit$follower_cell_count,
    homogeneity = stratification_diagnostics(X1, X2, A1, fit$stratum,
                                            w_X1 = args$w_X1, w_X2 = args$w_X2),
    solver = fit[c("status", "history_obj", "history_dist", "history_penalty", "history_shift",
                   "history_gap", "history_runtime")],
    balance = fit[c("slack_tc1", "slack_tc2_a1", "slack_tc2_a0", "slack_regime",
                    "regime_weight_discrepancy", "ratio_discrepancy", "path_count")])
}

design_error_record <- function(x, status = "error") {
  list(status = status, message = conditionMessage(x), solver_status = x$solver_status)
}

subset_regime_rules <- function(rules, idx) {
  if (is.null(rules)) return(NULL)
  lapply(rules, function(r) lapply(r, `[`, idx))
}

# Reconcile treatment ratios across both matching steps and stratification.
# Omitted ratios inherit from the previous stage; explicit conflicts are errors.
resolve_design_controls <- function(matching, stratification) {
  if (!is.list(matching) || (length(matching) &&
      (is.null(names(matching)) || anyNA(names(matching)) ||
       anyDuplicated(names(matching)) || any(!names(matching) %in% c("stage_one", "stage_two")))))
    stop("matching must be a list with stage_one and/or stage_two controls")
  one <- if (is.null(matching$stage_one)) list() else matching$stage_one
  two <- if (is.null(matching$stage_two)) list() else matching$stage_two
  one <- design_control(one, match_stage_one, c("X", "A1", "balance_extra"))
  two <- design_control(two, match_stage_two,
    c("X1", "X2", "A1", "A2", "index1", "index3", "balance_extra_stage1", "balance_extra_stage2"))
  # Preserve an explicitly chosen baseline target through the second selection.
  # An explicit stage-two value (including NULL) still takes precedence.
  if ("target_X1_mean" %in% names(one) && !"target_X1_mean" %in% names(two))
    two["target_X1_mean"] <- one["target_X1_mean"]
  stratification <- design_control(stratification, stratify_sample,
    c("X1", "X2", "A1", "A2", "regime_rules", "S", "balance_extra_stage1", "balance_extra_stage2"))
  probability <- function(x) {
    if (!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) || any(x <= 0) || any(x != floor(x)))
      stop("Treatment ratios must contain two positive integers")
    x[1] / sum(x)
  }
  r1 <- if (is.null(one$ratio)) c(1, 1) else one$ratio
  r2 <- if (is.null(two$ratios))
    list(stage1 = r1, stage2_a1 = c(1, 1), stage2_a0 = c(1, 1)) else two$ratios
  if (!is.list(r2) || length(r2) != 3L || anyDuplicated(names(r2)) ||
      !setequal(names(r2), c("stage1", "stage2_a1", "stage2_a0")))
    stop("stage_two$ratios must contain stage1, stage2_a1 and stage2_a0")
  probabilities <- vapply(r2, probability, numeric(1))
  if (abs(probability(r1) - probabilities[["stage1"]]) > 1e-12)
    stop("First-stage treatment ratios disagree between matching steps")
  one$ratio <- r1
  two$ratios <- r2
  for (name in names(r2)) {
    key <- paste0("ratio_", name)
    if (!is.null(stratification[[key]]) &&
        abs(probability(stratification[[key]]) - probability(r2[[name]])) > 1e-12)
      stop("Treatment ratio disagrees between matching and stratification: ", name)
    stratification[[key]] <- r2[[name]]
  }
  list(matching = list(stage_one = one, stage_two = two), stratification = stratification)
}

# The caller supplies optional balance features. No regime expansion is implicit.
run_sequential_design <- function(X1, X2, A1, A2, rules = NULL, S, features = NULL,
    matching = list(stage_one = list(), stage_two = list()),
    stratification = list(), seed = 1L) {
  X1 <- design_matrix(X1, "X1")
  X2 <- design_matrix(X2, "X2", nrow(X1))
  A1 <- validate_binary_vector(A1, nrow(X1), "A1")
  A2 <- validate_binary_vector(A2, nrow(X1), "A2")
  rules <- validate_regime_rules(rules, nrow(X1))
  features <- validate_balance_features(features, nrow(X1))
  if (!is.numeric(S) || !length(S) || any(!is.finite(S)) ||
      any(S < 1 | S != floor(S)) || anyDuplicated(S))
    stop("S must contain distinct positive integers")
  controls <- resolve_design_controls(matching, stratification)
  first <- run_stage_one_matching(X1, A1, features$stage1, controls$matching$stage_one)
  second <- run_stage_two_matching(X1, X2, A1, A2, first$index, features,
                                   controls$matching$stage_two)
  idx <- second$index
  if (!length(idx)) stop("Empty final matched sample")
  matched_rules <- subset_regime_rules(rules, idx)
  matched_features <- lapply(features, function(x) if (is.null(x)) NULL else x[idx, , drop = FALSE])
  partitions <- setNames(lapply(S, function(s) {
    run_stratification(X1[idx, , drop = FALSE], X2[idx, , drop = FALSE], A1[idx], A2[idx],
                       matched_rules, matched_features, s, controls$stratification, seed)
  }), as.character(S))
  list(stage_one = first, stage_two = second, matched_index = idx,
       partitions = partitions, control = controls)
}
