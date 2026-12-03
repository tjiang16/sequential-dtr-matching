# Attach outcomes to an already completed K-stage design. Y is in ORIGINAL
# input-row order; this wrapper subsets it once using the saved matched indices.
# Augmentation defaults to external OLS on the unmatched cohort complement (K=2).
# Supplied predictions support general K and must carry explicit matched-row IDs.
# Historical within-matched cross-fitting requires the explicit *_crossfit method.
analyze_longitudinal_design <- function(design_fit, Y, S = NULL,
    method = c("hajek", "augmented", "bootstrap", "augmented_crossfit", "bootstrap_crossfit"),
    control = list(), history_bases = NULL, predictions = NULL, prediction_ids = NULL) {
  method <- match.arg(method)
  if (!method %in% c("augmented", "bootstrap") &&
      any(!vapply(list(history_bases, predictions, prediction_ids), is.null, TRUE)))
    stop("External bases/predictions belong to the augmented or bootstrap method; historical cross-fitting uses control")
  if (method == "bootstrap" && (!is.null(predictions) || !is.null(prediction_ids)))
    stop("Bootstrap must refit both pools; already fitted predictions cannot be reused")
  matching_input <- design_fit$matching$design
  # Matching intentionally has no regime rules. The workflow's input retains
  # the full cohort and its rules; older saved fixtures may have only matching.
  original <- if (is.null(design_fit$input)) matching_input else design_fit$input
  partitions <- design_fit$partitions
  idx <- design_fit$matched_index
  if (!is.list(original) || is.null(original$n) || !is.list(matching_input) || !is.list(partitions) ||
      !length(partitions) || is.null(names(partitions)) ||
      !is.numeric(idx) || !length(idx) || any(!is.finite(idx)) ||
      any(idx != floor(idx)) || anyDuplicated(idx) ||
      any(idx < 1L | idx > original$n))
    stop("design_fit must be a completed run_longitudinal_design result")
  same_matrices <- function(left, right) is.list(left) && is.list(right) &&
    length(left) == length(right) && all(vapply(seq_along(left), function(k)
      identical(unname(left[[k]]), unname(right[[k]])), TRUE))
  if (!identical(original$n, matching_input$n) || !identical(original$K, matching_input$K) ||
      !identical(unname(original$A), unname(matching_input$A)) ||
      !same_matrices(original$X, matching_input$X))
    stop("Saved workflow input does not match the matching cohort actions/covariates")
  if (!is.null(design_fit$matching$matched_index) &&
      (!is.numeric(design_fit$matching$matched_index) ||
       !identical(as.numeric(idx), as.numeric(design_fit$matching$matched_index))))
    stop("Saved workflow matched indices differ from the matching result")
  if (!is.numeric(Y) || is.complex(Y) || !is.null(dim(Y)) ||
      length(Y) != original$n || any(!is.finite(Y)))
    stop("Y must be a complete finite outcome vector in the ORIGINAL design input-row order")
  if (is.null(S)) {
    if (length(partitions) != 1L) stop("Specify S when the design contains several partitions")
    S <- names(partitions)
  }
  if (length(S) != 1L || is.na(S) || !as.character(S) %in% names(partitions))
    stop("S must select one saved partition")
  partition <- partitions[[as.character(S)]]
  d <- partition$design
  if (!is.list(d) || d$n != length(idx) ||
      !identical(unname(d$A), unname(original$A[idx, , drop = FALSE])) ||
      length(partition$stratum) != length(idx))
    stop("Saved partition is not aligned with the matching result")
  # Previously saved full-decision fits did not include an eligibility field.
  original_active <- if (is.null(original$active)) matrix(TRUE, original$n, original$K) else original$active
  matching_active <- if (is.null(matching_input$active)) matrix(TRUE, original$n, original$K) else matching_input$active
  if (!identical(unname(original_active), unname(matching_active)))
    stop("Saved workflow input eligibility differs from the matching cohort")
  if (is.null(d$active)) d$active <- matrix(TRUE, d$n, d$K)
  if (!identical(unname(d$active), unname(original_active[idx, , drop = FALSE])))
    stop("Saved partition eligibility is not aligned with the matching result")
  if (is.null(d$rules) || !length(d$rules))
    stop("The saved partition must contain the candidate rules used for estimation")
  if (!is.null(original$rules)) {
    if (!is.list(original$rules) || !length(original$rules) ||
        is.null(names(original$rules)) || anyNA(names(original$rules)) ||
        anyDuplicated(names(original$rules)) ||
        !setequal(names(original$rules), names(d$rules)))
      stop("Full-cohort and saved partition regime names differ")
    for (g in names(d$rules)) {
      full_rule <- longitudinal_binary_matrix(original$rules[[g]], original$n, original$K,
                                               paste0("Full-cohort rule ", g))
      matched_rule <- longitudinal_binary_matrix(d$rules[[g]], length(idx), original$K,
                                                  paste0("Partition rule ", g))
      if (!identical(unname(full_rule[idx, , drop = FALSE]), unname(matched_rule)))
        stop("Full-cohort and saved partition regime actions differ: ", g)
    }
  }
  if (length(original$X) != length(d$X) ||
      !all(vapply(seq_along(d$X), function(k)
        identical(unname(d$X[[k]]), unname(original$X[[k]][idx, , drop = FALSE])), logical(1))))
    stop("Saved partition covariates do not match the selected original rows")
  reserved <- c("X", "Y", "A", "strata", "rules", "q_ref", "ratios", "active", "source_id")
  common <- list(Y = Y[idx], A = d$A, strata = partition$stratum,
                 rules = d$rules, active = d$active)
  if (method == "hajek") {
    control <- design_control(control, estimate_hajek_longitudinal, reserved)
    result <- do.call(estimate_hajek_longitudinal,
                     c(common, list(q_ref = d$q), control))
  } else if (method == "augmented_crossfit") {
    control <- design_control(control, fit_longitudinal_outcomes, reserved)
    fitted <- do.call(fit_longitudinal_outcomes,
      c(list(X = d$X), common, list(source_id = idx), control))
    result <- do.call(estimate_augmented_longitudinal,
      c(common, list(predictions = fitted$predictions, q_ref = d$q)))
    result$outcome_fit <- fitted
  } else if (method == "bootstrap_crossfit" ||
             (method == "bootstrap" && identical(control$estimator, "hajek"))) {
    control <- design_control(control, bootstrap_longitudinal, reserved)
    result <- do.call(bootstrap_longitudinal,
      c(common, list(X = d$X, q_ref = d$q, source_id = idx), control))
  } else {
    if (method == "augmented")
      control <- design_control(control, estimate_augmented_variance_longitudinal,
        c(reserved, "predictions"))
    fitted <- NULL
    if (!is.null(predictions)) {
      if (method != "augmented") stop("Supplied predictions support analytic augmentation only; bootstrap must refit both pools")
      if (!identical(as.character(prediction_ids), as.character(idx)))
        stop("prediction_ids must equal saved matched original row IDs in order")
      if (!is.null(history_bases)) stop("Do not supply history_bases with already fitted predictions")
    } else {
      if (!is.null(prediction_ids)) stop("prediction_ids requires predictions")
      if (original$K != 2L || any(!original_active))
        stop("Default external outcome fitting requires two active decisions; for other designs supply external predictions")
      if (is.null(original$rules) || !length(original$rules))
        stop("External training requires full-cohort rules in design_fit$input; matched-only rules are insufficient")
      train_idx <- setdiff(seq_len(original$n), idx)
      if (!length(train_idx)) stop("No unmatched training rows remain; supply independently fitted predictions")
      if (is.null(history_bases))
        stop("Supply complete pre-decision history_bases in original-row order, including the intended matching/stratification features; raw X is not substituted automatically")
      align <- function(z) { rownames(z) <- as.character(seq_len(original$n)); z }
      cohort <- list(id = seq_len(original$n), A = align(original$A), Y = Y,
        rules = lapply(original$rules, align), history_bases = history_bases)
      cohort <- external_two_stage_data(cohort, training = TRUE)
      train <- external_two_stage_subset(cohort, train_idx)
      target <- external_two_stage_subset(cohort, idx)
      if (method == "bootstrap") {
        control <- design_control(control, bootstrap_external_two_stage,
          c("train", "target", "strata", "q_ref", "ratios"))
        result <- do.call(bootstrap_external_two_stage,
          c(list(train = train, target = target, strata = partition$stratum, q_ref = d$q), control))
      } else {
        fitted <- fit_external_outcomes_two_stage(train, target)
        predictions <- fitted$predictions
      }
    }
    if (method == "augmented") {
      control <- design_control(control, estimate_augmented_variance_longitudinal,
        c(reserved, "predictions"))
      result <- do.call(estimate_augmented_variance_longitudinal,
        c(common, list(predictions = predictions, q_ref = d$q), control))
      result$outcome_fit <- fitted
      result$prediction_ids <- idx
    }
  }
  result$design_link <- list(matched_index = idx, S = as.character(S),
                             n_original = original$n, n_matched = length(idx))
  result
}
