# K-stage composition. Matching is run once for the entire candidate-S grid.
# Common malformed controls fail before a solver is called; infeasibility that
# depends on the selected rows or S remains a candidate-specific failure.
.long_workflow_validate_penalty <- function(value, name, K) {
  if (is.numeric(value) && length(value) != 1L)
    stop(name, " must be scalar, or use a list for stage/branch values")
  inspect <- function(z) {
    if (is.list(z)) {
      nm <- names(z)
      if (!length(z) || (!is.null(nm) &&
          (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm))))
        stop(name, " lists must be nonempty with unique nonempty names when named")
      invisible(lapply(z, inspect))
    } else if (!is.numeric(z) || is.complex(z) || !length(z) ||
               any(!is.finite(z)) || any(z < 0))
      stop(name, " values must be finite and nonnegative")
  }
  inspect(value)
  if (is.list(value)) {
    nm <- names(value)
    global <- !is.null(nm) && all(grepl("^(root|[01]+|k[1-9][0-9]*/(root|[01]+))$", nm))
    if (!global && length(value) != K) stop(name, " stage list must have K entries")
  }
  invisible(NULL)
}

.long_workflow_validate_controls <- function(design, matching, stratification) {
  resolve <- function(fun, control) {
    defaults <- lapply(formals(fun)[setdiff(names(formals(fun)),
      c("X", "A", "rules", "S"))], eval)
    defaults[names(control)] <- control
    defaults
  }
  m <- resolve(match_longitudinal, matching)
  s <- resolve(stratify_longitudinal, stratification)
  for (item in list(m, s)) if (!is.null(item$solver) && !is.function(item$solver))
    stop("solver must be NULL or a function(model, params)")
  longitudinal_match_solver_controls(m$solver_control, design$K)
  for (nm in c("C_bal", "C_tar")) longitudinal_match_cap(m[[nm]], nm)
  targets <- longitudinal_match_targets(m$target_means, design$K)
  md <- prepare_longitudinal_design(design$X, design$A, design$extra,
    ratios = design$ratios, scale = m$scale, active = design$active)
  for (k in seq_len(design$K))
    longitudinal_match_validate_target_stage(targets[[k]], md, k)
  for (nm in c("lambda_balance", "lambda_target"))
    .long_workflow_validate_penalty(m[[nm]], nm, design$K)
  sd <- prepare_longitudinal_design(design$X, design$A, design$extra,
    design$rules, design$ratios, weights = s$weights,
    cumulative_history = s$cumulative_history, active = design$active)
  for (nm in c("max_iter", "solver_threads", "kmeans_nstart"))
    .long_strata_number(s[[nm]], nm, lower = 1, integer = TRUE)
  .long_strata_number(s$seed, "seed", upper = .Machine$integer.max, integer = TRUE)
  .long_strata_number(s$time_limit, "time_limit", strict_lower = TRUE)
  for (nm in c("tol", "C_rat", "C_reg_count")) .long_strata_number(s[[nm]], nm)
  for (nm in c("b_fol_min", "b_cell_min"))
    .long_strata_number(s[[nm]], nm, upper = 1, strict_lower = TRUE)
  if (!is.logical(s$verbose) || length(s$verbose) != 1L || is.na(s$verbose))
    stop("verbose must be TRUE or FALSE")
  if (!is.null(s$size_bounds) && (!is.numeric(s$size_bounds) || is.complex(s$size_bounds) ||
      !length(s$size_bounds) || any(!is.finite(s$size_bounds)) || any(s$size_bounds <= 0)))
    stop("size_bounds must be NULL or positive finite numeric values")
  # A named branch list may intentionally describe only retained branches.
  # Its completeness and feature lengths are resolved after matching.
  for (nm in c("lambda_balance", "lambda_ratio"))
    .long_workflow_validate_penalty(s[[nm]], nm, design$K)
  z <- s$lambda_regime; G <- length(sd$rules)
  if (!is.numeric(z) || is.complex(z) || !length(z) || any(!is.finite(z)) ||
      any(z < 0) || !length(z) %in% c(1L, G))
    stop("lambda_regime must contain one or G finite nonnegative values")
  if (G && length(z) == G && !is.null(names(z)) &&
      (anyDuplicated(names(z)) || !setequal(names(z), names(sd$rules))))
    stop("Named lambda_regime values must match the regime names")
  invisible(NULL)
}

run_longitudinal_design <- function(X, A, rules = NULL, S,
    balance_features = NULL, ratios = NULL,
    matching = list(), stratification = list(), active = NULL,
    on_error = c("stop", "continue")) {
  on_error <- match.arg(on_error)
  design <- prepare_longitudinal_design(
    X, A, balance_features = balance_features, rules = rules,
    ratios = ratios, scale = FALSE, active = active)
  if (!is.numeric(S) || is.complex(S) || !length(S) || any(!is.finite(S)) ||
      any(S < 1 | S != floor(S) | S > .Machine$integer.max) || anyDuplicated(S))
    stop("S must contain distinct positive integers")
  S <- as.integer(S)
  matching <- design_control(matching, match_longitudinal,
                             c("X", "A", "balance_features", "ratios", "active"))
  stratification <- design_control(stratification, stratify_longitudinal,
    c("X", "A", "rules", "S", "balance_features", "ratios", "active"))
  .long_workflow_validate_controls(design, matching, stratification)
  matching_warnings <- character()
  fit <- withCallingHandlers(do.call(match_longitudinal, c(list(
    X = design$X, A = design$A, balance_features = design$extra,
    ratios = design$ratios, active = design$active), matching)), warning = function(w) {
      matching_warnings <<- c(matching_warnings, conditionMessage(w))
    })
  idx <- fit$matched_index
  if (!length(idx)) stop("Empty final matched sample")
  subset_rows <- function(x) if (is.null(x)) NULL else x[idx, , drop = FALSE]
  matched_X <- lapply(design$X, subset_rows)
  matched_rules <- if (is.null(design$rules)) NULL else lapply(design$rules, subset_rows)
  matched_features <- lapply(design$extra, subset_rows)
  partitions <- list(); records <- vector("list", length(S))
  for (j in seq_along(S)) {
    s <- S[j]; warnings <- character()
    value <- tryCatch(withCallingHandlers(do.call(stratify_longitudinal, c(list(
      X = matched_X, A = design$A[idx, , drop = FALSE], rules = matched_rules,
      S = s, balance_features = matched_features, ratios = design$ratios,
      active = design$active[idx, , drop = FALSE]), stratification)), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
      }), error = function(e) { if (on_error == "stop") stop(e); e })
    failed <- inherits(value, "error")
    if (!failed) partitions[[as.character(s)]] <- value
    solver_status <- if (failed) value$solver_status else value$status
    records[[j]] <- data.frame(S = s, status = if (failed) "error" else "ok",
      error_class = if (failed) paste(class(value), collapse = ";") else NA_character_,
      error_message = if (failed) conditionMessage(value) else NA_character_,
      warnings = paste(warnings, collapse = "\n"),
      solver_status = if (length(solver_status)) as.character(solver_status)[1L] else NA_character_,
      feasible_incumbent = if (!failed) TRUE else
        if (inherits(value, c("design_no_incumbent", "design_invalid_incumbent"))) FALSE else NA,
      stringsAsFactors = FALSE)
  }
  list(matched_index = idx, matching = fit, partitions = partitions, input = design,
       candidate_status = do.call(rbind, records), warnings = matching_warnings,
       control = list(ratios = design$ratios, matching = matching,
                      stratification = stratification, S = S, on_error = on_error))
}
