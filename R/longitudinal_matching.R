# K-decision sequential matching, manuscript_v11 equations (1)--(4).
# This opt-in implementation leaves the two-decision replay code unchanged.
# Source longitudinal_input.R and matching.R before using the public runner.

longitudinal_match_indices <- function(selected, n) {
  if (is.logical(selected)) {
    if (length(selected) != n || anyNA(selected))
      stop("selected must be a logical vector of length n without missing values.")
    selected <- which(selected)
  }
  if (!is.numeric(selected) || any(!is.finite(selected)) ||
      any(selected != floor(selected)) || any(selected < 1 | selected > n) ||
      anyDuplicated(selected))
    stop("selected must contain distinct original-sample row indices in 1:n.")
  if (!length(selected)) stop("Cannot construct matching from an empty selected sample.")
  sort(as.integer(selected))
}

longitudinal_match_cap <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0)
    stop(name, " must be a finite nonnegative scalar.")
  as.numeric(value)
}

# A scalar applies to all features. Otherwise supply a list of length K, whose
# entries are scalar/feature vectors or named branch lists of those vectors.
# A global named branch list can use root/bit strings or k<stage>/<branch>.
longitudinal_match_penalty <- function(value, stage, branch, p, K, name) {
  if (is.list(value)) {
    nm <- names(value)
    if (!is.null(nm) && (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)))
      stop(name, " list names must be unique and nonempty.")
    global <- length(value) && !is.null(nm) &&
      all(grepl("^(root|[01]+|k[1-9][0-9]*/(root|[01]+))$", nm))
    if (global) {
      present <- intersect(c(paste0("k", stage, "/", branch), branch), nm)
      if (length(present) != 1L)
        stop(name, " must specify exactly one value for stage ", stage,
             ", branch '", branch, "'.")
      value <- value[[present]]
    } else {
      if (length(value) != K)
        stop(name, " must be a scalar, a K-stage list, or a named branch list.")
      stage_keys <- intersect(c(paste0("stage", stage), paste0("k", stage),
                                as.character(stage)), nm)
      value <- if (length(stage_keys) == 1L) value[[stage_keys]] else value[[stage]]
    }
    if (is.list(value)) {
      if (is.null(names(value)) || anyNA(names(value)) ||
          any(!nzchar(names(value))) || anyDuplicated(names(value)) ||
          !branch %in% names(value))
        stop(name, " at stage ", stage, " must specify branch '", branch, "'.")
      value <- value[[branch]]
    }
  } else if (length(value) != 1L) {
    stop(name, " must be a scalar or a list with one entry per decision point.")
  }
  if (!is.numeric(value) || !length(value) %in% c(1L, p) ||
      any(!is.finite(value)) || any(value < 0))
    stop(name, " at stage ", stage, ", branch '", branch,
         "' must be nonnegative, finite, and scalar or length ", p, ".")
  rep(value, length.out = p)
}

longitudinal_match_targets <- function(targets, K) {
  if (is.null(targets)) return(vector("list", K))
  if (!is.list(targets) || length(targets) > K)
    stop("targets must be a list with at most K stage entries.")
  # Named stage lists can be sparse, e.g. list(stage3 = list(`00` = ...)).
  nm <- names(targets)
  if (!is.null(nm)) {
    if (anyNA(nm) || any(!grepl("^(stage)?[1-9][0-9]*$", nm)))
      stop("Named targets must use stage1, ..., stageK (or 1, ..., K).")
    at <- as.integer(sub("^stage", "", nm))
    if (anyNA(at) || any(at > K) || anyDuplicated(at))
      stop("Named targets must identify distinct stages in 1:K.")
    out <- vector("list", K)
    out[at] <- targets
    return(out)
  }
  length(targets) <- K
  targets
}

longitudinal_match_validate_target_stage <- function(value, design, stage) {
  if (is.null(value)) return(invisible(NULL))
  if (!is.list(value) || is.null(names(value)) || anyNA(names(value)) ||
      any(!nzchar(names(value))) || anyDuplicated(names(value)) ||
      any(!names(value) %in% names(design$branches[[stage]])))
    stop("targets[[", stage, "]] must be a named list of observed history branches.")
  p <- ncol(design$X[[stage]])
  for (branch in names(value)) {
    z <- value[[branch]]
    if (!is.numeric(z) || length(z) != p || any(!is.finite(z)))
      stop("Target at stage ", stage, ", branch '", branch,
           "' must contain ", p, " finite raw covariate means.")
  }
  invisible(NULL)
}

# selected always refers to rows of the original sample. targets contains raw
# contemporaneous covariate means, not scaled or augmented balance features.
# At stage k, new benchmarks are computed BEFORE optimization; all earlier
# targets and their branch keys are carried forward without recomputation.
build_longitudinal_match_model <- function(
    design, k, selected, targets = NULL,
    lambda_balance = 0.1, lambda_target = 0.1, C_bal = 5, C_tar = 5) {
  if (!is.list(design) || !is.numeric(design$n) || length(design$n) != 1L ||
      !is.numeric(design$K) || length(design$K) != 1L)
    stop("design must be returned by prepare_longitudinal_design().")
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
      k != floor(k) || k < 1L || k > design$K)
    stop("k must be a decision point in 1:design$K.")
  n <- design$n
  K <- design$K
  k <- as.integer(k)
  selected <- longitudinal_match_indices(selected, n)
  C_bal <- longitudinal_match_cap(C_bal, "C_bal")
  C_tar <- longitudinal_match_cap(C_tar, "C_tar")
  targets <- longitudinal_match_targets(targets, K)
  for (ell in seq_len(K))
    longitudinal_match_validate_target_stage(targets[[ell]], design, ell)

  active_branches <- function(ell) names(design$branches[[ell]])[
    vapply(design$branches[[ell]], function(mask) any(mask[selected]), logical(1))]
  if (k > 1L) {
    for (ell in seq_len(k - 1L)) {
      if (is.null(targets[[ell]]) || !length(targets[[ell]]) ||
          any(!active_branches(ell) %in% names(targets[[ell]])))
        stop("Missing frozen targets for earlier stage ", ell,
             "; pass the targets returned by the preceding model builder.")
    }
  }
  current <- setNames(vector("list", length(active_branches(k))), active_branches(k))
  for (branch in names(current)) {
    override <- targets[[k]][[branch]]
    rows <- selected[design$branches[[k]][[branch]][selected]]
    current[[branch]] <- if (is.null(override)) {
      colMeans(design$X[[k]][rows, , drop = FALSE])
    } else override
  }
  targets[[k]] <- current
  targets_scaled <- vector("list", K)
  for (ell in seq_len(k)) {
    targets_scaled[[ell]] <- lapply(targets[[ell]], function(value)
      (value - design$centers[[ell]]) / design$scales[[ell]])
  }

  # Accumulate sparse triplets; no dense row-by-variable model is materialized.
  sparse_i <- sparse_j <- sparse_x <- list()
  row_info <- list()
  groups <- list()
  var_info <- list(data.frame(
    index = seq_len(n), label = sprintf("m[%d]", seq_len(n)), type = "B",
    stage = NA_integer_, branch = NA_character_, family = "selection",
    feature = NA_integer_, feature_name = NA_character_, stringsAsFactors = FALSE))
  obj <- rep(1, n)
  lb <- rep(0, n)
  upper <- numeric(n)
  upper[selected] <- 1
  rhs <- numeric()
  sense <- character()
  next_var <- n
  next_row <- 0L

  add_row <- function(coef, slack, ell, branch, family, feature,
                      feature_name, sign, sense_value = "<") {
    next_row <<- next_row + 1L
    keep <- which(coef != 0)
    cols <- c(keep, slack)
    vals <- c(coef[keep], if (length(slack)) -1 else numeric())
    sparse_i[[next_row]] <<- rep.int(next_row, length(cols))
    sparse_j[[next_row]] <<- cols
    sparse_x[[next_row]] <<- vals
    label <- paste(ell, branch, family, feature, sign, sep = ":")
    row_info[[next_row]] <<- data.frame(
      row = next_row, label = label, stage = ell, branch = branch,
      family = family, feature = feature, feature_name = feature_name,
      sign = sign, stringsAsFactors = FALSE)
    rhs[next_row] <<- 0
    sense[next_row] <<- sense_value
    next_row
  }

  add_discrepancy <- function(coefficients, ell, branch, family, penalty, cap) {
    p <- ncol(coefficients)
    feature_names <- colnames(coefficients)
    if (is.null(feature_names)) feature_names <- paste0("x", seq_len(p))
    variables <- next_var + seq_len(p)
    first_row <- next_row + 1L
    if (p) {
      labels <- sprintf("delta[%d,%s,%s,%d]", ell, branch, family, seq_len(p))
      var_info[[length(var_info) + 1L]] <<- data.frame(
        index = variables, label = labels, type = "C", stage = ell,
        branch = branch, family = family, feature = seq_len(p),
        feature_name = feature_names, stringsAsFactors = FALSE)
      next_var <<- next_var + p
      obj <<- c(obj, -penalty)
      lb <<- c(lb, numeric(p))
      upper <<- c(upper, rep(cap, p))
      for (j in seq_len(p)) {
        add_row(coefficients[, j], variables[j], ell, branch, family,
                j, feature_names[j], 1L)
        add_row(-coefficients[, j], variables[j], ell, branch, family,
                j, feature_names[j], -1L)
      }
    }
    groups[[length(groups) + 1L]] <<- list(
      stage = ell, branch = branch, family = family,
      rows = if (p) seq.int(first_row, next_row) else integer(),
      variables = variables, feature_names = feature_names,
      penalty = penalty, cap = cap)
  }

  for (ell in seq_len(k)) {
    alpha <- design$ratios[ell, 1L]
    beta <- design$ratios[ell, 2L]
    treatment <- design$A[, ell]
    for (branch in names(targets[[ell]])) {
      mask <- as.numeric(design$branches[[ell]][[branch]])
      eligible <- any(design$active[as.logical(mask), ell])
      balance <- sweep(design$balance[[ell]], 1L,
                       mask * (design$rho[ell] * treatment - (1 - treatment)), "*")
      target <- sweep(design$X_scaled[[ell]], 2L,
                      targets_scaled[[ell]][[branch]], "-")
      target <- sweep(target, 1L, mask, "*")
      target_penalty <- longitudinal_match_penalty(
        lambda_target, ell, branch, ncol(target), K, "lambda_target")
      if (eligible) {
        balance_penalty <- longitudinal_match_penalty(
          lambda_balance, ell, branch, ncol(balance), K, "lambda_balance")
        add_discrepancy(balance, ell, branch, "balance", balance_penalty, C_bal)
      }
      # C.6 removes assignment comparisons at stopped decisions, not target
      # preservation. Stopped subjects retain their selection variables and
      # all previously imposed constraints, including their branch targets.
      add_discrepancy(target, ell, branch, "target", target_penalty, C_tar)
      if (!eligible) next
      ratio_row <- add_row(mask * (beta * treatment - alpha * (1 - treatment)),
                           integer(), ell, branch, "ratio", NA_integer_,
                           NA_character_, 1L, "=")
      groups[[length(groups) + 1L]] <- list(
        stage = ell, branch = branch, family = "ratio", rows = ratio_row,
        variables = integer(), feature_names = character(),
        penalty = numeric(), cap = 0)
    }
  }
  variables <- do.call(rbind, var_info)
  rows <- do.call(rbind, row_info)
  model <- list(
    A = Matrix::sparseMatrix(i = unlist(sparse_i, use.names = FALSE),
                            j = unlist(sparse_j, use.names = FALSE),
                            x = unlist(sparse_x, use.names = FALSE),
                            dims = c(next_row, next_var)),
    obj = obj, modelsense = "max", rhs = rhs, sense = sense,
    vtype = variables$type, lb = lb, ub = upper,
    varnames = variables$label, constrnames = rows$label)
  metadata <- list(
    n = n, K = K, stage = k, selected = selected,
    active_branches = lapply(targets[seq_len(k)], names),
    variables = variables, rows = rows, groups = groups, row_groups = groups,
    C_bal = C_bal, C_tar = C_tar, ratios = design$ratios[seq_len(k), , drop = FALSE],
    eligible_branches = lapply(design$eligible_branches[seq_len(k)], names))
  list(model = model, targets = targets, targets_scaled = targets_scaled,
       metadata = metadata)
}

# Always use a finite solve budget. A supplied TimeLimit replaces the default
# WorkLimit; supplying both budgets is rejected rather than silently choosing one.
longitudinal_match_solver_controls <- function(control, K) {
  if (!is.list(control)) stop("solver_control must be a named parameter list or K such lists.")
  per_stage <- length(control) > 0L && all(vapply(control, is.list, logical(1)))
  if (per_stage && length(control) != K)
    stop("Per-stage solver_control must contain exactly K lists.")
  controls <- if (per_stage) control else rep(list(control), K)
  lapply(controls, function(params) {
    if (length(params) && (is.null(names(params)) || anyNA(names(params)) ||
        any(!nzchar(names(params))) || anyDuplicated(names(params))))
      stop("Each solver parameter must have a distinct nonempty name.")
    if (all(c("TimeLimit", "WorkLimit") %in% names(params)))
      stop("Specify only one finite budget: TimeLimit or WorkLimit.")
    for (name in names(params)) {
      value <- params[[name]]
      valid <- length(value) == 1L &&
        ((is.numeric(value) && is.finite(value)) ||
           (is.character(value) && !is.na(value) && nzchar(value)))
      if (!valid) stop("Solver parameter ", name, " must be a finite scalar or nonempty string.")
    }
    defaults <- list(Threads = 1L, Seed = 0L, OutputFlag = 0L)
    defaults[names(params)] <- params
    budget_names <- intersect(c("TimeLimit", "WorkLimit"), names(defaults))
    if (!length(budget_names)) {
      defaults$WorkLimit <- 200
      budget_names <- "WorkLimit"
    }
    budget <- defaults[[budget_names]]
    if (!is.numeric(budget) || !is.finite(budget) || budget <= 0)
      stop(budget_names, " must be a finite positive number.")
    for (name in c("Threads", "Seed")) {
      value <- defaults[[name]]
      if (!is.numeric(value) || value < 0 || value != floor(value))
        stop(name, " must be a nonnegative integer.")
    }
    if (!is.numeric(defaults$OutputFlag) || !defaults$OutputFlag %in% c(0, 1))
      stop("OutputFlag must be 0 or 1.")
    defaults
  })
}

match_longitudinal <- function(
    X, A, balance_features = NULL, ratios = NULL, target_means = NULL,
    lambda_balance = 0.1, lambda_target = 0.1, C_bal = 5, C_tar = 5,
    scale = TRUE,
    solver_control = list(Threads = 1L, Seed = 0L, OutputFlag = 0L, WorkLimit = 200),
    solver = NULL, active = NULL) {
  design <- prepare_longitudinal_design(
    X = X, A = A, balance_features = balance_features, ratios = ratios,
    scale = scale, active = active)
  controls <- longitudinal_match_solver_controls(solver_control, design$K)
  targets <- longitudinal_match_targets(target_means, design$K)
  if (is.null(solver)) {
    if (!requireNamespace("gurobi", quietly = TRUE))
      stop("The gurobi package is required to solve matching models; use the builder to inspect them.")
    solver <- gurobi::gurobi
  }
  if (!is.function(solver)) stop("solver must be NULL or a function(model, params).")
  if (!exists("check_matching_solution", mode = "function"))
    stop("Source matching.R before running match_longitudinal().")

  selected <- seq_len(design$n)
  stages <- vector("list", design$K)
  for (k in seq_len(design$K)) {
    built <- build_longitudinal_match_model(
      design, k, selected, targets, lambda_balance, lambda_target, C_bal, C_tar)
    result <- solver(built$model, controls[[k]])
    if (!is.list(result) || is.null(result$x))
      stop("Stage ", k, " matching returned no feasible incumbent; check the caps, ratios, and solver budget.")
    checked <- check_matching_solution(built$model, result, design$n)
    if (!isTRUE(checked$valid))
      stop("Stage ", k, " incumbent failed the independent constraint, bound, or binary feasibility check.")
    index <- unname(which(result$x[seq_len(design$n)] > 0.5))
    if (!length(index))
      stop("Stage ", k, " matching retained no observations; the selected sample is empty.")
    if (any(!index %in% selected))
      stop("Stage ", k, " incumbent violated sequential sample nesting.")
    targets <- built$targets
    slack_rows <- built$metadata$variables$family != "selection"
    slacks <- built$metadata$variables[slack_rows, , drop = FALSE]
    slacks$value <- result$x[slacks$index]
    solver_summary <- result[intersect(c("status", "objval", "objbound", "mipgap",
      "runtime", "work", "nodecount"), names(result))]
    diagnostics <- list(result = solver_summary, retained = length(index),
                        feasibility_check = checked, solver_params = controls[[k]],
                        nesting_ok = TRUE)
    stages[[k]] <- list(
      index = index, matched_index = index, s = result$x[seq_len(design$n)],
      slacks = slacks, targets = targets[seq_len(k)],
      targets_scaled = built$targets_scaled[seq_len(k)], metadata = built$metadata,
      diagnostics = diagnostics, feasibility_check = checked,
      solver_params = controls[[k]])
    selected <- index
  }
  list(matched_index = selected, stages = stages, targets = targets,
       target_means = targets, design = design)
}
