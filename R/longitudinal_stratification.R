# K-decision stratification, V11 Section 3.3, equations (5)--(8).
# The old two-decision stratifier remains unchanged. Conditional on the centers,
# squared distances are linear assignment costs, so each assignment step is a MILP.

.long_strata_number <- function(x, name, lower = 0, upper = Inf,
                                integer = FALSE, strict_lower = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L ||
      !is.finite(x) || x > upper ||
      (if (strict_lower) x <= lower else x < lower) ||
      (integer && x != floor(x)))
    stop(name, " has an invalid value.", call. = FALSE)
  if (integer) as.integer(x) else as.numeric(x)
}

# Global branch keys are either root/bit strings or k<stage>/<branch>. A list
# indexed by decision point can instead supply common or branch-specific values.
.long_strata_penalty <- function(value, design, kind) {
  label <- paste0("lambda_", kind)
  K <- design$K
  global_names <- unlist(lapply(seq_len(K), function(k) {
    b <- names(design$branches[[k]])
    c(b, paste0("k", k, "/", b))
  }), use.names = FALSE)
  is_global <- is.list(value) && length(value) && !is.null(names(value)) &&
    all(names(value) %in% global_names)
  if (!is.numeric(value) && !is.list(value))
    stop(label, " must be a scalar or a list by stage/branch.", call. = FALSE)
  if (is.numeric(value) && length(value) != 1L)
    stop(label, " must be scalar, or use a list for stage/branch values.", call. = FALSE)
  if (is.list(value) && !is_global && length(value) != K)
    stop(label, " stage list must have K entries.", call. = FALSE)
  if (is.list(value) && !is.null(names(value)) &&
      (anyNA(names(value)) || any(!nzchar(names(value))) || anyDuplicated(names(value))))
    stop(label, " list names must be unique and nonempty.", call. = FALSE)
  ans <- vector("list", K)
  for (k in seq_len(K)) {
    branches <- names(design$eligible_branches[[k]])
    ans[[k]] <- setNames(vector("list", length(branches)), branches)
    for (branch in branches) {
      if (is_global) {
        keys <- c(paste0("k", k, "/", branch), branch)
        present <- keys[keys %in% names(value)]
        if (length(present) != 1L)
          stop(label, " needs exactly one entry for k", k, "/", branch, ".", call. = FALSE)
        v <- value[[present]]
      } else if (is.list(value)) {
        stage_names <- names(value)
        stage_key <- intersect(c(paste0("stage", k), paste0("k", k), as.character(k)), stage_names)
        v <- if (length(stage_key) == 1L) value[[stage_key]] else value[[k]]
        if (is.list(v) || (kind == "ratio" && length(v) > 1L)) {
          if (is.null(names(v)) || !branch %in% names(v))
            stop(label, " stage ", k, " needs branch ", branch, ".", call. = FALSE)
          v <- v[[branch]]
        }
      } else v <- value
      p <- if (kind == "balance") ncol(design$balance[[k]]) else 1L
      if (!is.numeric(v) || is.complex(v) || !length(v) ||
          any(!is.finite(v)) || any(v < 0) || !length(v) %in% c(1L, p))
        stop(label, " for k", k, "/", branch,
             " must contain one or ", p, " finite nonnegative values.", call. = FALSE)
      ans[[k]][[branch]] <- rep(v, length.out = p)
    }
  }
  ans
}

# This inspectable builder does not load or call Gurobi. Metadata records every
# coefficient group, variable index, and constraint identity used by the model.
build_longitudinal_strata_model <- function(
    design, S, centers, lambda_balance = 5, lambda_ratio = 5,
    lambda_regime = 10, b_fol_min = 0.25, b_cell_min = 0.75,
    C_rat = 1, C_reg_count = 5, size_bounds = 0.75) {
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("Package Matrix is required for longitudinal stratification.", call. = FALSE)
  S <- .long_strata_number(S, "S", lower = 1, integer = TRUE)
  n <- design$n
  K <- design$K
  b_fol_min <- .long_strata_number(b_fol_min, "b_fol_min", upper = 1, strict_lower = TRUE)
  b_cell_min <- .long_strata_number(b_cell_min, "b_cell_min", upper = 1, strict_lower = TRUE)
  C_rat <- .long_strata_number(C_rat, "C_rat")
  C_reg_count <- .long_strata_number(C_reg_count, "C_reg_count")
  if (!is.null(size_bounds) && (!is.numeric(size_bounds) || is.complex(size_bounds) ||
      !length(size_bounds) || any(!is.finite(size_bounds)) || any(size_bounds <= 0)))
    stop("size_bounds must be NULL or positive finite numeric values.", call. = FALSE)
  stratum_min <- if (is.null(size_bounds)) 1L else max(1L, floor(size_bounds[1L] * n / S))
  if (n < S * stratum_min)
    stop("The overall stratum lower bound is infeasible for S=", S, ".", call. = FALSE)
  if (!is.matrix(centers) || !is.numeric(centers) || is.complex(centers) ||
      !identical(dim(centers), c(S, ncol(design$Phi))) || any(!is.finite(centers)))
    stop("centers must be a finite S by ncol(design$Phi) matrix.", call. = FALSE)
  lambda_bal <- .long_strata_penalty(lambda_balance, design, "balance")
  lambda_rat <- .long_strata_penalty(lambda_ratio, design, "ratio")
  regime_names <- names(design$rules)
  G <- length(design$rules)
  if (!is.numeric(lambda_regime) || is.complex(lambda_regime) ||
      !length(lambda_regime) || any(!is.finite(lambda_regime)) || any(lambda_regime < 0) ||
      !length(lambda_regime) %in% c(1L, G))
    stop("lambda_regime must contain one or G finite nonnegative values.", call. = FALSE)
  if (G && length(lambda_regime) == G && !is.null(names(lambda_regime))) {
    if (anyDuplicated(names(lambda_regime)) || !setequal(names(lambda_regime), regime_names))
      stop("Named lambda_regime values must match the regime names.", call. = FALSE)
    lambda_regime <- lambda_regime[regime_names]
  }
  lambda_regime <- rep(lambda_regime, length.out = G)

  followers <- matrix(FALSE, n, G, dimnames = list(NULL, regime_names))
  regime_weights <- matrix(0, n, G, dimnames = list(NULL, regime_names))
  prefix <- vector("list", G)
  for (g in seq_len(G)) {
    rule <- design$rules[[g]]
    follows <- !design$active | design$A == rule
    prefix[[g]] <- matrix(TRUE, n, K)
    if (K > 1L) for (k in 2:K)
      prefix[[g]][, k] <- prefix[[g]][, k - 1L] & follows[, k - 1L]
    followers[, g] <- rowSums(follows) == K
    path_prob <- rep(1, n)
    for (k in seq_len(K))
      path_prob <- path_prob * ifelse(design$active[, k],
        ifelse(rule[, k] == 1L, design$q[k], 1 - design$q[k]), 1)
    if (any(!is.finite(path_prob)) || any(path_prob <= 0))
      stop("Regime reference path probabilities are not numerically positive.", call. = FALSE)
    regime_weights[, g] <- as.numeric(followers[, g]) / path_prob
  }
  regime_mean <- colMeans(regime_weights)

  variables <- list()
  n_var <- 0L
  add_vars <- function(count, type, stage = NA_integer_, branch = NA_character_,
                       feature = NA_character_, regime = NA_character_, stratum = NA_integer_) {
    index <- n_var + seq_len(count)
    n_var <<- n_var + count
    variables[[length(variables) + 1L]] <<- data.frame(
      index = index, type = type, stage = stage, branch = branch,
      feature = feature, regime = regime, stratum = stratum,
      stringsAsFactors = FALSE
    )
    index
  }
  z_index <- matrix(add_vars(n * S, "assignment", stratum = rep(seq_len(S), n)),
                    nrow = n, ncol = S, byrow = TRUE)
  branch_specs <- list()
  follower_specs <- list()
  for (k in seq_len(K)) for (branch in names(design$branches[[k]])) {
    mask <- design$branches[[k]][[branch]]
    eligible <- any(design$active[mask, k])
    total <- sum(mask)
    minimum <- max(1L, floor(b_cell_min * total / S))
    key <- paste0("k", k, "/", branch)
    if (total < S * minimum)
      stop("Branch-cell lower bound is infeasible for ", key, ": total=", total,
           ", required=", S * minimum, " (", minimum, " per stratum).", call. = FALSE)
    p <- if (eligible) ncol(design$balance[[k]]) else 0L
    features <- colnames(design$balance[[k]])
    if (is.null(features)) features <- paste0("feature", seq_len(p))
    bal_index <- if (eligible) matrix(add_vars(p * S, "balance", k, branch,
                                feature = rep(features, each = S),
                                stratum = rep(seq_len(S), p)), nrow = p, ncol = S, byrow = TRUE) else
      matrix(integer(), nrow = 0L, ncol = S)
    rat_index <- if (eligible) add_vars(S, "ratio", k, branch, stratum = seq_len(S)) else integer()
    bal_coef <- if (eligible) {
      sweep(design$balance[[k]], 2L, sqrt(design$balance_weights[[k]]), "*") *
        as.numeric(mask) * (design$rho[k] * design$A[, k] - (1 - design$A[, k]))
    } else matrix(numeric(), nrow = n, ncol = 0L)
    branch_specs[[key]] <- list(
      stage = k, branch = branch, key = key, mask = mask, total = total,
      minimum = minimum, eligible = eligible, balance_coef = bal_coef,
      ratio_coef = if (eligible) as.numeric(mask) * (design$A[, k] - design$q[k]) else numeric(n),
      balance_index = bal_index, ratio_index = rat_index,
      lambda_balance = if (eligible) lambda_bal[[k]][[branch]] else numeric(),
      lambda_ratio = if (eligible) lambda_rat[[k]][[branch]] else numeric()
    )
    for (g in seq_len(G)) {
      # Eligible comparison branches need local full-followers for Eq. (15).
      # Keep a root/global denominator safeguard even if everyone has stopped.
      # Stopped units still count as complete followers at earlier eligible
      # stages; no extra comparison safeguard is imposed at later stopped ones.
      if (!eligible && k > 1L) next
      # Relevance uses adherence only through k-1, even if no complete follower
      # remains in that branch. Such a zero-full-follower cell is infeasible.
      if (!any(mask & prefix[[g]][, k])) next
      follower_mask <- mask & followers[, g]
      follower_total <- sum(follower_mask)
      follower_min <- max(2L, floor(b_fol_min * follower_total / S))
      follower_specs[[length(follower_specs) + 1L]] <- list(
        regime = regime_names[g], stage = k, branch = branch,
        mask = follower_mask, total = follower_total, minimum = follower_min
      )
    }
  }
  bad <- vapply(follower_specs, function(x) x$total < S * x$minimum, logical(1))
  if (any(bad)) {
    detail <- vapply(follower_specs[bad], function(x)
      paste0(x$regime, "/k", x$stage, "/", x$branch, ": total=", x$total,
             ", required=", S * x$minimum, " (", x$minimum, " per stratum)"), character(1))
    stop("The follower-count support constraints are infeasible for S=", S,
         ". ", paste(detail, collapse = "; "), ".", call. = FALSE)
  }
  regime_index <- matrix(integer(), nrow = G, ncol = S,
                         dimnames = list(regime_names, NULL))
  if (G) regime_index <- matrix(add_vars(G * S, "regime",
                                        regime = rep(regime_names, each = S),
                                        stratum = rep(seq_len(S), G)),
                                nrow = G, ncol = S, byrow = TRUE,
                                dimnames = list(regime_names, NULL))
  var_info <- do.call(rbind, variables)
  row_i <- row_j <- row_x <- list()
  constraints <- list()
  rhs <- numeric()
  sense <- character()
  add_row <- function(index, value, relation, bound, type,
                      stage = NA_integer_, branch = NA_character_, feature = NA_character_,
                      regime = NA_character_, stratum = NA_integer_, sign = NA_real_) {
    r <- length(rhs) + 1L
    keep <- value != 0
    row_i[[r]] <<- rep.int(r, sum(keep))
    row_j[[r]] <<- as.integer(index[keep])
    row_x[[r]] <<- as.numeric(value[keep])
    rhs[r] <<- bound
    sense[r] <<- relation
    constraints[[r]] <<- data.frame(row = r, type = type, stage = stage, branch = branch,
                                    feature = feature, regime = regime, stratum = stratum,
                                    sign = sign, stringsAsFactors = FALSE)
  }
  for (i in seq_len(n)) add_row(z_index[i, ], rep(1, S), "=", 1, "assignment")
  for (s in seq_len(S))
    add_row(z_index[, s], rep(1, n), ">", stratum_min, "stratum_min", stratum = s)
  for (cell in branch_specs) {
    k <- cell$stage
    branch <- cell$branch
    for (s in seq_len(S)) {
      add_row(z_index[cell$mask, s], rep(1, cell$total), ">", cell$minimum,
              "branch_min", k, branch, stratum = s)
      if (!cell$eligible) next
      for (sign in c(1, -1)) {
        add_row(c(z_index[, s], cell$ratio_index[s]), c(sign * cell$ratio_coef, -1),
                "<", 0, "ratio", k, branch, stratum = s, sign = sign)
        for (j in seq_len(ncol(cell$balance_coef)))
          add_row(c(z_index[, s], cell$balance_index[j, s]),
                  c(sign * cell$balance_coef[, j], -1), "<", 0, "balance", k, branch,
                  feature = var_info$feature[cell$balance_index[j, s]], stratum = s, sign = sign)
      }
    }
  }
  for (cell in follower_specs) for (s in seq_len(S))
    add_row(z_index[cell$mask, s], rep(1, cell$total), ">", cell$minimum,
            "follower_min", cell$stage, cell$branch, regime = cell$regime, stratum = s)
  for (g in seq_len(G)) for (s in seq_len(S)) for (sign in c(1, -1))
    add_row(c(z_index[, s], regime_index[g, s]),
            c(sign * (regime_weights[, g] - regime_mean[g]), -1), "<", 0,
            "regime", regime = regime_names[g], stratum = s, sign = sign)

  D <- pmax(outer(rowSums(design$Phi^2), rowSums(centers^2), "+") -
              2 * (design$Phi %*% t(centers)), 0)
  obj <- numeric(n_var)
  obj[as.vector(t(z_index))] <- as.vector(t(D))
  ub <- rep(Inf, n_var)
  ub[as.vector(z_index)] <- 1
  for (cell in branch_specs) {
    if (!cell$eligible) next
    obj[as.vector(t(cell$balance_index))] <- rep(cell$lambda_balance, each = S)
    obj[cell$ratio_index] <- cell$lambda_ratio
    ub[cell$ratio_index] <- C_rat
  }
  if (G) {
    obj[as.vector(t(regime_index))] <- rep(lambda_regime, each = S)
    ub[as.vector(regime_index)] <- C_reg_count
  }
  model <- list(
    A = Matrix::sparseMatrix(i = unlist(row_i, use.names = FALSE),
                            j = unlist(row_j, use.names = FALSE),
                            x = unlist(row_x, use.names = FALSE),
                            dims = c(length(rhs), n_var)),
    obj = obj, rhs = rhs, sense = sense,
    vtype = ifelse(var_info$type == "assignment", "B", "C"),
    lb = numeric(n_var), ub = ub, modelsense = "min"
  )
  list(model = model, design = design, centers = centers,
       metadata = list(S = S, z_index = z_index, variables = var_info,
                       constraints = do.call(rbind, constraints), branch_specs = branch_specs,
                       follower_specs = follower_specs, regime_index = regime_index,
                       regime_followers = followers, regime_weights = regime_weights,
                       regime_mean = regime_mean, stratum_min = stratum_min,
                       distances = D, C_rat = C_rat, C_reg_count = C_reg_count,
                       b_fol_min = b_fol_min, b_cell_min = b_cell_min, size_bounds = size_bounds))
}

# Reject malformed or infeasible solver incumbents instead of silently rounding
# arbitrary solver output into a design. Limited-status feasible incumbents pass.
.long_strata_validate_solution <- function(model, x, tolerance = 1e-5) {
  fail <- function(message) stop(errorCondition(message, class = "design_invalid_incumbent"))
  if (!is.numeric(x) || is.complex(x) || length(x) != length(model$obj) || any(!is.finite(x)))
    fail("Stratification solver returned a malformed incumbent.")
  if (any(x < model$lb - tolerance) || any(x > model$ub + tolerance))
    fail("Stratification incumbent violates a variable bound.")
  binary <- model$vtype == "B"
  if (any(abs(x[binary] - round(x[binary])) > tolerance))
    fail("Stratification incumbent has nonintegral assignments.")
  lhs <- as.numeric(model$A %*% x)
  invalid <- (model$sense == "=" & abs(lhs - model$rhs) > tolerance) |
    (model$sense == "<" & lhs > model$rhs + tolerance) |
    (model$sense == ">" & lhs < model$rhs - tolerance)
  if (any(invalid))
    fail(paste0("Stratification incumbent violates model constraint rows: ",
                paste(head(which(invalid), 10L), collapse = ", "), "."))
  invisible(TRUE)
}

.long_strata_diagnostics <- function(bundle, assignment, solution) {
  design <- bundle$design
  meta <- bundle$metadata
  S <- meta$S
  stratum_size <- colSums(assignment)
  branch_tables <- treatment_tables <- ratio_tables <- balance_tables <- list()
  for (cell in meta$branch_specs) {
    k <- cell$stage
    count <- as.numeric(crossprod(as.numeric(cell$mask), assignment))
    treated <- as.numeric(crossprod(as.numeric(cell$mask) * design$A[, k], assignment))
    base <- data.frame(stage = k, branch = cell$branch, stratum = seq_len(S),
                       stringsAsFactors = FALSE)
    branch_tables[[cell$key]] <- cbind(base, count = count, total = cell$total,
                                      minimum = cell$minimum, support_ok = count >= cell$minimum,
                                      active = cell$eligible)
    if (!cell$eligible) next
    treatment_tables[[cell$key]] <- cbind(base, treated = treated, control = count - treated,
                                         treatment_fraction = treated / count,
                                         support_ok = treated > 0 & count - treated > 0)
    ratio_tables[[cell$key]] <- cbind(base, discrepancy = treated - design$q[k] * count,
                                     reference_probability = design$q[k],
                                     slack = solution[cell$ratio_index], cap = meta$C_rat)
    discrepancy <- crossprod(cell$balance_coef, assignment)
    for (j in seq_len(nrow(discrepancy)))
      balance_tables[[length(balance_tables) + 1L]] <- cbind(
        base, feature = colnames(cell$balance_coef)[j], discrepancy = discrepancy[j, ],
        slack = solution[cell$balance_index[j, ]], penalty = cell$lambda_balance[j])
  }
  follower_tables <- lapply(meta$follower_specs, function(cell) {
    count <- as.numeric(crossprod(as.numeric(cell$mask), assignment))
    data.frame(regime = cell$regime, stage = cell$stage, branch = cell$branch,
                stratum = seq_len(S), count = count, total = cell$total,
                minimum = cell$minimum, support_ok = count >= cell$minimum,
                stringsAsFactors = FALSE)
  })
  empty_follower <- data.frame(regime = character(), stage = integer(), branch = character(),
                               stratum = integer(), count = numeric(), total = integer(),
                               minimum = integer(), support_ok = logical())
  follower_cells <- if (length(follower_tables)) do.call(rbind, follower_tables) else empty_follower
  weight_total <- crossprod(meta$regime_weights, assignment)
  weight_discrepancy <- weight_total - outer(meta$regime_mean, stratum_size)
  follower_count <- crossprod(meta$regime_followers, assignment)
  stratum_names <- paste0("Stratum", seq_len(S))
  colnames(weight_total) <- colnames(weight_discrepancy) <- colnames(follower_count) <- stratum_names
  regime_tables <- lapply(seq_len(nrow(weight_total)), function(g) data.frame(
    regime = rownames(weight_total)[g], stratum = seq_len(S), total = weight_total[g, ],
    target = meta$regime_mean[g] * stratum_size, discrepancy = weight_discrepancy[g, ],
    slack = solution[meta$regime_index[g, ]], cap = meta$C_reg_count,
    stringsAsFactors = FALSE))
  empty_regime <- data.frame(regime = character(), stratum = integer(), total = numeric(),
                             target = numeric(), discrepancy = numeric(), slack = numeric(), cap = numeric())
  branch_count <- do.call(rbind, branch_tables)
  empty_treatment <- data.frame(stage = integer(), branch = character(), stratum = integer(),
    treated = numeric(), control = numeric(), treatment_fraction = numeric(), support_ok = logical())
  empty_ratio <- data.frame(stage = integer(), branch = character(), stratum = integer(),
    discrepancy = numeric(), reference_probability = numeric(), slack = numeric(), cap = numeric())
  empty_balance <- data.frame(stage = integer(), branch = character(), stratum = integer(),
    feature = character(), discrepancy = numeric(), slack = numeric(), penalty = numeric())
  treatment_counts <- if (length(treatment_tables)) do.call(rbind, treatment_tables) else empty_treatment
  ratio_discrepancies <- if (length(ratio_tables)) do.call(rbind, ratio_tables) else empty_ratio
  # Check the hard scientific quantities directly, independently of the matrix
  # feasibility test, including the paper's final treated/control support check.
  hard_ok <- all(stratum_size >= meta$stratum_min) && all(branch_count$support_ok) &&
    all(follower_cells$support_ok) && all(abs(ratio_discrepancies$discrepancy) <= meta$C_rat + 1e-5) &&
    all(abs(weight_discrepancy) <= meta$C_reg_count + 1e-5)
  if (!hard_ok)
    stop(errorCondition("Final stratification violates a direct support or discrepancy check.",
                        class = "design_invalid_incumbent"))
  if (!all(treatment_counts$support_ok)) {
    bad <- treatment_counts[!treatment_counts$support_ok, , drop = FALSE]
    labels <- paste0("k", bad$stage, "/", bad$branch, "/stratum", bad$stratum)
    stop(errorCondition(
      paste0("Final stratification lacks both treated and control units in: ",
             paste(labels, collapse = ", "), ". Revise the design before examining outcomes."),
      cells = bad, class = "design_inadequate_support"))
  }
  list(stratum_size = stratum_size, branch_count = branch_count,
       treatment_counts = treatment_counts, follower_cells = follower_cells,
       follower_cell_count = follower_cells, follower_count = follower_count,
       follower_prop = sweep(follower_count, 2L, stratum_size, "/"),
       follower_support_ok = if (length(design$rules)) all(follower_cells$support_ok) else NA,
       follower_support_status = if (length(design$rules)) "evaluated" else "not_evaluated",
       path_support_ok = if (nrow(treatment_counts)) TRUE else NA,
       path_support_status = if (nrow(treatment_counts)) "evaluated" else "not_applicable",
       ratio_discrepancies = ratio_discrepancies, ratio_discrepancy = ratio_discrepancies,
       balance_discrepancies = if (length(balance_tables)) do.call(rbind, balance_tables) else empty_balance,
       regimeweights = if (length(regime_tables)) do.call(rbind, regime_tables) else empty_regime,
       regime_weight_diagnostics = if (length(regime_tables)) do.call(rbind, regime_tables) else empty_regime,
       regime_weights = meta$regime_weights,
       regime_weight_total = weight_total, regime_weight_discrepancy = weight_discrepancy,
       reference_weights = meta$regime_weights,
       target_reference_weight_mean = meta$regime_mean,
       target_follower_prop = colMeans(meta$regime_followers))
}

stratify_longitudinal <- function(
    X, A, rules = NULL, S, balance_features = NULL, ratios = NULL,
    lambda_balance = 5, lambda_ratio = 5, lambda_regime = 10,
    b_fol_min = 0.25, b_cell_min = 0.75, C_rat = 1, C_reg_count = 5,
    size_bounds = 0.75, weights = NULL, cumulative_history = TRUE,
    max_iter = 20L, tol = 0.01, time_limit = 120, solver_threads = 1L,
    kmeans_nstart = 20L, seed = 1L, verbose = FALSE, solver = NULL,
    return_model = FALSE, active = NULL) {
  design <- prepare_longitudinal_design(
    X = X, A = A, balance_features = balance_features, rules = rules,
    ratios = ratios, scale = TRUE, weights = weights, cumulative_history = cumulative_history,
    active = active)
  S <- .long_strata_number(S, "S", lower = 1, upper = design$n, integer = TRUE)
  max_iter <- .long_strata_number(max_iter, "max_iter", lower = 1, integer = TRUE)
  tol <- .long_strata_number(tol, "tol")
  time_limit <- .long_strata_number(time_limit, "time_limit", strict_lower = TRUE)
  solver_threads <- .long_strata_number(solver_threads, "solver_threads", lower = 1, integer = TRUE)
  kmeans_nstart <- .long_strata_number(kmeans_nstart, "kmeans_nstart", lower = 1, integer = TRUE)
  seed <- .long_strata_number(seed, "seed", lower = 0, upper = .Machine$integer.max, integer = TRUE)
  for (name in c("verbose", "return_model")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value))
      stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(solver) && !is.function(solver))
    stop("solver must be NULL or a function(model, params).", call. = FALSE)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  # Duplicate initial centers still define a valid constrained assignment model.
  # Use ordinary k-means whenever its distinct-row requirement is met.
  distinct <- unique(design$Phi)
  if (nrow(distinct) >= S && S < design$n) {
    centers <- stats::kmeans(design$Phi, centers = S, nstart = kmeans_nstart,
                             iter.max = 100L)$centers
  } else {
    centers <- design$Phi[sample.int(design$n, S), , drop = FALSE]
  }
  bundle <- build_longitudinal_strata_model(
    design, S, centers, lambda_balance, lambda_ratio, lambda_regime,
    b_fol_min, b_cell_min, C_rat, C_reg_count, size_bounds)
  if (return_model) return(bundle)
  if (is.null(solver)) {
    if (!requireNamespace("gurobi", quietly = TRUE))
      stop("Package gurobi is required to solve; use return_model=TRUE to inspect the model.", call. = FALSE)
    solver <- function(model, params) gurobi::gurobi(model, params)
  }
  params <- list(OutputFlag = as.integer(verbose), TimeLimit = time_limit,
                 MIPGap = 1e-4, Threads = solver_threads)
  history <- vector("list", max_iter)
  previous <- NULL
  stop_reason <- "max_iter"
  for (iter in seq_len(max_iter)) {
    D <- pmax(outer(rowSums(design$Phi^2), rowSums(centers^2), "+") -
                2 * (design$Phi %*% t(centers)), 0)
    bundle$model$obj[as.vector(t(bundle$metadata$z_index))] <- as.vector(t(D))
    bundle$centers <- centers
    bundle$metadata$distances <- D
    if (!is.null(previous)) bundle$model$start <- previous$x
    started <- proc.time()[["elapsed"]]
    res <- solver(bundle$model, params)
    elapsed <- proc.time()[["elapsed"]] - started
    if (!is.list(res)) stop("solver must return a list.", call. = FALSE)
    status <- if (is.null(res$status)) "UNKNOWN" else as.character(res$status)[1L]
    if (is.null(res$x))
      stop(errorCondition(
        paste0("Stratification returned no feasible incumbent (status=", status,
               "); check the constraints and the time limit."),
        solver_status = status, class = "design_no_incumbent"))
    .long_strata_validate_solution(bundle$model, res$x)
    assignment <- matrix(round(res$x[as.vector(t(bundle$metadata$z_index))]),
                          nrow = design$n, ncol = S, byrow = TRUE)
    new_centers <- centers
    for (s in seq_len(S))
      new_centers[s, ] <- colMeans(design$Phi[assignment[, s] == 1L, , drop = FALSE])
    shift <- max(rowSums((new_centers - centers)^2))
    distance <- sum(D * assignment)
    slack_index <- which(bundle$model$vtype != "B")
    penalty <- sum(bundle$model$obj[slack_index] * res$x[slack_index])
    history[[iter]] <- data.frame(
      iteration = iter, objective = distance + penalty, distance = distance, penalty = penalty,
      center_shift = shift, gap = if (is.null(res$mipgap)) NA_real_ else res$mipgap,
      runtime = if (is.null(res$runtime)) elapsed else res$runtime,
      status = status, stringsAsFactors = FALSE)
    if (verbose) cat(sprintf("Iter %d status=%s objective=%.6f center_shift=%.6g\n",
                             iter, status, distance + penalty, shift))
    centers <- new_centers
    previous <- res
    if (shift < tol) {
      stop_reason <- "center_shift_below_tol"
      break
    }
  }
  history <- do.call(rbind, history[seq_len(iter)])
  # History records each assignment solve at its fixed input centers. The
  # returned centers have subsequently been updated, so report their cost
  # separately, especially when the iteration budget ends before convergence.
  last_assignment_centers <- bundle$centers
  last_assignment_distances <- bundle$metadata$distances
  final_distances <- pmax(outer(rowSums(design$Phi^2), rowSums(centers^2), "+") -
                           2 * (design$Phi %*% t(centers)), 0)
  final_distance <- sum(final_distances * assignment)
  final_penalty <- tail(history$penalty, 1L)
  bundle$metadata$distances <- final_distances
  diagnostics <- .long_strata_diagnostics(bundle, assignment, previous$x)
  c(list(centers = centers, assignment = assignment, stratum = max.col(assignment),
         status = status, objective = final_distance + final_penalty,
         distance = final_distance, penalty = final_penalty,
         last_assignment_objective = tail(history$objective, 1L),
         last_assignment_centers = last_assignment_centers,
         last_assignment_distances = last_assignment_distances,
         gap = tail(history$gap, 1L),
         runtime = sum(history$runtime), stop_reason = stop_reason, iterations = iter,
         history = history, history_obj = history$objective, history_dist = history$distance,
         history_penalty = history$penalty, history_shift = history$center_shift,
         history_gap = history$gap, history_runtime = history$runtime,
         reference_ratios = design$ratios, reference_probabilities = design$q,
         stratum_min = bundle$metadata$stratum_min,
         branch_min = vapply(bundle$metadata$branch_specs, `[[`, numeric(1), "minimum"),
         C_rat = C_rat, C_reg_count = C_reg_count, b_cell_min = b_cell_min,
         b_fol_min = b_fol_min, size_bounds = size_bounds, kmeans_nstart = kmeans_nstart,
         seed = seed, cumulative_history = cumulative_history,
         design = design, metadata = bundle$metadata), diagnostics)
}
