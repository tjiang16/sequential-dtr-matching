# Validation ----
# Input validation shared by the public matrix-based design adapters.
# Validation precedes the established optimization routines and their coercions.

# Numeric data frames and matrices are accepted. Existing column names are kept;
# unnamed columns receive <name>_1, <name>_2, ... in their existing column order.
design_matrix <- function(x, name, n = NULL, allow_null = FALSE,
                          allow_zero_cols = FALSE) {
  if (is.null(x)) {
    if (allow_null) return(NULL)
    stop(paste0(name, " must be a numeric matrix or data frame"), call. = FALSE)
  }
  if (is.data.frame(x)) {
    numeric_columns <- vapply(x, function(column) {
      is.numeric(column) && !is.complex(column) && !is.factor(column)
    }, logical(1L))
    if (!all(numeric_columns))
      stop(paste0(name, " must contain only numeric columns"), call. = FALSE)
    x <- as.matrix(x)
    # An empty data frame has no nonnumeric columns, but as.matrix gives it
    # logical storage. Give this permitted empty basis numeric storage.
    if (!ncol(x)) storage.mode(x) <- "double"
  } else if (!is.matrix(x) || !is.numeric(x) || is.complex(x)) {
    stop(paste0(name, " must be a numeric matrix or data frame"), call. = FALSE)
  }
  if (nrow(x) < 1L)
    stop(paste0(name, " must have at least one row"), call. = FALSE)
  if (!allow_zero_cols && ncol(x) < 1L)
    stop(paste0(name, " must have at least one column"), call. = FALSE)
  if (!is.null(n) && (length(n) != 1L || !is.numeric(n) ||
      is.complex(n) || !is.finite(n) || n != floor(n) || n < 1L))
    stop("n must be a positive integer", call. = FALSE)
  if (!is.null(n) && nrow(x) != n)
    stop(paste0(name, " must have ", n, " rows"), call. = FALSE)
  if (!all(is.finite(x)))
    stop(paste0(name, " must contain only finite values"), call. = FALSE)
  labels <- colnames(x)
  if (is.null(labels)) {
    labels <- if (ncol(x)) paste0(name, "_", seq_len(ncol(x))) else character()
  } else if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
    stop(paste0(name, " column names must be nonempty"), call. = FALSE)
  }
  if (anyDuplicated(labels))
    stop(paste0(name, " column names must be unique"), call. = FALSE)
  colnames(x) <- labels
  x
}

# Reject factors, fractional values, nonfinite values, and matrix-shaped input
# before a core routine can silently coerce them to integer treatment values.
validate_binary_vector <- function(x, n, name) {
  if (length(n) != 1L || !is.numeric(n) || is.complex(n) ||
      !is.finite(n) || n != floor(n) || n < 1L)
    stop("n must be a positive integer", call. = FALSE)
  if ((!is.numeric(x) && !is.logical(x)) || is.complex(x) ||
      is.factor(x) || !is.null(dim(x)))
    stop(paste0(name, " must be a numeric or logical vector"), call. = FALSE)
  if (length(x) != n)
    stop(paste0(name, " must have length ", n), call. = FALSE)
  if (!all(is.finite(x)) || any(!x %in% c(0, 1)))
    stop(paste0(name, " must contain only 0 and 1"), call. = FALSE)
  x
}

standardize_balance_features <- function(x, n, standardize = TRUE) {
  if (is.null(x)) return(matrix(numeric(), nrow = n, ncol = 0L))
  x <- as.matrix(x)
  stopifnot(is.numeric(x), nrow(x) == n, all(is.finite(x)))
  if (standardize && ncol(x)) {
    ss <- apply(x, 2L, sd)
    ss[!is.finite(ss) | ss == 0] <- 1
    x <- sweep(sweep(x, 2L, colMeans(x), "-"), 2L, ss, "/")
  }
  x
}

check_matching_solution <- function(model, result, n) {
  v <- result$x
  if (is.null(v) || length(v) != length(model$obj) || any(!is.finite(v)))
    return(list(valid = FALSE, max_violation = NA_real_))
  lhs <- as.numeric(model$A %*% v)
  violation <- ifelse(model$sense == "=", abs(lhs - model$rhs),
    ifelse(model$sense == "<", pmax(lhs - model$rhs, 0), pmax(model$rhs - lhs, 0)))
  worst <- max(c(violation, pmax(model$lb - v, 0), pmax(v - model$ub, 0),
                 abs(v[seq_len(n)] - round(v[seq_len(n)]))))
  list(valid = is.finite(worst) && worst <= 1e-5, max_violation = worst)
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


# Input ----
# Longitudinal inputs for K binary treatment decisions. No simulation-specific
# names, decision rules, thresholds or covariate dimensions are assumed.

longitudinal_binary_matrix <- function(x, n, K, name) {
  if (is.list(x) && !is.data.frame(x)) {
    if (length(x) != K) stop(name, " must contain K decision vectors")
    cols <- lapply(seq_len(K), function(k)
      validate_binary_vector(x[[k]], n, paste0(name, " stage ", k)))
    x <- do.call(cbind, cols)
  } else if (is.data.frame(x)) {
    if (ncol(x) != K) stop(name, " must have K columns")
    cols <- lapply(seq_len(K), function(k)
      validate_binary_vector(x[[k]], n, paste0(name, " stage ", k)))
    x <- do.call(cbind, cols)
  }
  if (!is.matrix(x) || !identical(dim(x), c(as.integer(n), as.integer(K))))
    stop(name, " must be an n by K matrix or a list of K row-aligned vectors")
  for (k in seq_len(K)) validate_binary_vector(x[, k], n, paste0(name, " stage ", k))
  matrix(as.integer(x), nrow = n, ncol = K,
         dimnames = list(rownames(x), paste0("stage", seq_len(K))))
}

longitudinal_ratios <- function(ratios, K) {
  if (is.null(ratios)) ratios <- matrix(1, K, 2L)
  if (is.numeric(ratios) && is.null(dim(ratios)) && length(ratios) == 2L)
    ratios <- matrix(rep(ratios, K), nrow = K, byrow = TRUE)
  if (is.list(ratios) && !is.data.frame(ratios)) {
    if (length(ratios) != K || any(lengths(ratios) != 2L))
      stop("ratios must supply one treated:control pair per stage")
    if (!all(vapply(ratios, function(x) is.numeric(x) && !is.complex(x), logical(1))))
      stop("ratios must be numeric")
    ratios <- do.call(rbind, ratios)
  }
  if (!is.matrix(ratios) || !is.numeric(ratios) || is.complex(ratios) ||
      !identical(dim(ratios), c(as.integer(K), 2L)) || any(!is.finite(ratios)) ||
      any(ratios <= 0) || any(ratios != floor(ratios)))
    stop("ratios must be a K by 2 matrix of positive integers (treated, control)")
  totals <- rowSums(ratios)
  q <- ratios[, 1] / totals
  if (any(!is.finite(totals)) || any(q <= 0 | q >= 1)) stop("ratios are numerically invalid")
  colnames(ratios) <- c("treated", "control")
  rownames(ratios) <- paste0("stage", seq_len(K))
  ratios
}

# Appendix C.6: eligibility is predictable from observed treatment prefixes,
# constant within a prefix branch, and absorbing after it first becomes false.
# This helper is independent of the outcome/inference modules.
longitudinal_design_active <- function(A, active, branches) {
  n <- nrow(A); K <- ncol(A)
  if (is.null(active)) active <- matrix(TRUE, n, K)
  active <- longitudinal_binary_matrix(active, n, K, "active") == 1L
  if (K > 1L && any(active[, -1L, drop = FALSE] & !active[, -K, drop = FALSE]))
    stop("active must remain FALSE after a treatment decision has stopped")
  for (k in seq_len(K)) for (branch in names(branches[[k]])) {
    if (length(unique(active[branches[[k]][[branch]], k])) != 1L)
      stop("active must be constant within each preceding treatment-history branch")
  }
  if (any(A[!active] != 0L)) stop("A must be padded with 0 at inactive decisions")
  active
}

prepare_longitudinal_design <- function(X, A, balance_features = NULL, rules = NULL,
    ratios = NULL, scale = TRUE, weights = NULL, cumulative_history = TRUE,
    active = NULL) {
  if (!is.list(X) || is.data.frame(X) || !length(X))
    stop("X must be a nonempty list of covariate matrices in decision-time order")
  K <- length(X)
  X[[1]] <- design_matrix(X[[1]], "X_stage1")
  n <- nrow(X[[1]])
  X <- lapply(seq_len(K), function(k) design_matrix(X[[k]], paste0("X_stage", k), n))
  A <- longitudinal_binary_matrix(A, n, K, "A")
  branches <- vector("list", K)
  prefix <- rep("", n)
  for (k in seq_len(K)) {
    if (k == 1L) branches[[k]] <- list(root = rep(TRUE, n)) else {
      prefix <- paste0(prefix, A[, k - 1L])
      keys <- sort(unique(prefix), decreasing = TRUE)
      branches[[k]] <- stats::setNames(lapply(keys, function(key) prefix == key), keys)
    }
  }
  active <- longitudinal_design_active(A, active, branches)
  eligible_branches <- lapply(seq_len(K), function(k) {
    keep <- vapply(branches[[k]], function(mask) any(active[mask, k]), logical(1))
    branches[[k]][keep]
  })
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("scale must be TRUE or FALSE")
  if (!is.logical(cumulative_history) || length(cumulative_history) != 1L || is.na(cumulative_history))
    stop("cumulative_history must be TRUE or FALSE")
  if (is.null(balance_features)) balance_features <- rep(list(NULL), K)
  if (!is.list(balance_features) || is.data.frame(balance_features) || length(balance_features) != K)
    stop("balance_features must be NULL or a list with one matrix/NULL per stage")
  extra <- lapply(seq_len(K), function(k)
    design_matrix(balance_features[[k]], paste0("extra_stage", k), n,
                  allow_null = TRUE, allow_zero_cols = TRUE))
  if (!is.null(rules)) {
    if (!is.list(rules) || is.data.frame(rules) || !length(rules) ||
        is.null(names(rules)) || anyNA(names(rules)) ||
        any(!nzchar(trimws(names(rules)))) || anyDuplicated(names(rules)))
      stop("rules must be NULL or a list with unique nonempty regime names")
    rules <- lapply(seq_along(rules), function(g)
      longitudinal_binary_matrix(rules[[g]], n, K, paste0("Rule ", names(rules)[g]))) |>
      stats::setNames(names(rules))
    for (g in names(rules)) if (any(rules[[g]][!active] != 0L))
      stop("Rule ", g, " must be padded with 0 at inactive decisions")
  }
  ratios <- longitudinal_ratios(ratios, K)
  q <- as.numeric(ratios[, 1] / rowSums(ratios))
  if (is.null(weights)) weights <- lapply(X, function(x) rep(1, ncol(x)))
  if (!is.list(weights) || is.data.frame(weights) || length(weights) != K)
    stop("weights must be NULL or a list of K numeric component-weight vectors")
  weights <- lapply(seq_len(K), function(k) {
    w <- weights[[k]]
    if (!is.numeric(w) || is.complex(w) || !length(w) ||
        !length(w) %in% c(1L, ncol(X[[k]])) || any(!is.finite(w)) || any(w < 0))
      stop("Each weight vector must be finite, nonnegative and scalar or covariate-sized")
    rep(w, length.out = ncol(X[[k]]))
  })
  centers <- lapply(X, function(x) if (scale) colMeans(x) else rep(0, ncol(x)))
  scales <- lapply(X, function(x) {
    s <- if (scale) apply(x, 2L, stats::sd) else rep(1, ncol(x))
    s[!is.finite(s) | s == 0] <- 1
    s
  })
  X_scaled <- lapply(seq_len(K), function(k)
    sweep(sweep(X[[k]], 2L, centers[[k]], "-"), 2L, scales[[k]], "/"))
  extra_scaled <- lapply(extra, standardize_balance_features, n = n, standardize = scale)
  balance <- balance_weights <- vector("list", K)
  phi_blocks <- list()
  for (k in seq_len(K)) {
    history_stages <- if (cumulative_history) seq_len(k) else k
    balance[[k]] <- cbind(do.call(cbind, X_scaled[history_stages]), extra_scaled[[k]])
    colnames(balance[[k]]) <- make.unique(colnames(balance[[k]]), sep = "__")
    balance_weights[[k]] <- c(unlist(weights[history_stages], use.names = FALSE),
                             rep(1, ncol(extra_scaled[[k]])))
    # Retain all observed branches for geometry and target preservation.
    # Finite, prespecified placeholders after stopping are caller choices;
    # measured later covariates are not silently zeroed or discarded.
    for (key in names(branches[[k]])) {
      block <- sweep(X_scaled[[k]], 2L, sqrt(weights[[k]]), "*") * branches[[k]][[key]]
      colnames(block) <- paste0("stage", k, "__", key, "__", colnames(X[[k]]))
      phi_blocks[[length(phi_blocks) + 1L]] <- block
    }
  }
  Phi <- do.call(cbind, phi_blocks)
  colnames(Phi) <- make.unique(colnames(Phi), sep = "__")
  list(n = n, K = K, X = X, A = A, rules = rules, extra = extra,
       ratios = ratios, q = q, rho = (1 - q) / q,
       centers = centers, scales = scales, X_scaled = X_scaled,
       balance = balance, balance_weights = balance_weights, branches = branches,
       eligible_branches = eligible_branches, active = active,
       weights = weights, Phi = Phi, scale = scale, cumulative_history = cumulative_history)
}

# Matching ----
# K-decision sequential matching, binary actions.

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

# Stratification ----
# K-decision stratification, common strata across regimes.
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

# Workflow ----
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
