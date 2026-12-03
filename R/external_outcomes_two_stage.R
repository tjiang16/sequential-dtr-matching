# External backward OLS for two binary decisions, both observed for every unit.
# No simulation-specific rules, variable counts, matching, tuning or CV.
# Each data object supplies id, A, rules, history_bases; training additionally Y.
# Matrix row names MUST equal id in order, including repeated bootstrap copies.
# Bases exclude intercept and the plain A1/A2 columns, which are added here.
# Stage 1 contains baseline information only. Stage 2 may contain observed A1-
# dependent history features; these remain fixed when current A2 is substituted.

external_two_stage_data <- function(data, training = FALSE) {
  if (!is.list(data) || is.null(data$id) || !is.atomic(data$id) ||
      !is.null(dim(data$id)) || !length(data$id) || anyNA(data$id))
    stop("Each external data object needs a nonmissing source id vector")
  ids <- as.character(data$id); n <- length(ids)
  if (any(!nzchar(ids))) stop("Source IDs must be nonempty")
  aligned <- function(x, name) {
    if (!is.matrix(x) || !is.numeric(x) || is.complex(x) || nrow(x) != n ||
        any(!is.finite(x)) || !identical(rownames(x), ids))
      stop(name, " must be a finite numeric matrix with row names identical to id in order")
    x
  }
  A <- aligned(data$A, "A")
  if (ncol(A) != 2L || any(!A %in% 0:1))
    stop("External outcome fitting supports exactly two binary decisions")
  if (!is.null(data$active) && (!is.matrix(data$active) ||
      !identical(dim(data$active), dim(A)) || anyNA(data$active) ||
      any(data$active != 1))) stop("External two-stage fitting requires both decisions active for every row")
  bases <- data$history_bases
  if (!is.list(bases) || is.data.frame(bases) || length(bases) != 2L)
    stop("history_bases must contain two pre-decision matrices")
  bases <- lapply(seq_len(2L), function(k) {
    x <- aligned(bases[[k]], paste0("history_bases[[", k, "]]"))
    if (ncol(x) && (is.null(colnames(x)) || anyNA(colnames(x)) ||
        any(!nzchar(colnames(x))) || anyDuplicated(colnames(x)) ||
        any(colnames(x) %in% c("(Intercept)", "A1", "A2"))))
      stop("Basis columns need unique names excluding (Intercept), A1 and A2")
    x
  })
  rules <- data$rules
  if (!is.list(rules) || is.data.frame(rules) || !length(rules) ||
      is.null(names(rules)) || anyNA(names(rules)) || any(!nzchar(names(rules))) ||
      anyDuplicated(names(rules))) stop("rules must be a uniquely named nonempty list")
  rules <- lapply(names(rules), function(g) {
    z <- aligned(rules[[g]], paste0("rules$", g))
    if (ncol(z) != 2L || any(!z %in% 0:1)) stop("Every rule must have two binary action columns")
    z
  }) |> stats::setNames(names(rules))
  if (training && (!is.numeric(data$Y) || is.complex(data$Y) ||
      !is.null(dim(data$Y)) || length(data$Y) != n || any(!is.finite(data$Y))))
    stop("Training Y must be a finite numeric vector aligned with id")
  list(id = ids, A = A, rules = rules, history_bases = bases,
       Y = if (training) data$Y else NULL)
}

external_two_stage_matrices <- function(data) {
  list(cbind(`(Intercept)` = 1, data$history_bases[[1L]], A1 = data$A[, 1L]),
       cbind(`(Intercept)` = 1, data$history_bases[[2L]],
             A1 = data$A[, 1L], A2 = data$A[, 2L]))
}

external_two_stage_ols <- function(x, y, stage) {
  if (nrow(x) <= ncol(x)) stop("Insufficient external training observations at stage ", stage)
  q <- qr(x, tol = 1e-7, LAPACK = FALSE)
  if (q$rank != ncol(x)) stop("Rank-deficient external OLS at stage ", stage,
                             "; no columns or observations were dropped")
  beta <- qr.coef(q, y)
  error <- max(abs(crossprod(x, y - drop(x %*% beta)))) /
    max(1, max(abs(crossprod(x, y))))
  if (any(!is.finite(beta)) || !is.finite(error) || error >= 1e-10)
    stop("External OLS normal-equation check failed at stage ", stage)
  list(coefficients = beta, feature_names = colnames(x), rank = q$rank,
       n_train = nrow(x), normal_equation_error = error)
}

external_two_stage_predict_matrix <- function(model, x) {
  if (!identical(colnames(x), model$feature_names)) stop("Prediction basis columns differ from training")
  value <- drop(x %*% model$coefficients)
  if (any(!is.finite(value))) stop("Nonfinite external OLS predictions")
  value
}

fit_external_outcomes_two_stage <- function(train, target) {
  train <- external_two_stage_data(train, training = TRUE)
  target <- external_two_stage_data(target)
  if (length(intersect(train$id, target$id))) stop("Training and target source IDs overlap")
  if (!setequal(names(train$rules), names(target$rules))) stop("Training and target regime names differ")
  x <- external_two_stage_matrices(train)
  newx <- external_two_stage_matrices(target)
  if (!all(vapply(seq_len(2L), function(k) identical(colnames(x[[k]]), colnames(newx[[k]])), TRUE)))
    stop("Training and target basis columns differ")
  shared <- external_two_stage_ols(x[[2L]], train$Y, 2L)
  first <- pseudo <- stats::setNames(vector("list", length(train$rules)), names(train$rules))
  for (g in names(train$rules)) {
    policy <- x[[2L]]
    policy[, "A2"] <- train$rules[[g]][, 2L]
    pseudo[[g]] <- external_two_stage_predict_matrix(shared, policy)
    first[[g]] <- external_two_stage_ols(x[[1L]], pseudo[[g]], 1L)
  }
  fit <- list(shared_model_stage2 = shared, models_stage1 = first,
    training_ids = train$id, evaluation_ids = target$id,
    training_pseudo_outcomes = pseudo,
    basis_names = lapply(train$history_bases, colnames),
    specification = "external-all-rows-shared-Q2-policy-Q1-OLS/two-stage/v1")
  fit$predictions <- predict_external_outcomes_two_stage(fit, target)
  fit
}

predict_external_outcomes_two_stage <- function(fit, target) {
  target <- external_two_stage_data(target)
  if (length(intersect(fit$training_ids, target$id))) stop("Training and target source IDs overlap")
  if (!setequal(names(fit$models_stage1), names(target$rules))) stop("Prediction regime names differ from training")
  if (!identical(lapply(target$history_bases, colnames), fit$basis_names))
    stop("Prediction basis columns differ from training")
  x <- external_two_stage_matrices(target)
  stats::setNames(lapply(names(fit$models_stage1), function(g) {
    new1 <- x[[1L]]; new1[, "A1"] <- target$rules[[g]][, 1L]
    new2 <- x[[2L]]; new2[, "A2"] <- target$rules[[g]][, 2L]
    cbind(stage1 = external_two_stage_predict_matrix(fit$models_stage1[[g]], new1),
          stage2 = external_two_stage_predict_matrix(fit$shared_model_stage2, new2))
  }), names(fit$models_stage1))
}

external_two_stage_subset <- function(data, rows) {
  out <- data
  out$id <- data$id[rows]
  out$A <- data$A[rows, , drop = FALSE]
  out$rules <- lapply(data$rules, function(z) z[rows, , drop = FALSE])
  out$history_bases <- lapply(data$history_bases, function(z) z[rows, , drop = FALSE])
  if (!is.null(data$Y)) out$Y <- data$Y[rows]
  if (!is.null(data$active)) out$active <- data$active[rows, , drop = FALSE]
  out
}

# This resamples both pools independently and refits Q2 and every Q1 each draw.
# No matching/stratification, CV, checkpointing, skipped failures or replacement draws.
bootstrap_external_two_stage <- function(train, target, strata, B = 1000L,
    q_ref = NULL, ratios = NULL, seed = 1L, plan = NULL, conf_level = .95) {
  train <- external_two_stage_data(train, training = TRUE)
  # Target outcomes are for estimation only, never supplied to the learner.
  target_Y <- target$Y
  target <- external_two_stage_data(target)
  if (anyDuplicated(train$id) || anyDuplicated(target$id))
    stop("Original bootstrap pools must contain unique source IDs")
  d <- prepare_longitudinal_inference(target_Y, target$A, strata, target$rules, q_ref, ratios)
  B <- longitudinal_boot_integer(B, "B", 2L)
  interval <- longitudinal_interval_settings(conf_level, 1L)
  nt <- length(train$id); ne <- length(target$id)
  cells <- interaction(as.character(strata), target$A[, 1L], target$A[, 2L], drop = TRUE)
  groups <- split(seq_len(ne), cells)
  plan_identity <- list(training_ids = train$id, target_ids = target$id,
                   actions = target$A, strata = as.character(strata))
  if (is.null(plan)) {
    plan <- longitudinal_boot_rng(seed, {
      ti <- replicate(B, sample.int(nt, nt, replace = TRUE))
      ei <- replicate(B, {
        ii <- seq_len(ne)
        for (cell in groups) ii[cell] <- cell[sample.int(length(cell), length(cell), replace = TRUE)]
        ii
      })
      list(identity = plan_identity, training_indices = ti, target_indices = ei)
    })
  }
  valid_indices <- function(x, n) is.matrix(x) && is.numeric(x) &&
    identical(dim(x), c(as.integer(n), B)) && all(is.finite(x)) &&
    all(x == floor(x) & x >= 1L & x <= n)
  if (!is.list(plan) || !identical(plan$identity, plan_identity) ||
      !valid_indices(plan$training_indices, nt) || !valid_indices(plan$target_indices, ne))
    stop("Bootstrap plan does not match the source IDs, design or B")
  if (any(vapply(seq_len(B), function(b)
      !identical(as.character(cells[plan$target_indices[, b]]), as.character(cells)), TRUE)))
    stop("Bootstrap plan changes matched stratum/action cells")
  point_fit <- fit_external_outcomes_two_stage(train, target)
  point <- estimate_augmented_variance_longitudinal(target_Y, target$A, strata,
    target$rules, point_fit$predictions, q_ref = d$q_ref, conf_level = conf_level)
  draws <- matrix(NA_real_, B, length(target$rules), dimnames = list(NULL, names(target$rules)))
  errors <- rep("", B)
  for (b in seq_len(B)) {
    value <- tryCatch({
      ti <- plan$training_indices[, b]; ei <- plan$target_indices[, b]
      tr <- external_two_stage_subset(train, ti)
      ev <- external_two_stage_subset(target, ei)
      fit <- fit_external_outcomes_two_stage(tr, ev)
      z <- estimate_augmented_longitudinal(target_Y[ei], ev$A, strata[ei], ev$rules,
        fit$predictions, q_ref = d$q_ref)$estimates
      z$estimate[match(colnames(draws), z$regime)]
    }, error = identity)
    if (inherits(value, "error")) errors[b] <- conditionMessage(value) else draws[b, ] <- value
  }
  complete <- !any(nzchar(errors)) && all(is.finite(draws))
  se <- if (complete) apply(draws, 2L, stats::sd) else rep(NA_real_, ncol(draws))
  estimates <- point$estimates$estimate[match(colnames(draws), point$estimates$regime)]
  summary <- data.frame(regime = colnames(draws), estimate = estimates, bootstrap_se = se,
    ci_lower = estimates - interval$critical * se,
    ci_upper = estimates + interval$critical * se, row.names = NULL)
  list(point = point, outcome_fit = point_fit, summary = summary, draws = draws,
       plan = plan, errors = errors, B_requested = B, B_valid = sum(!nzchar(errors)),
       complete = complete, specification = "independent-training-and-cell-stratified-target-refit-bootstrap/v1")
}
