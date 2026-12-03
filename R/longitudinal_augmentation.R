# Section 3.5: normalized sequential augmentation after the design is fixed.
# Working regressions are a model-assisted adjustment, not an observational-PS
# doubly robust estimator. This point-only interface is unchanged; the separate
# estimate_augmented_variance_longitudinal() adds V13 Section 4.4 inference.
estimate_augmented_longitudinal <- function(Y, A, strata, rules, predictions,
    q_ref = NULL, ratios = NULL, active = NULL) {
  d <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  if (!is.list(predictions) || is.data.frame(predictions) ||
      is.null(names(predictions)) || anyDuplicated(names(predictions)) ||
      !setequal(names(predictions), names(d$rules)))
    stop("predictions must be a uniquely named list with exactly the regime names in rules")
  predictions <- predictions[names(d$rules)]
  for (g in names(predictions)) {
    m <- predictions[[g]]
    if (!is.matrix(m) || !is.numeric(m) || is.complex(m) ||
        !identical(dim(m), c(as.integer(d$n), as.integer(d$K))) || any(!is.finite(m)))
      stop("Predictions for '", g, "' must be a finite numeric n by K matrix")
  }
  rows <- corrections <- list()
  for (g in names(d$rules)) {
    m <- predictions[[g]]
    next_m <- cbind(if (d$K > 1L) m[, 2:d$K, drop = FALSE], d$Y)
    ref <- d$reference[[g]]
    for (s in d$levels) {
      ii <- d$stratum_indices[[s]]
      den <- colSums(ref$W[ii, , drop = FALSE])
      if (any(!is.finite(den)) || any(den <= 0))
        stop("Missing prefix-follower support for regime '", g, "', stratum '", s, "'")
      correction <- vapply(seq_len(d$K), function(k) {
        positive <- ii[ref$W[ii, k] > 0]
        # Off-support terms are zero by definition, without first subtracting
        # arbitrary finite extensions that could overflow numerically.
        sum((ref$W[positive, k] / den[k]) *
            (next_m[positive, k] - m[positive, k]))
      }, numeric(1L))
      plugin <- mean(m[ii, 1L])
      w <- ref$W_final[ii]
      hajek <- sum((w / sum(w)) * d$Y[ii])
      rows[[length(rows) + 1L]] <- data.frame(
        regime = g, stratum = s, n_stratum = length(ii), alpha = length(ii) / d$n,
        plugin = plugin, total_correction = sum(correction),
        augmented = plugin + sum(correction), hajek = hajek,
        n_followers = sum(ref$follow_full[ii]),
        weighted_ess = 1 / sum((w / sum(w))^2), row.names = NULL)
      corrections[[length(corrections) + 1L]] <- data.frame(
        regime = g, stratum = s, stage = seq_len(d$K),
        n_prefix_followers = colSums(ref$follow_prefix[ii, , drop = FALSE]),
        weight_sum = den, correction = correction, row.names = NULL)
    }
  }
  by_stratum <- do.call(rbind, rows)
  stage_corrections <- do.call(rbind, corrections)
  if (any(!is.finite(as.matrix(by_stratum[, 3:ncol(by_stratum)]))) ||
      any(!is.finite(as.matrix(stage_corrections[, 3:ncol(stage_corrections)]))))
    stop("Augmented stratum estimates or corrections are not numerically representable")
  estimates <- do.call(rbind, lapply(names(d$rules), function(g) {
    z <- by_stratum[by_stratum$regime == g, , drop = FALSE]
    a <- vapply(c("augmented", "hajek", "plugin", "total_correction"),
                function(v) sum(z$alpha * z[[v]]), numeric(1L))
    data.frame(regime = g, estimate = unname(a["augmented"]),
      augmented = unname(a["augmented"]), hajek = unname(a["hajek"]),
      plugin = unname(a["plugin"]), total_correction = unname(a["total_correction"]),
      n_followers = sum(z$n_followers), row.names = NULL)
  }))
  if (any(!is.finite(as.matrix(estimates[-1L])))) stop("Nonfinite augmented estimate")
  list(estimates = estimates, by_stratum = by_stratum, corrections = stage_corrections,
       q_ref = d$q_ref, n = d$n, K = d$K,
       inference = "Use a design-fixed bootstrap with all outcome models refitted")
}

# Default callbacks: ordinary least squares. Rank deficiency is allowed only
# when every requested prediction is estimable from the training design. Setting
# aliased coefficients to zero below chooses a computational representative;
# the row-space check prevents it from defining unidentified policy effects.
longitudinal_linear_learner <- function(x, y, context) {
  fit <- stats::lm.fit(x = x, y = y)
  p <- ncol(x); r <- fit$rank
  independent <- fit$qr$pivot[seq_len(r)]
  dependent <- if (r < p) fit$qr$pivot[(r + 1L):p] else integer()
  relation <- if (length(dependent) && r > 0L)
    qr.coef(qr(x[, independent, drop = FALSE]), x[, dependent, drop = FALSE]) else
    matrix(0, r, length(dependent))
  coef <- fit$coefficients
  coef[is.na(coef)] <- 0
  structure(list(coefficients = coef, rank = r, n_coefficients = p,
    independent = independent, dependent = dependent, relation = relation,
    feature_names = colnames(x), converged = TRUE, df_residual = fit$df.residual),
    class = "longitudinal_linear_fit")
}

longitudinal_linear_predictor <- function(model, newx, context) {
  if (length(model$dependent)) {
    observed <- newx[, model$dependent, drop = FALSE]
    reconstructed <- newx[, model$independent, drop = FALSE] %*% model$relation
    tolerance <- 1e-7 * pmax(1, abs(observed), abs(reconstructed))
    if (any(abs(observed - reconstructed) > tolerance))
      stop("Policy prediction is not estimable from training features: fold ",
           context$fold, ", stage ", context$stage, ", regime ", context$regime,
           ". Supply a supported feature basis or an explicitly chosen learner.")
  }
  as.numeric(newx %*% model$coefficients)
}

longitudinal_default_features <- function(history, action, context) {
  out <- cbind(`(Intercept)` = 1, history, treatment = action)
  colnames(out) <- make.unique(colnames(out), sep = "__")
  out
}

# Outer-fold training only: Q_K <- Y; Q_k <- fitted policy Q_{k+1}.
# At prediction only the current treatment changes; observed past treatments and
# covariates remain the row's own history. These regressions are not fits of Y
# restricted to full-regime followers. No future covariate is in the default H_k.
fit_longitudinal_outcomes <- function(X, A, Y, rules, strata = NULL,
    fold_id = NULL, folds = 5L, source_id = seq_along(Y), seed = 1L,
    history_bases = NULL, learner = NULL, predictor = NULL,
    feature_builder = NULL, active = NULL, keep_models = FALSE) {
  input <- prepare_longitudinal_design(X, A, rules = rules, scale = FALSE, active = active)
  n <- input$n; K <- input$K
  if (is.null(strata)) strata <- rep(1L, n)
  d <- prepare_longitudinal_inference(Y, input$A, strata, input$rules, active = active)
  if (length(source_id) != n || anyNA(source_id) || !is.atomic(source_id) ||
      !is.null(dim(source_id))) stop("source_id must be a nonmissing row-aligned vector")
  if (length(folds) != 1L || !is.numeric(folds) || !is.finite(folds) ||
      folds != floor(folds) || folds < 2L) stop("folds must be an integer >= 2")
  folds <- as.integer(folds)
  if (is.null(fold_id)) fold_id <- make_longitudinal_folds(
    d$A, d$strata, folds = folds, source_id = source_id, seed = seed)
  if (!is.numeric(fold_id) || length(fold_id) != n || any(!is.finite(fold_id)) ||
      any(fold_id != floor(fold_id)) ||
      !identical(sort(unique(as.integer(fold_id))), seq_len(folds)))
    stop("fold_id must assign every row to exactly folds populated groups numbered 1:folds")
  fold_id <- as.integer(fold_id)
  first <- !duplicated(source_id)
  if (any(fold_id != fold_id[first][match(source_id, source_id[first])]))
    stop("All copies of the same source_id must stay in the same fold")
  if (!is.logical(keep_models) || length(keep_models) != 1L || is.na(keep_models))
    stop("keep_models must be TRUE or FALSE")
  if (xor(is.null(learner), is.null(predictor)))
    stop("Supply learner and predictor together, or neither for the default linear model")
  default_learner <- is.null(learner)
  if (default_learner) {
    learner <- longitudinal_linear_learner
    predictor <- longitudinal_linear_predictor
  }
  if (is.null(feature_builder)) feature_builder <- longitudinal_default_features
  if (!is.function(learner) || !is.function(predictor) || !is.function(feature_builder))
    stop("learner, predictor and feature_builder must be functions")
  if (is.null(history_bases)) history_bases <- lapply(seq_len(K), function(k) {
    covariates <- lapply(seq_len(k), function(j) {
      z <- input$X[[j]]
      colnames(z) <- paste0("stage", j, "__", colnames(z))
      z
    })
    history <- do.call(cbind, covariates)
    if (k > 1L) {
      past <- d$A[, seq_len(k - 1L), drop = FALSE]
      colnames(past) <- paste0("past_A", seq_len(k - 1L))
      history <- cbind(history, past)
    }
    history
  })
  if (!is.list(history_bases) || is.data.frame(history_bases) || length(history_bases) != K)
    stop("history_bases must provide one prespecified pre-decision feature matrix per stage")
  history_bases <- lapply(seq_len(K), function(k)
    design_matrix(history_bases[[k]], paste0("history_stage", k), n, allow_zero_cols = TRUE))
  predictions <- stats::setNames(lapply(d$rules, function(rule)
    matrix(NA_real_, n, K, dimnames = list(NULL, paste0("stage", seq_len(K))))), names(d$rules))
  observed_predictions <- lapply(predictions, function(m) m)
  model_rows <- warning_rows <- models <- list()
  paths <- apply(d$A, 1L, paste0, collapse = "")
  call_checked <- function(fun, args, context) {
    withCallingHandlers(do.call(fun, args), warning = function(w) {
      warning_rows[[length(warning_rows) + 1L]] <<- data.frame(
        fold = context$fold, stage = context$stage, regime = context$regime,
        purpose = context$purpose, message = conditionMessage(w), row.names = NULL)
    })
  }
  features <- function(ii, action, context) {
    x <- call_checked(feature_builder,
      list(history = history_bases[[context$stage]][ii, , drop = FALSE],
           action = action, context = context), context)
    if (!is.matrix(x) || !is.numeric(x) || is.complex(x) || nrow(x) != length(ii) ||
        !ncol(x) || any(!is.finite(x)))
      stop("feature_builder must return a finite numeric matrix with one row per input")
    if (is.null(colnames(x))) colnames(x) <- paste0("feature", seq_len(ncol(x)))
    if (anyNA(colnames(x)) || any(!nzchar(colnames(x))) || anyDuplicated(colnames(x)))
      stop("feature_builder columns need distinct nonempty names")
    x
  }
  predict_checked <- function(model, x, context, names_train) {
    if (!identical(colnames(x), names_train))
      stop("feature_builder changed column names/order between training and prediction")
    ans <- call_checked(predictor, list(model = model, newx = x, context = context), context)
    if (!is.numeric(ans) || is.complex(ans) || !is.null(dim(ans)) ||
        length(ans) != nrow(x) || any(!is.finite(ans)))
      stop("predictor must return one finite numeric prediction per input row")
    ans
  }
  scalar_stat <- function(model, field, type = "numeric") {
    value <- model[[field]]
    if (is.null(value) || length(value) != 1L) return(NA_real_)
    if (type == "logical") return(as.logical(value))
    if (!is.numeric(value) || !is.finite(value)) return(NA_real_)
    as.numeric(value)
  }
  for (fold in seq_len(folds)) {
    train <- which(fold_id != fold); test <- which(fold_id == fold)
    for (g in names(d$rules)) {
      response <- d$Y[train]
      for (k in rev(seq_len(K))) {
        context <- list(fold = fold, stage = k, regime = g, K = K,
          row_index = train, source_id = source_id[train], purpose = "train",
          active = d$active[train, k], strata = d$strata[train],
          stratum_levels = d$levels,
          past_treatments = d$A[train, seq_len(k - 1L), drop = FALSE])
        train_x <- features(train, d$A[train, k], context)
        model <- call_checked(learner, list(x = train_x, y = response, context = context), context)
        if (!is.list(model)) stop("learner must return a model list")
        if (identical(model$converged, FALSE))
          stop("Outcome learner did not converge: fold ", fold, ", stage ", k, ", regime ", g)
        model_rows[[length(model_rows) + 1L]] <- data.frame(
          fold = fold, stage = k, regime = g, n_train = length(train), n_test = length(test),
          n_features = ncol(train_x), rank = scalar_stat(model, "rank"),
          converged = scalar_stat(model, "converged", "logical"),
          effective_df = scalar_stat(model, "edf"),
          outer_convergence = if (is.character(model$outer_convergence) &&
            length(model$outer_convergence) == 1L) model$outer_convergence else NA_character_,
          missing_training_paths = length(setdiff(unique(paths), unique(paths[train]))),
          missing_training_strata = length(setdiff(d$levels, unique(as.character(d$strata[train])))),
          default_linear = default_learner, row.names = NULL)
        if (keep_models) models[[paste(fold, g, k, sep = "::")]] <- model
        context$purpose <- "policy_train"
        policy_train <- features(train, d$rules[[g]][train, k], context)
        response <- predict_checked(model, policy_train, context, colnames(train_x))
        context$row_index <- test; context$source_id <- source_id[test]
        context$active <- d$active[test, k]; context$strata <- d$strata[test]
        context$past_treatments <- d$A[test, seq_len(k - 1L), drop = FALSE]
        context$purpose <- "policy_test"
        policy_test <- features(test, d$rules[[g]][test, k], context)
        predictions[[g]][test, k] <- predict_checked(model, policy_test, context, colnames(train_x))
        context$purpose <- "observed_test"
        observed_test <- features(test, d$A[test, k], context)
        observed_predictions[[g]][test, k] <- predict_checked(
          model, observed_test, context, colnames(train_x))
      }
    }
  }
  list(predictions = predictions, observed_predictions = observed_predictions,
    fold_id = fold_id, models = if (keep_models) models else NULL,
    diagnostics = list(n = n, K = K, n_unique_sources = sum(first), folds = folds,
      models = do.call(rbind, model_rows),
      warnings = if (length(warning_rows)) do.call(rbind, warning_rows) else
        data.frame(fold = integer(), stage = integer(), regime = character(),
                   purpose = character(), message = character()),
      fold_counts = table(factor(fold_id, levels = seq_len(folds))),
      cell_fold_counts = table(d$strata, paths, fold_id),
      model = if (default_learner) "Sequential linear regression with estimable-prediction checks" else
        "User-specified sequential learner and predictor",
      outcome_scaling = "none", prediction_bounds = "none", trimming = "none"))
}
