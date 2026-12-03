# Design-fixed K-stage bootstrap. Resampling preserves every stratum x full
# observed-treatment-path count. Matching and stratification are never rerun.
# Inference is conditional on this design; no target-alignment correction or
# theoretical bootstrap validity is implied by these utilities.

longitudinal_boot_integer <- function(x, name, lower = 0L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be one integer >= ", lower, ".", call. = FALSE)
  as.integer(x)
}

longitudinal_boot_rng <- function(seed, code) {
  seed <- longitudinal_boot_integer(seed, "seed")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(code)
}

longitudinal_boot_keys <- function(A, strata = NULL, source_id = NULL, active = NULL) {
  if (is.matrix(A) || is.data.frame(A)) { n <- nrow(A); K <- ncol(A) }
  else if (is.list(A) && length(A)) { n <- length(A[[1L]]); K <- length(A) }
  else stop("A must be an n-by-K binary matrix or a list of K vectors.", call. = FALSE)
  if (!n || !K) stop("A must have at least one row and stage.", call. = FALSE)
  A <- longitudinal_binary_matrix(A, n, K, "A")
  if (is.null(strata)) strata <- rep("1", n)
  if (length(strata) != n || !is.atomic(strata) || !is.null(dim(strata)) || anyNA(strata) ||
      (is.numeric(strata) && any(!is.finite(strata))) || any(!nzchar(trimws(as.character(strata)))))
    stop("strata must contain one nonmissing label per row.", call. = FALSE)
  strata <- as.character(strata)
  if (is.null(source_id)) source_id <- seq_len(n)
  if (!is.atomic(source_id) || !is.null(dim(source_id)) || length(source_id) != n || anyNA(source_id) ||
      (is.numeric(source_id) && any(!is.finite(source_id))) || any(!nzchar(trimws(as.character(source_id)))))
    stop("source_id must contain one nonmissing original-subject identifier per row.", call. = FALSE)
  source_id <- as.character(source_id)
  active <- longitudinal_inference_active(A, active, longitudinal_inference_branches(A))
  path <- apply(A, 1L, paste0, collapse = "")
  # Use integer stratum labels to avoid collisions from punctuation in names.
  cell <- paste(match(strata, unique(strata)), path, sep = ":")
  first <- !duplicated(source_id)
  if (any(cell != cell[first][match(source_id, source_id[first])]))
    stop("Copies of one source_id must share their stratum and full observed path.", call. = FALSE)
  list(n = n, K = K, A = A, strata = strata, source_id = source_id,
       active = active, path = path, cell = cell)
}

# Grouped cross-fitting: every copy of an original subject receives one fold.
# Folds are balanced among unique subjects separately in each stratum x path.
# A rotating label offset also populates all folds when cells are individually
# sparse but there are enough distinct subjects across the entire design.
make_longitudinal_folds <- function(A, strata = NULL, folds = 5L,
                                   source_id = NULL, seed = 1L) {
  keys <- longitudinal_boot_keys(A, strata, source_id)
  folds <- longitudinal_boot_integer(folds, "folds", 2L)
  first <- !duplicated(keys$source_id)
  source_index <- match(keys$source_id, keys$source_id[first])
  unique_cell <- keys$cell[first]
  unique_fold <- integer(sum(first))
  longitudinal_boot_rng(seed, {
    offset <- 0L
    for (cell in unique(unique_cell)) {
      idx <- which(unique_cell == cell)
      idx <- idx[sample.int(length(idx))]
      unique_fold[idx] <- as.integer((offset + seq_along(idx) - 1L) %% folds + 1L)
      offset <- as.integer((offset + length(idx)) %% folds)
    }
  })
  result <- unique_fold[source_index]
  if (!identical(sort(unique(result)), seq_len(folds)))
    stop("Too few distinct subjects to populate all requested folds.", call. = FALSE)
  result
}

# A reusable outcome-free plan stores row indices AND grouped folds. Different
# outcomes or candidate regimes may use the same plan on the same ordered design.
# folds=0 is allowed for a Hajek-only plan, which cannot later fit augmentation.
make_longitudinal_bootstrap_plan <- function(A, strata = NULL, B = 1000L,
                                            folds = 5L, seed = 1L,
                                            source_id = NULL, active = NULL) {
  keys <- longitudinal_boot_keys(A, strata, source_id, active)
  B <- longitudinal_boot_integer(B, "B", 2L)
  folds <- longitudinal_boot_integer(folds, "folds")
  if (folds == 1L) stop("folds must be zero or at least two.", call. = FALSE)
  seed <- longitudinal_boot_integer(seed, "seed")
  seeds <- longitudinal_boot_rng(seed, sample.int(2000000000L, 3L * B + 2L))
  draw_seeds <- seeds[seq_len(B)]
  fold_seeds <- seeds[B + seq_len(B)]
  fit_seeds <- seeds[2L * B + seq_len(B)]
  point_fold_seed <- seeds[3L * B + 1L]
  point_fit_seed <- seeds[3L * B + 2L]
  groups <- split(seq_len(keys$n), factor(keys$cell, levels = unique(keys$cell)))
  indices <- matrix(NA_integer_, keys$n, B)
  fold_id <- if (folds) matrix(NA_integer_, keys$n, B) else NULL
  fold_errors <- rep("", B)
  point_fold_id <- if (folds) make_longitudinal_folds(keys$A, keys$strata, folds,
                                                    keys$source_id, point_fold_seed) else NULL
  for (b in seq_len(B)) {
    indices[, b] <- longitudinal_boot_rng(draw_seeds[b], unname(unlist(lapply(groups,
      function(i) i[sample.int(length(i), length(i), replace = TRUE)]), use.names = FALSE)))
    idx <- indices[, b]
    if (folds) {
      fb <- tryCatch(make_longitudinal_folds(keys$A[idx, , drop = FALSE],
        keys$strata[idx], folds, keys$source_id[idx], fold_seeds[b]), error = identity)
      if (inherits(fb, "error")) fold_errors[b] <- conditionMessage(fb)
      else fold_id[, b] <- fb
    }
  }
  structure(list(version = 1L, n = keys$n, K = keys$K, B = B, folds = folds,
    seed = seed, A = keys$A, strata = keys$strata, source_id = keys$source_id,
    active = keys$active, cell = keys$cell, indices = indices, fold_id = fold_id,
    fold_errors = fold_errors,
    point_fold_id = point_fold_id, draw_seeds = draw_seeds, fold_seeds = fold_seeds,
    fit_seeds = fit_seeds, point_fold_seed = point_fold_seed,
    point_fit_seed = point_fit_seed), class = "longitudinal_bootstrap_plan")
}

validate_longitudinal_bootstrap_plan <- function(plan, A, strata = NULL,
                                                source_id = NULL, active = NULL,
                                                B = NULL, folds = NULL) {
  keys <- longitudinal_boot_keys(A, strata, source_id, active)
  if (!inherits(plan, "longitudinal_bootstrap_plan") || !identical(plan$version, 1L))
    stop("plan must be a supported longitudinal_bootstrap_plan.", call. = FALSE)
  n_boot <- longitudinal_boot_integer(plan$B, "plan$B", 2L)
  n_folds <- longitudinal_boot_integer(plan$folds, "plan$folds")
  if (n_folds == 1L) stop("Invalid plan fold count.", call. = FALSE)
  if (!is.null(B) && longitudinal_boot_integer(B, "B", 2L) != n_boot)
    stop("B does not match the supplied plan.", call. = FALSE)
  if (!is.null(folds)) {
    requested_folds <- longitudinal_boot_integer(folds, "folds")
    if (requested_folds == 1L || requested_folds != n_folds)
      stop("folds does not match the supplied plan.", call. = FALSE)
  }
  for (field in c("n", "K", "A", "strata", "source_id", "active", "cell"))
    if (!identical(plan[[field]], keys[[field]]))
      stop("plan differs from the current ordered design: ", field, ".", call. = FALSE)
  if (!is.matrix(plan$indices) || !identical(dim(plan$indices), c(keys$n, n_boot)) ||
      !is.numeric(plan$indices) || any(!is.finite(plan$indices)) ||
      any(plan$indices != floor(plan$indices)) || any(plan$indices < 1 | plan$indices > keys$n))
    stop("Invalid bootstrap row indices in plan.", call. = FALSE)
  expected <- table(factor(keys$cell, levels = unique(keys$cell)))
  for (b in seq_len(n_boot))
    if (!identical(table(factor(keys$cell[plan$indices[, b]], levels = unique(keys$cell))), expected))
      stop("Plan draw ", b, " changes stratum-by-path cell sizes.", call. = FALSE)
  check_folds <- function(f, ids) {
    if (!is.numeric(f) || length(f) != keys$n || any(!is.finite(f)) ||
        any(f != floor(f)) || !identical(sort(unique(as.integer(f))), seq_len(n_folds)))
      stop("Invalid or unpopulated folds in plan.", call. = FALSE)
    first <- !duplicated(ids)
    if (any(f != f[first][match(ids, ids[first])]))
      stop("Copies of one source subject cross folds in plan.", call. = FALSE)
  }
  if (!is.character(plan$fold_errors) || length(plan$fold_errors) != n_boot || anyNA(plan$fold_errors))
    stop("Invalid plan fold-errors field.", call. = FALSE)
  if (n_folds) {
    check_folds(plan$point_fold_id, keys$source_id)
    if (!is.matrix(plan$fold_id) || !identical(dim(plan$fold_id), c(keys$n, n_boot)))
      stop("Invalid plan fold matrix.", call. = FALSE)
    for (b in seq_len(n_boot)) {
      if (nzchar(plan$fold_errors[b])) {
        if (!all(is.na(plan$fold_id[, b]))) stop("Failed folds must have NA assignments.", call. = FALSE)
      } else check_folds(plan$fold_id[, b], keys$source_id[plan$indices[, b]])
    }
  } else if (!is.null(plan$fold_id) || !is.null(plan$point_fold_id) || any(nzchar(plan$fold_errors)))
    stop("A folds=0 plan must not contain fold assignments.", call. = FALSE)
  for (field in c("draw_seeds", "fold_seeds", "fit_seeds")) {
    s <- plan[[field]]
    if (!is.numeric(s) || length(s) != n_boot || any(!is.finite(s)) ||
        any(s != floor(s)) || any(s < 0 | s > .Machine$integer.max))
      stop("Invalid plan seed field: ", field, ".", call. = FALSE)
  }
  longitudinal_boot_integer(plan$point_fold_seed, "plan$point_fold_seed")
  longitudinal_boot_integer(plan$point_fit_seed, "plan$point_fit_seed")
  invisible(plan)
}

longitudinal_boot_contrasts <- function(contrasts, regimes) {
  if (is.null(contrasts)) return(NULL)
  if (!is.matrix(contrasts) || !is.numeric(contrasts) || !nrow(contrasts) ||
      ncol(contrasts) != length(regimes) || any(!is.finite(contrasts)) ||
      is.null(rownames(contrasts)) || anyNA(rownames(contrasts)) ||
      any(!nzchar(rownames(contrasts))) || anyDuplicated(rownames(contrasts)) ||
      is.null(colnames(contrasts)) || anyDuplicated(colnames(contrasts)) ||
      !setequal(colnames(contrasts), regimes))
    stop("contrasts must be a finite numeric matrix with distinct named rows and one named column per regime.", call. = FALSE)
  contrasts[, regimes, drop = FALSE]
}

longitudinal_boot_summary <- function(point, draws, valid, conf_level, multiplicity,
                                     ci_method, allow_partial, label = "regime", status = NULL) {
  B <- nrow(draws); B_valid <- sum(valid)
  if (is.null(status)) status <- ifelse(valid, "ok", "error")
  B_failed <- sum(status == "error"); B_pending <- sum(status == "pending")
  usable <- B_valid >= 2L && (all(valid) || allow_partial)
  summary_status <- if (all(valid) && B_valid >= 2L) "complete" else
    if (usable) "partial" else "incomplete"
  G <- length(point)
  covariance <- matrix(NA_real_, G, G, dimnames = list(names(point), names(point)))
  se <- bootmean <- lower <- upper <- rep(NA_real_, G)
  interval <- longitudinal_interval_settings(conf_level, multiplicity)
  if (usable) {
    z <- draws[valid, , drop = FALSE]
    covariance <- stats::cov(z)
    se <- sqrt(diag(covariance)); bootmean <- colMeans(z)
    if (any(!is.finite(covariance)) || any(!is.finite(se)) || any(!is.finite(bootmean)))
      stop("Bootstrap covariance or mean is not numerically representable.", call. = FALSE)
    if (ci_method == "normal") {
      critical <- interval$critical
      lower <- point - critical * se; upper <- point + critical * se
    } else {
      intervals <- vapply(seq_len(G), function(j)
        stats::quantile(z[, j], c(interval$tail_probability, 1 - interval$tail_probability), names = FALSE, type = 7), numeric(2L))
      lower <- intervals[1L, ]; upper <- intervals[2L, ]
    }
  }
  if (usable && (any(!is.finite(lower)) || any(!is.finite(upper)) || any(!is.finite(bootmean - point))))
    stop("Bootstrap interval or bias is not numerically representable.", call. = FALSE)
  result <- data.frame(label = names(point), estimate = unname(point),
    bootstrap_mean = unname(bootmean), bootstrap_bias = unname(bootmean - point),
    bootstrap_variance = unname(diag(covariance)), bootstrap_se = unname(se),
    ci_lower = unname(lower), ci_upper = unname(upper), conf_level = conf_level,
    multiplicity = multiplicity, ci_method = ci_method, B_requested = B,
    B_valid = B_valid, B_failed = B_failed, B_pending = B_pending, summary_status = summary_status,
    row.names = NULL)
  names(result)[1L] <- label
  list(summary = result, covariance = covariance)
}

bootstrap_longitudinal <- function(Y, A, strata, rules, X = NULL, B = 1000L,
                                   q_ref = NULL, ratios = NULL,
                                   estimator = c("augmented", "hajek"), folds = 5L,
                                   history_bases = NULL, learner = NULL, predictor = NULL,
                                   feature_builder = NULL, seed = 1L,
                                   source_id = seq_along(Y), plan = NULL,
                                   contrasts = NULL, conf_level = .95, multiplicity = 1L,
                                   ci_method = c("normal", "percentile"), allow_partial = FALSE,
                                   active = NULL, draw_ids = NULL, checkpoint_dir = NULL,
                                   resume = TRUE, retry_failed = FALSE,
                                   model_id = NULL, model_config = NULL) {
  estimator <- match.arg(estimator); ci_method <- match.arg(ci_method)
  d <- prepare_longitudinal_inference(Y, A, strata, rules, q_ref, ratios, active)
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) stop("conf_level must lie strictly between zero and one.", call. = FALSE)
  multiplicity <- longitudinal_boot_integer(multiplicity, "multiplicity", 1L)
  longitudinal_interval_settings(conf_level, multiplicity)
  if (!is.logical(allow_partial) || length(allow_partial) != 1L || is.na(allow_partial))
    stop("allow_partial must be TRUE or FALSE.", call. = FALSE)
  C <- longitudinal_boot_contrasts(contrasts, names(d$rules))
  subset_bases <- function(bases, idx, name) {
    if (is.null(bases)) return(NULL)
    if (!is.list(bases) || length(bases) != d$K ||
        any(!vapply(bases, function(z) (is.matrix(z) || is.data.frame(z)) && nrow(z) == d$n, logical(1L))))
      stop(name, " must be a list of K row-aligned matrices or data.frames.", call. = FALSE)
    lapply(bases, function(z) z[idx, , drop = FALSE])
  }
  if (estimator == "augmented") {
    if (is.null(X)) stop("X is required to refit the augmented outcome regressions.", call. = FALSE)
    X <- subset_bases(X, seq_len(d$n), "X")
    history_bases <- subset_bases(history_bases, seq_len(d$n), "history_bases")
  }
  if (is.null(plan)) {
    plan <- make_longitudinal_bootstrap_plan(d$A, d$strata, B,
      if (estimator == "augmented") folds else 0L, seed, source_id, d$active)
  } else {
    validate_longitudinal_bootstrap_plan(plan, d$A, d$strata, source_id, d$active,
      if (missing(B)) NULL else B,
      if (estimator == "augmented" && !missing(folds)) folds else NULL)
    if (estimator == "augmented" && plan$folds < 2L)
      stop("Augmentation needs a plan with grouped cross-fitting folds.", call. = FALSE)
  }
  B <- plan$B
  requested_draw_ids <- longitudinal_boot_draw_ids(draw_ids, B)
  for (flag in c("resume", "retry_failed")) {
    value <- get(flag)
    if (!is.logical(value) || length(value) != 1L || is.na(value))
      stop(flag, " must be TRUE or FALSE.", call. = FALSE)
  }
  identity <- longitudinal_boot_identity(d, X, history_bases, plan, estimator,
    learner, predictor, feature_builder, model_id, model_config,
    require_id = !is.null(checkpoint_dir) || !identical(requested_draw_ids, seq_len(B)))
  fit_once <- function(idx, f, fit_seed) {
    yy <- d$Y[idx]; aa <- d$A[idx, , drop = FALSE]
    ss <- d$strata[idx]; rr <- lapply(d$rules, function(z) z[idx, , drop = FALSE])
    act <- d$active[idx, , drop = FALSE]
    longitudinal_boot_rng(fit_seed, {
      if (estimator == "hajek") {
        estimate_hajek_longitudinal(yy, aa, ss, rr, q_ref = d$q_ref,
                                   variance = FALSE, active = act)
      } else {
        fitted <- fit_longitudinal_outcomes(subset_bases(X, idx, "X"), aa, yy, rr,
          strata = ss, fold_id = f, folds = plan$folds, source_id = plan$source_id[idx],
          seed = fit_seed, history_bases = subset_bases(history_bases, idx, "history_bases"),
          learner = learner, predictor = predictor, feature_builder = feature_builder,
          keep_models = FALSE, active = act)
        result <- estimate_augmented_longitudinal(yy, aa, ss, rr,
          fitted$predictions, q_ref = d$q_ref, active = act)
        result$fit_diagnostics <- fitted$diagnostics
        result
      }
    })
  }
  extract <- function(fit) {
    z <- fit$estimates
    if (!is.data.frame(z) || !identical(z$regime, names(d$rules)) ||
        length(z$estimate) != length(d$rules) || any(!is.finite(z$estimate)))
      stop("Estimator returned nonfinite or misaligned regime estimates.", call. = FALSE)
    stats::setNames(z$estimate, z$regime)
  }
  point_fun <- function() {
    warnings <- character()
    fit <- withCallingHandlers(fit_once(seq_len(d$n), plan$point_fold_id, plan$point_fit_seed),
      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
    list(point = extract(fit), fit = fit, warnings = warnings)
  }
  run_draw <- function(b) {
    warnings <- character()
    result <- tryCatch(withCallingHandlers({
      if (estimator == "augmented" && nzchar(plan$fold_errors[b]))
        stop("Bootstrap fold construction failed: ", plan$fold_errors[b], call. = FALSE)
      f <- if (plan$folds) plan$fold_id[, b] else NULL
      extract(fit_once(plan$indices[, b], f, plan$fit_seeds[b]))
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
    failed <- inherits(result, "error")
    list(status = if (failed) "error" else "ok",
      estimate = if (failed) stats::setNames(rep(NA_real_, length(d$rules)), names(d$rules)) else result,
      error = if (failed) conditionMessage(result) else "", warnings = warnings)
  }
  controls <- list(contrasts = C, conf_level = conf_level, multiplicity = multiplicity,
                   ci_method = ci_method, allow_partial = allow_partial)
  if (is.null(checkpoint_dir)) {
    original <- point_fun()
    records <- list(draws = matrix(NA_real_, B, length(d$rules), dimnames = list(NULL, names(d$rules))),
      status = rep("pending", B), errors = rep("", B), warnings = vector("list", B),
      attempts = integer(B), attempt_history = vector("list", B), busy_draw_ids = integer())
    for (b in requested_draw_ids) {
      record <- run_draw(b)
      record$draw_id <- b; record$attempt <- 1L
      records$draws[b, ] <- record$estimate; records$status[b] <- record$status
      records$errors[b] <- record$error; records$warnings[[b]] <- record$warnings
      records$attempts[b] <- 1L; records$attempt_history[[b]] <- list(record)
    }
  } else {
    open <- longitudinal_boot_checkpoint_open(checkpoint_dir, identity, resume, point_fun, controls)
    original <- list(point = open$metadata$point, fit = open$metadata$point_fit,
                     warnings = open$metadata$point_warnings)
    records <- longitudinal_boot_run_checkpoint(open, requested_draw_ids, retry_failed, run_draw)
    checkpoint_dir <- open$dir
  }
  answer <- do.call(longitudinal_boot_assemble, c(list(point = original$point,
    point_fit = original$fit, records = records, identity = identity), controls))
  answer$point_warnings <- original$warnings
  answer$draw_ids_requested <- requested_draw_ids
  answer$busy_draw_ids <- records$busy_draw_ids
  answer$checkpoint_dir <- checkpoint_dir
  answer
}
