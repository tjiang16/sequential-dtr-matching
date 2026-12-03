# Optional resumable execution for the fixed-design bootstrap. Files are scoped
# to one immutable experiment. Completed draws are never overwritten; an
# explicitly requested retry appends a new attempt after a failed attempt.

longitudinal_boot_draw_ids <- function(draw_ids, B) {
  if (is.null(draw_ids)) return(seq_len(B))
  if (!is.numeric(draw_ids) || !is.null(dim(draw_ids)) || any(!is.finite(draw_ids)) ||
      any(draw_ids != floor(draw_ids)) || any(draw_ids < 1 | draw_ids > B) || anyDuplicated(draw_ids))
    stop("draw_ids must contain distinct integer replicate numbers between 1 and B.", call. = FALSE)
  as.integer(draw_ids)
}

longitudinal_boot_plain_config <- function(x, depth = 0L) {
  if (depth > 100L || is.environment(x) || is.function(x) || is.language(x) ||
      typeof(x) %in% c("externalptr", "weakref") || isS4(x))
    stop("model_config must contain ordinary serializable data, not functions, formulas, environments or pointers.", call. = FALSE)
  if (!(is.null(x) || is.atomic(x) || is.list(x)))
    stop("Unsupported model_config object.", call. = FALSE)
  if (is.list(x)) for (z in x) longitudinal_boot_plain_config(z, depth + 1L)
  if (length(attributes(x))) for (z in attributes(x)) longitudinal_boot_plain_config(z, depth + 1L)
  invisible(x)
}

longitudinal_boot_model_identity <- function(estimator, learner, predictor, feature_builder,
                                             model_id, model_config, require_id) {
  callbacks <- list(learner = learner, predictor = predictor, feature_builder = feature_builder)
  custom <- estimator == "augmented" && any(!vapply(callbacks, is.null, logical(1L)))
  metadata <- lapply(callbacks, function(f) if (is.null(f)) NULL else list(
    model_id = attr(f, "bootstrap_model_id", exact = TRUE),
    config = attr(f, "bootstrap_model_config", exact = TRUE)))
  inherited_ids <- unique(unlist(lapply(metadata, function(x) x$model_id), use.names = FALSE))
  if (is.null(model_id) && length(inherited_ids) == 1L) model_id <- inherited_ids
  if (!is.null(model_id) && (!is.character(model_id) || length(model_id) != 1L ||
      is.na(model_id) || !nzchar(trimws(model_id))))
    stop("model_id must be one nonempty descriptive version identifier.", call. = FALSE)
  if (custom && require_id && is.null(model_id))
    stop("Checkpointed or chunked custom models require model_id and declared hyperparameters in model_config.", call. = FALSE)
  if (is.null(model_id)) model_id <- if (custom) "undeclared-custom-model" else
    if (estimator == "augmented") "longitudinal-default-ols/v1" else "longitudinal-hajek/v1"
  has_config <- !is.null(model_config) || any(vapply(metadata, function(z) !is.null(z$config), logical(1L)))
  if (custom && require_id && !has_config)
    stop("Custom checkpoint/chunk models require declared model_config; use list() only when there are no captured model settings.", call. = FALSE)
  longitudinal_boot_plain_config(model_config)
  longitudinal_boot_plain_config(metadata)
  signatures <- lapply(callbacks, function(f) {
    if (is.null(f)) return(NULL)
    if (!is.function(f)) stop("Outcome callbacks must be functions.", call. = FALSE)
    list(formals = paste(deparse(formals(f), width.cutoff = 500L), collapse = "\n"),
         body = paste(deparse(body(f), width.cutoff = 500L), collapse = "\n"))
  })
  list(id = model_id, config = model_config, callback_metadata = metadata,
       callbacks = signatures, custom = custom,
       declared = !custom || (model_id != "undeclared-custom-model" && has_config))
}

longitudinal_boot_identity <- function(d, X, history_bases, plan, estimator,
                                       learner, predictor, feature_builder,
                                       model_id, model_config, require_id = FALSE) {
  model <- longitudinal_boot_model_identity(estimator, learner, predictor, feature_builder,
                                            model_id, model_config, require_id)
  list(format_version = 1L, engine_version = "longitudinal-bootstrap/2",
    estimator = estimator, Y = d$Y, A = d$A, strata = as.character(d$strata),
    rules = d$rules, q_ref = d$q_ref, active = d$active,
    X = if (estimator == "augmented") X else NULL,
    history_bases = if (estimator == "augmented") history_bases else NULL,
    plan = plan, model = model,
    runtime = list(R = as.character(getRversion()), platform = R.version$platform,
      stats = as.character(utils::packageVersion("stats")), RNGkind = RNGkind(),
      BLAS = unname(extSoftVersion()["BLAS"])))
}

# Hash only ordinary input/configuration data, never opaque closure environments.
# Exact identity objects are also compared before resuming or merging.
longitudinal_boot_identity_id <- function(identity) {
  f <- tempfile("longitudinal-bootstrap-identity-")
  on.exit(unlink(f), add = TRUE)
  saveRDS(identity, f, compress = FALSE, version = 3L)
  unname(tools::md5sum(f))
}

longitudinal_boot_atomic_new <- function(value, file) {
  if (file.exists(file)) stop("Refusing to overwrite existing checkpoint: ", file, call. = FALSE)
  tmp <- tempfile(".unfinished-", tmpdir = dirname(file))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(value, tmp, version = 3L)
  # The caller holds the relevant directory lock throughout this operation.
  if (file.exists(file) || !file.rename(tmp, file))
    stop("Atomic checkpoint commit failed; existing files were not replaced: ", file, call. = FALSE)
  invisible(file)
}

longitudinal_boot_lock <- function(path) {
  if (!dir.create(path, showWarnings = FALSE)) return(FALSE)
  writeLines(c(paste0("pid=", Sys.getpid()), paste0("host=", Sys.info()[["nodename"]]),
               paste0("started_utc=", format(Sys.time(), tz = "UTC", usetz = TRUE))),
             file.path(path, "owner.txt"))
  TRUE
}

longitudinal_boot_checkpoint_metadata <- function(dir) {
  file <- file.path(dir, "experiment.rds")
  if (!file.exists(file)) stop("No initialized bootstrap experiment at ", dir, call. = FALSE)
  meta <- readRDS(file)
  if (!is.list(meta) || !identical(meta$version, 1L) || is.null(meta$identity) ||
      !identical(meta$identity_id, longitudinal_boot_identity_id(meta$identity)))
    stop("Invalid or altered bootstrap experiment metadata.", call. = FALSE)
  p <- meta$identity$plan
  validate_longitudinal_bootstrap_plan(p, p$A, p$strata, p$source_id, p$active)
  point <- meta$point
  if (!is.numeric(point) || !identical(names(point), names(meta$identity$rules)) || any(!is.finite(point)))
    stop("Invalid saved original point estimate.", call. = FALSE)
  tab <- meta$point_fit$estimates
  if (!is.data.frame(tab) || !identical(tab$regime, names(point)) ||
      !identical(stats::setNames(tab$estimate, tab$regime), point))
    stop("Saved original point estimate disagrees with its fit record.", call. = FALSE)
  meta
}

longitudinal_boot_checkpoint_open <- function(dir, identity, resume, point_fun, summary_control) {
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir))
    stop("checkpoint_dir must be one nonempty directory path.", call. = FALSE)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("Cannot create checkpoint_dir.", call. = FALSE)
  dir <- normalizePath(dir, mustWork = TRUE)
  ready <- file.path(dir, "experiment.rds")
  if (file.exists(ready)) {
    if (!resume) stop("checkpoint_dir already contains an experiment; resume=FALSE never overwrites it.", call. = FALSE)
    meta <- longitudinal_boot_checkpoint_metadata(dir)
    if (!identical(meta$identity, identity))
      stop("Checkpoint identity mismatch: outcomes, ordered design, plan, model specification or runtime changed.", call. = FALSE)
    return(list(dir = dir, metadata = meta))
  }
  lock <- file.path(dir, ".initialize.lock")
  if (!longitudinal_boot_lock(lock))
    stop("Checkpoint initialization is locked. Initialize once before launching workers; recover only after confirming the owner has stopped.", call. = FALSE)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (file.exists(ready)) stop("Experiment appeared during initialization; rerun with resume=TRUE.", call. = FALSE)
  # An unrelated directory or abandoned unrecognized records must not be adopted.
  existing <- setdiff(list.files(dir, all.files = TRUE, no.. = TRUE), basename(lock))
  existing <- existing[!grepl("^\\.unfinished-", existing)]
  if (length(existing)) stop("Uninitialized checkpoint_dir contains other files; use a dedicated directory.", call. = FALSE)
  point <- point_fun()
  meta <- list(version = 1L, identity = identity,
    identity_id = longitudinal_boot_identity_id(identity), point = point$point,
    point_fit = point$fit, point_warnings = point$warnings,
    summary_control = summary_control, session_info = utils::sessionInfo(),
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
  longitudinal_boot_atomic_new(meta, ready)
  dir.create(file.path(dir, "draws"), showWarnings = FALSE)
  list(dir = dir, metadata = meta)
}

longitudinal_boot_record_check <- function(record, meta, b, attempt) {
  G <- length(meta$point)
  if (!is.list(record) || !identical(record$version, 1L) ||
      !identical(record$identity_id, meta$identity_id) || !identical(record$draw_id, as.integer(b)) ||
      !identical(record$attempt, as.integer(attempt)) || !is.character(record$status) ||
      length(record$status) != 1L || is.na(record$status) || !record$status %in% c("ok", "error") ||
      !is.character(record$error) || length(record$error) != 1L || is.na(record$error) ||
      !is.character(record$warnings) || anyNA(record$warnings))
    stop("Invalid bootstrap attempt record for draw ", b, ".", call. = FALSE)
  if (!is.numeric(record$estimate) || length(record$estimate) != G ||
      !identical(names(record$estimate), names(meta$point)) ||
      (record$status == "ok" && (any(!is.finite(record$estimate)) || nzchar(record$error))) ||
      (record$status == "error" && (!all(is.na(record$estimate)) || !nzchar(record$error))))
    stop("Invalid bootstrap estimate/status for draw ", b, ".", call. = FALSE)
  record
}

longitudinal_boot_attempts <- function(dir, meta, b) {
  where <- file.path(dir, "draws", sprintf("draw_%08d", b))
  files <- list.files(where, pattern = "^attempt_[0-9]{8}\\.rds$", full.names = TRUE)
  if (!length(files)) return(list())
  ids <- as.integer(sub("^attempt_([0-9]{8})\\.rds$", "\\1", basename(files)))
  order <- order(ids); ids <- ids[order]; files <- files[order]
  if (!identical(ids, seq_along(ids))) stop("Nonconsecutive attempt history for draw ", b, ".", call. = FALSE)
  records <- lapply(seq_along(files), function(i)
    longitudinal_boot_record_check(readRDS(files[i]), meta, b, ids[i]))
  if (length(records) > 1L && any(vapply(records[-length(records)], function(z) z$status == "ok", logical(1L))))
    stop("A completed bootstrap draw was overwritten by a later attempt: ", b, ".", call. = FALSE)
  records
}

longitudinal_boot_collect <- function(dir, meta) {
  B <- meta$identity$plan$B; G <- length(meta$point)
  draws <- matrix(NA_real_, B, G, dimnames = list(NULL, names(meta$point)))
  status <- rep("pending", B); errors <- rep("", B); warnings <- vector("list", B)
  history <- lapply(seq_len(B), function(b) longitudinal_boot_attempts(dir, meta, b))
  for (b in which(lengths(history) > 0L)) {
    record <- history[[b]][[length(history[[b]])]]
    draws[b, ] <- record$estimate; status[b] <- record$status
    errors[b] <- record$error; warnings[[b]] <- record$warnings
  }
  list(draws = draws, status = status, errors = errors, warnings = warnings,
       attempt_history = history, attempts = lengths(history))
}

longitudinal_boot_run_checkpoint <- function(open, draw_ids, retry_failed, run_draw) {
  dir <- open$dir; meta <- open$metadata; busy <- integer()
  process_draw <- function(b) {
    where <- file.path(dir, "draws", sprintf("draw_%08d", b))
    dir.create(where, recursive = TRUE, showWarnings = FALSE)
    lock <- file.path(where, ".draw.lock")
    if (!longitudinal_boot_lock(lock)) { busy <<- c(busy, b); return(invisible(NULL)) }
    # Isolate cleanup per draw so an R interrupt never leaves an owned lock.
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
      previous <- longitudinal_boot_attempts(dir, meta, b)
      if (length(previous)) {
        old <- previous[[length(previous)]]
        if (old$status == "ok" || !retry_failed) return(invisible(NULL))
      }
      record <- run_draw(b)
      record$version <- 1L; record$identity_id <- meta$identity_id
      record$draw_id <- as.integer(b); record$attempt <- as.integer(length(previous) + 1L)
      record$completed_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
      longitudinal_boot_record_check(record, meta, b, record$attempt)
      longitudinal_boot_atomic_new(record, file.path(where, sprintf("attempt_%08d.rds", record$attempt)))
  }
  for (b in draw_ids) process_draw(b)
  result <- longitudinal_boot_collect(dir, meta)
  result$busy_draw_ids <- busy
  result
}

longitudinal_boot_assemble <- function(point, point_fit, records, identity,
    contrasts = NULL, conf_level = .95, multiplicity = 1L, ci_method = "normal", allow_partial = FALSE) {
  C <- longitudinal_boot_contrasts(contrasts, names(point))
  ci_method <- match.arg(ci_method, c("normal", "percentile"))
  longitudinal_interval_settings(conf_level, multiplicity)
  if (!is.logical(allow_partial) || length(allow_partial) != 1L || is.na(allow_partial))
    stop("allow_partial must be TRUE or FALSE.", call. = FALSE)
  valid <- records$status == "ok"
  overall <- longitudinal_boot_summary(point, records$draws, valid, conf_level,
    multiplicity, ci_method, allow_partial, status = records$status)
  contrast_result <- NULL
  if (!is.null(C)) {
    contrast_point <- stats::setNames(drop(C %*% point), rownames(C))
    contrast_draws <- records$draws %*% t(C)
    if (any(!is.finite(contrast_point)) || any(!is.finite(contrast_draws[valid, , drop = FALSE])))
      stop("Bootstrap contrast is not numerically representable.", call. = FALSE)
    cs <- longitudinal_boot_summary(contrast_point, contrast_draws, valid,
      conf_level, multiplicity, ci_method, allow_partial, "contrast", status = records$status)
    contrast_result <- list(coefficients = C, point = contrast_point, draws = contrast_draws,
      summary = cs$summary, covariance = cs$covariance)
  }
  structure(list(estimator = identity$estimator, point = point, point_fit = point_fit,
    draws = records$draws, status = records$status, errors = records$errors,
    warnings = records$warnings, attempts = records$attempts,
    attempt_history = records$attempt_history, covariance = overall$covariance,
    summary = overall$summary, contrasts = contrast_result, plan = identity$plan,
    experiment_identity = identity, complete = all(valid),
    B_requested = identity$plan$B, B_valid = sum(valid), B_failed = sum(records$status == "error"),
    B_pending = sum(records$status == "pending"), allow_partial = allow_partial,
    design_fixed = TRUE, interval_method = ci_method,
    summary_control = list(conf_level = conf_level, multiplicity = multiplicity,
      ci_method = ci_method, allow_partial = allow_partial, contrasts = C),
    interpretation = "Conditional on the fixed matched sample, strata and observed treatment-path cell sizes; no target-alignment correction."),
    class = "longitudinal_bootstrap")
}

# Read-only snapshot: does not refit, retry, change the plan, or rewrite summaries.
read_longitudinal_bootstrap_checkpoint <- function(checkpoint_dir, contrasts = NULL,
    conf_level = NULL, multiplicity = NULL, ci_method = NULL, allow_partial = FALSE) {
  dir <- normalizePath(checkpoint_dir, mustWork = TRUE)
  meta <- longitudinal_boot_checkpoint_metadata(dir)
  controls <- meta$summary_control
  if (!is.null(contrasts)) controls$contrasts <- contrasts
  if (!is.null(conf_level)) controls$conf_level <- conf_level
  if (!is.null(multiplicity)) controls$multiplicity <- multiplicity
  if (!is.null(ci_method)) controls$ci_method <- ci_method
  controls$allow_partial <- allow_partial
  answer <- do.call(longitudinal_boot_assemble, c(list(point = meta$point,
    point_fit = meta$point_fit, records = longitudinal_boot_collect(dir, meta),
    identity = meta$identity), controls))
  answer$checkpoint_dir <- dir
  answer
}

summarize_longitudinal_bootstrap <- function(result, contrasts = NULL, conf_level = NULL,
    multiplicity = NULL, ci_method = NULL, allow_partial = FALSE) {
  longitudinal_boot_result_check(result)
  controls <- result$summary_control
  if (!is.null(contrasts)) controls$contrasts <- contrasts
  if (!is.null(conf_level)) controls$conf_level <- conf_level
  if (!is.null(multiplicity)) controls$multiplicity <- multiplicity
  if (!is.null(ci_method)) controls$ci_method <- ci_method
  controls$allow_partial <- allow_partial
  do.call(longitudinal_boot_assemble, c(list(point = result$point,
    point_fit = result$point_fit,
    records = result[c("draws", "status", "errors", "warnings", "attempts", "attempt_history")],
    identity = result$experiment_identity), controls))
}

longitudinal_boot_result_check <- function(result) {
  if (!inherits(result, "longitudinal_bootstrap") || is.null(result$experiment_identity))
    stop("Result must be a current longitudinal_bootstrap object with experiment identity.", call. = FALSE)
  id <- result$experiment_identity; B <- id$plan$B; G <- length(id$rules)
  if (!identical(result$plan, id$plan) || !is.matrix(result$draws) ||
      !identical(dim(result$draws), c(B, G)) ||
      !identical(colnames(result$draws), names(id$rules)) ||
      !is.character(result$status) || length(result$status) != B || anyNA(result$status) ||
      any(!result$status %in% c("pending", "ok", "error")) ||
      !identical(names(result$point), names(id$rules)) || any(!is.finite(result$point)))
    stop("Malformed bootstrap result dimensions, identity or status.", call. = FALSE)
  valid <- result$status == "ok"
  if (any(!is.finite(result$draws[valid, , drop = FALSE])) ||
      any(!is.na(result$draws[!valid, , drop = FALSE])) ||
      !is.character(result$errors) || length(result$errors) != B || anyNA(result$errors) ||
      any(nzchar(result$errors[result$status != "error"])) ||
      any(!nzchar(result$errors[result$status == "error"])) || length(result$warnings) != B)
    stop("Malformed bootstrap estimates or failure records.", call. = FALSE)
  invisible(result)
}

# Duplicate draws are rejected by default. Explicit duplicates='identical' only
# accepts identical scientific records; conflicting estimates/status always fail.
merge_longitudinal_bootstrap <- function(results, duplicates = c("error", "identical"),
    contrasts = NULL, conf_level = NULL, multiplicity = NULL,
    ci_method = NULL, allow_partial = FALSE) {
  duplicates <- match.arg(duplicates)
  if (!is.list(results) || !length(results)) stop("results must be a nonempty list.", call. = FALSE)
  invisible(lapply(results, longitudinal_boot_result_check))
  first <- results[[1L]]; identity <- first$experiment_identity
  if (!isTRUE(identity$model$declared))
    stop("Merging custom model results requires an explicit model_id/configuration.", call. = FALSE)
  for (x in results) {
    if (!identical(x$experiment_identity, identity))
      stop("Cannot merge different inputs, bootstrap plans, model specifications or runtimes.", call. = FALSE)
    if (!identical(x$point, first$point)) stop("Cannot merge different original point estimates.", call. = FALSE)
  }
  B <- identity$plan$B
  output <- first
  output$draws[,] <- NA_real_; output$status[] <- "pending"; output$errors[] <- ""
  output$warnings <- vector("list", B); output$attempts <- integer(B)
  output$attempt_history <- vector("list", B); duplicated_ids <- integer()
  for (x in results) for (b in which(x$status != "pending")) {
    if (output$status[b] != "pending") {
      same <- identical(output$status[b], x$status[b]) &&
        identical(output$draws[b, ], x$draws[b, ]) && identical(output$errors[b], x$errors[b]) &&
        identical(output$warnings[[b]], x$warnings[[b]])
      if (duplicates == "error" || !same)
        stop("Duplicate", if (!same) " conflicting" else "", " bootstrap draw: ", b, ".", call. = FALSE)
      duplicated_ids <- union(duplicated_ids, b)
      next
    }
    output$draws[b, ] <- x$draws[b, ]; output$status[b] <- x$status[b]
    output$errors[b] <- x$errors[b]; output$warnings[b] <- x$warnings[b]
    output$attempts[b] <- x$attempts[b]; output$attempt_history[b] <- x$attempt_history[b]
  }
  answer <- summarize_longitudinal_bootstrap(output, contrasts, conf_level,
    multiplicity, ci_method, allow_partial)
  answer$identical_duplicate_draw_ids <- duplicated_ids
  answer
}

# Recovery is explicit because a lock on a shared filesystem may belong to a
# live process on another node. This never deletes estimates or attempt history.
recover_longitudinal_bootstrap_locks <- function(checkpoint_dir, draw_ids = integer(),
    initialization = FALSE, confirm_inactive = FALSE) {
  if (!isTRUE(confirm_inactive))
    stop("Confirm the corresponding workers have stopped before removing their locks (confirm_inactive=TRUE).", call. = FALSE)
  if (!is.logical(initialization) || length(initialization) != 1L || is.na(initialization))
    stop("initialization must be TRUE or FALSE.", call. = FALSE)
  dir <- normalizePath(checkpoint_dir, mustWork = TRUE)
  if (length(draw_ids)) {
    meta <- longitudinal_boot_checkpoint_metadata(dir)
    draw_ids <- longitudinal_boot_draw_ids(draw_ids, meta$identity$plan$B)
  }
  locks <- file.path(dir, "draws", sprintf("draw_%08d", draw_ids), ".draw.lock")
  if (initialization) locks <- c(file.path(dir, ".initialize.lock"), locks)
  removed <- character()
  for (lock in locks) if (dir.exists(lock)) {
    if (unlink(lock, recursive = TRUE) != 0L) stop("Could not remove lock: ", lock, call. = FALSE)
    removed <- c(removed, lock)
  }
  invisible(removed)
}
